##############################################################################
# Analyses in Fig 6; PTB prediction
# Multi-omics prediction and validation
##############################################################################
library(dplyr)
library(stringr)
library(reshape2)
library(openxlsx)
library(ggplot2)
library(mRMRe)
library(caret)
library(pROC)
library(PRROC)
library(patchwork)
library(doParallel)
source('help_func.R')

# Loading data and feature sets -----------------------------------------------------------
# internal cross-validation
base_info = readRDS('data/id_cov_long.rds')
bdata = readRDS('data/16s_clr.rds')
vdata = readRDS('data/virome_relab.rds')
mdata = readRDS('data/metabolite_merge_logz.rds')
data_all = base_info %>% left_join(bdata) %>% left_join(vdata) %>% left_join(mdata)
data_all = data_all %>% tidyr::drop_na()
data_all$group = as.numeric(data_all$group=='Preterm')

# PTB-associated multi-omics feature sets
# FDR/HSEA virus
gsea_rlt = readRDS('results/gsea_nosign_contig_host.rds')
gsea_rlt = gsea_rlt %>% filter(padj < 0.1) %>% 
  filter(pathway %in% c('Klebsiella','Prevotella','Actinomyces','Colidextribacter','Subdoligranulum'))
vdiff = read.xlsx('results/diff_contigs_preterm_mixed.xlsx')
vlist = union(unlist(gsea_rlt$leadingEdge), vdiff %>% filter(pv_FDR<0.05) %>% pull(exposure))
vname_std = data.frame(ID = vlist, name = vlist, source = 'Virome')
# FDR/HSEA bact
bdiff = read.xlsx('results/diff_16s_preterm_clr_iphop_all.xlsx')
blist = union(c('g10', 'g94', 'g70', 'g129','g9'), bdiff %>% filter(pv_FDR<0.05) %>% pull(exposure))
bname_std = bdiff %>% filter(exposure %in% blist) %>% select(ID = exposure, name = genus) %>% unique() %>% mutate(source= 'Bacteriome')
# FDR metab
mdiff = read.xlsx('results/diff_metabolite_preterm_logz.xlsx')
mlist = mdiff %>% filter(pv_FDR<0.05) %>% pull(exposure) %>% unique()
mname_std = mdiff %>% filter(pv_FDR<0.05) %>% select(ID = exposure, name = sugg_cmpd_name) %>% unique() %>% mutate(source= 'Metabolome')

ft_list = list(vlist, blist, mlist, c(vlist, blist), c(vlist, mlist), c(blist, mlist), c(vlist, blist, mlist))
names(ft_list) = c('Virome','Bacteriome','Metabolome',
                   'Virome+Bacteriome', 'Virome+Metabolome', 'Bacteriome+Metabolome',
                   'Virome+Bacteriome+Metabolome')
cname_std = data.frame(ID = c('wk','age','BMI_prep','parity','smk','drk','no_inflam_prep',"cat_carbo",
                              "cat_meat","cat_egg","cat_dairy","cat_vege","cat_fruit", "transit_grp2"),
                       name = c('Gestational age','Maternal age','Pre-pregnancy BMI','Parity','Smoking status','Alcohol consumption','Pre-pregnancy inflammation',
                                'Total fast carbohydrates','Meat','Eggs','Dairy','Vegetables','Fruits','Gut transit time'),
                       source = 'Covariates')
name_std = bind_rows(vname_std, bname_std, mname_std, cname_std)
write.xlsx(name_std, 'data/prediction_feature_standard_name_preterm.xlsx')


# Internal cross-validation for PTB prediction ----------------------------------------------------
# i = 7; t = 'T2'; ft_count = 5
seed = 111
cv_tab = imp_tab = c()
for (i in 1:length(ft_list)){
  ft_type = names(ft_list)[i]
  ft_name = ft_list[[i]]
  cov_name_all = c('wk','age','BMI_prep','parity','smk','drk','no_inflam_prep',"transit_grp2",
                   "cat_carbo","cat_meat","cat_egg","cat_dairy","cat_vege","cat_fruit")
  data_merge = data_all %>% select(id, period, group, all_of(c(ft_name, cov_name_all)))
  for (t in c('T1','T2','T3')){
    data_clean = data_merge %>% filter(period == t) %>% 
      select(group, all_of(c(ft_name, cov_name_all)))
    # screen baseline variables
    cov_name = c()
    for (cov in cov_name_all){
      rule_univ = as.formula(paste0("group ~ ", cov))
      fit_univ = glm(rule_univ, data = data_clean, family = binomial)
      pv_univ = drop1(fit_univ, test = "Chisq")[2, "Pr(>Chi)"]
      # cat(cov, pv_univ, '\n')
      if (!is.na(pv_univ) && pv_univ < 0.25){
        cov_name = c(cov_name, cov)
      }
    }
    data_clean = data_clean[complete.cases(data_clean),]
    data_clean$group = factor(data_clean$group, levels = 0:1, labels = c('x0','x1'))
    max_len = length(ft_name)
    ft_count_list = if(max_len < 20) seq(0, max_len, 1) else c(0:19, seq(20, min(max_len, 50), 1))
    
    for (ft_count in ft_count_list){
      cat('#### Outcome: preterm, Data type: ', ft_type, ', Period: ', t, ', Feature count: ', ft_count, ' ####\n', sep='')
      set.seed(seed)
      ## feature selection --------------------------------
      if (ft_count>0){
        mrmr_ft = data_clean %>% select(group, all_of(ft_name))
        mrmr_ft$group = as.numeric(mrmr_ft$group=='x1')
        mrmr_fit = mRMR.classic(data = mRMR.data(data = mrmr_ft), target_indices = 1, feature_count = ft_count)
        ft_sel = names(mrmr_ft)[mrmr_fit@filters[[1]]]
      } else{
        ft_sel = c()
      }
      
      ## random forest cv-test ---------------------------------------
      cl <- makeCluster(16)
      registerDoParallel(cl)
      # 5-fold cv for hyperparameter tuning
      rfGrid = expand.grid(mtry = 1:min(ft_count + length(cov_name), 10))
      fitControl = trainControl(method = "repeatedcv", number = 5, repeats = 5, 
                                search = 'grid', classProbs = TRUE, 
                                summaryFunction = twoClassSummary,
                                allowParallel = T, verboseIter = T)
      rule = as.formula(paste0('group~', str_flatten(c(ft_sel, cov_name), '+')))
      caret_fit = train(rule, data = data_clean, method="rf", tuneGrid = rfGrid,
                        trControl=fitControl, metric = 'ROC', verbosity = 0)
      stopCluster(cl)
      # plot(caret_fit)
      metric = caret_fit$results %>% filter(mtry==caret_fit$bestTune$mtry[1])
      imp = caret_fit$finalModel$importance
      cat('ROC AUC on test set (CV):', round(metric$ROC, 4), '\n')
      cv_tab = rbind(cv_tab, data.frame(outcome='preterm', period = t, 
                                        ft_type, sample_size = nrow(data_clean), 
                                        feature_count = ft_count, 
                                        roc_auc=metric$ROC, sensitivity=metric$Sens, specificity=metric$Spec,
                                        roc_auc_sd = metric$ROCSD, sensitivity_sd=metric$SensSD, specificity_sd=metric$SpecSD))
      imp_tab = rbind(imp_tab, data.frame(outcome='preterm', period = t,
                                          ft_type, sample_size = nrow(data_clean),
                                          feature_count = ft_count, ft_name = rownames(imp),
                                          MeanDecreaseGini = imp[,1]))
      
    }
  }
  write.xlsx(cv_tab, paste0('results/predict_test/preterm_prediction_multiomics_cv_test.xlsx'))
  write.xlsx(imp_tab, paste0('results/predict_test/preterm_prediction_multiomics_feature_imp.xlsx'))
}


# Define best-simple model for PTB prediction ---------------------------------------------------------
rlt_tab = read.xlsx('results/predict_test/preterm_prediction_multiomics_cv_test.xlsx')
best_auc = rlt_tab %>% 
  group_by(outcome, period, ft_type) %>% 
  mutate(best_k = find_best_auc(roc_auc, feature_count, eps=0.01)) %>% 
  filter(feature_count == best_k) %>% select(-best_k)

# ROC of best-simple model for PTB prediction ----------------------------------------------------
seed = 111
roc_tab =  c()
for (ll in 1:nrow(best_auc)){
  ft_type = best_auc$ft_type[ll]
  ft_name = ft_list[[ft_type]]
  cov_name_all = c('wk','age','BMI_prep','parity','smk','drk','no_inflam_prep',"transit_grp2",
                   "cat_carbo","cat_meat","cat_egg","cat_dairy","cat_vege","cat_fruit")
  data_merge = data_all %>% select(id, period, group, all_of(c(ft_name, cov_name_all)))
  
  t = best_auc$period[ll]
  data_clean = data_merge %>% filter(period == t) %>% 
    select(group, all_of(c(ft_name, cov_name_all)))
  # screen baseline variables
  cov_name = c()
  for (cov in cov_name_all){
    rule_univ = as.formula(paste0("group ~ ", cov))
    fit_univ = glm(rule_univ, data = data_clean, family = binomial)
    pv_univ = drop1(fit_univ, test = "Chisq")[2, "Pr(>Chi)"]
    # cat(cov, pv_univ, '\n')
    if (!is.na(pv_univ) && pv_univ < 0.25){
      cov_name = c(cov_name, cov)
    }
  }
  data_clean = data_clean[complete.cases(data_clean),]
  data_clean$group = factor(data_clean$group, levels = 0:1, labels = c('x0','x1'))
  
  ft_count = best_auc$feature_count[ll]
  cat('#### Outcome: preterm, Data type: ', ft_type, ', Period: ', t, ', Feature count: ', ft_count, ' ####\n', sep='')
  set.seed(seed)
  ## feature selection --------------------------------
  if (ft_count>0){
    mrmr_ft = data_clean %>% select(group, all_of(ft_name))
    mrmr_ft$group = as.numeric(mrmr_ft$group=='x1')
    mrmr_fit = mRMR.classic(data = mRMR.data(data = mrmr_ft), target_indices = 1, feature_count = ft_count)
    ft_sel = names(mrmr_ft)[mrmr_fit@filters[[1]]]
  } else{
    ft_sel = c()
  }
  
  ## random forest cv-test ---------------------------------------
  cl <- makeCluster(16)
  registerDoParallel(cl)
  # 5-fold cv for hyperparameter tuning
  rfGrid = expand.grid(mtry = 1:min(ft_count + length(cov_name), 10))
  fitControl = trainControl(method = "repeatedcv", number = 5, repeats = 5, 
                            search = 'grid', classProbs = TRUE, 
                            summaryFunction = twoClassSummary,
                            savePredictions = 'all',
                            allowParallel = T, verboseIter = T)
  rule = as.formula(paste0('group~', str_flatten(c(ft_sel, cov_name), '+')))
  caret_fit = train(rule, data = data_clean, method="rf", tuneGrid = rfGrid,
                    trControl=fitControl, metric = 'ROC', verbosity = 0)
  stopCluster(cl)
  
  best_mtry =  caret_fit$bestTune$mtry[1]
  roc_list = caret_fit$pred %>%
    filter(mtry == best_mtry) %>%
    group_by(Resample) %>%
    do(roc_obj = roc(.$obs, .$x1, direction='<', quiet = TRUE)) %>%
    mutate(auc = as.numeric(auc(roc_obj)))
  # mean(roc_list$auc); sd(roc_list$auc)
  # caret_fit$results %>% filter(mtry==best_mtry)
  roc_data = roc_list %>% 
    mutate( spec = list(roc_obj$specificities),
            sens = list(roc_obj$sensitivities) ) %>%
    select(-roc_obj) %>% 
    tidyr::unnest(cols = c(spec, sens)) %>% 
    arrange(Resample, sens, desc(spec)) %>% 
    mutate(fpr = 1 - spec)
  fpr_grid = seq(0,1,length.out = 1001)
  mean_roc = roc_data %>%
    group_by(Resample) %>%
    reframe(
      {
        approx_y = approx(x = fpr, y = sens, xout = fpr_grid,
                          method = "linear", rule = 2, ties = "ordered")$y
        tibble(fpr = fpr_grid, sens = approx_y)
      }
    ) %>% 
    group_by(fpr) %>%
    summarise(mean_sens = mean(sens), .groups = 'drop') %>% 
    arrange(fpr)
  trap_auc <- function(x,y) sum( (x[-1]-x[-length(x)]) * (y[-1]+y[-length(y)])/2 )
  mean_curve_auc = trap_auc(mean_roc$fpr, mean_roc$mean_sens)
  cat(sprintf('ROC AUC (CV): %.4f, %.4f, %.4f\n', best_auc$roc_auc[ll], mean(roc_list$auc), mean_curve_auc))
  roc_tab = rbind(roc_tab, cbind(outcome='preterm', period = t, ft_type, mean_roc))
}
write.xlsx(roc_tab, 'results/predict_test/preterm_prediction_multiomics_cv_roc.xlsx')
