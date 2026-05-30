##############################################################################
# Analyses in Fig 6; time-to-delivery prediction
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

# external validation
base_info = readRDS('data/validation_id_cov_long.rds')
bdata = readRDS('data/validation_16s_clr.rds') %>% select(-batch, -sample_id)
vdata = readRDS('data/validation_virome_relab.rds') %>% select(-sample_id)
mdata = readRDS('data/validation_metabolite_merge_logz.rds') %>% select(-batch, -sample_id)
data_val = base_info %>% left_join(bdata) %>% left_join(vdata) %>% left_join(mdata)
data_val = data_val %>% tidyr::drop_na()
data_val = data_val %>% group_by(id) %>% filter(n()==3) %>% ungroup() # 108*3

# complete multi-omics feature sets
# virus
vdiff = read.xlsx('results/diff_contigs_preterm_mixed.xlsx')
vlist = vdiff %>% pull(exposure) %>% unique()
vlist = intersect(vlist, names(data_val))
vname_std = data.frame(ID = vlist, name = vlist, source = 'Virome')
# bacteria
bdiff = read.xlsx('results/diff_16s_preterm_clr_iphop_all.xlsx')
blist = bdiff %>% pull(exposure) %>% unique()
blist = intersect(blist, names(data_val))
bname_std = bdiff %>% filter(exposure %in% blist) %>% select(ID = exposure, name = genus) %>% unique() %>% mutate(source= 'Bacteriome')
# metabolite
mlist = read.xlsx('results/diff_metabolite_preterm_logz.xlsx')
mname_std = mlist %>% select(ID = exposure, name = sugg_cmpd_name) %>% unique() %>% mutate(source= 'Metabolome')
mlist = mlist %>% pull(exposure) %>% unique()
mlist = intersect(mlist, names(data_val))

ft_list = list(vlist, blist, mlist, c(vlist, blist), c(vlist, mlist), c(blist, mlist), c(vlist, blist, mlist))
names(ft_list) = c('Virome','Bacteriome','Metabolome',
                   'Virome+Bacteriome', 'Virome+Metabolome', 'Bacteriome+Metabolome',
                   'Virome+Bacteriome+Metabolome')
cname_std = data.frame(ID = c('age','BMI_prep','parity','smk','drk','no_inflam_prep',"cat_carbo",
                              "cat_meat","cat_egg","cat_dairy","cat_vege","cat_fruit", "transit_grp2"),
                       name = c('Maternal age','Pre-pregnancy BMI','Parity','Smoking status','Alcohol consumption','Pre-pregnancy inflammation',
                                'Total fast carbohydrates','Meat','Eggs','Dairy','Vegetables','Fruits','Gut transit time'),
                       source = 'Covariates')
name_std = bind_rows(vname_std, bname_std, mname_std, cname_std)
write.xlsx(name_std, 'data/prediction_feature_standard_name.xlsx')


# Internal cross-validation/external validation for time_to_delivery prediction -----------------------------------------------------------
# internal cross-validation data (within 8 weeks)
data_all = data_all %>% mutate(wk_to_delivery = wk_delivery-wk) %>% 
  relocate(wk_delivery, .after = group) %>% 
  relocate(wk_to_delivery, .after = wk)
data_wk8 = data_all %>% filter(wk_to_delivery<=8) %>% 
  mutate(wk_to_delivery2 = as.numeric(wk_to_delivery<2),
         wk_to_delivery4 = as.numeric(wk_to_delivery<4))

# external validation data (within 8 weeks)
data_wk8_val = data_val %>% filter(wk_to_delivery<=8) %>% 
  mutate(wk_to_delivery2 = as.numeric(wk_to_delivery<2),
         wk_to_delivery4 = as.numeric(wk_to_delivery<4))

# i = 5; outcome = 'wk_to_delivery2'; ft_count = 40;
seed = 123
for (outcome in c('wk_to_delivery2')){
  # screen baseline variables
  cov_name_all = c('wk','age','BMI_prep','parity','smk','drk','no_inflam_prep',"transit_grp2",
                   "cat_carbo","cat_meat","cat_egg","cat_dairy","cat_vege","cat_fruit")
  cov_name = c()
  for (cov in cov_name_all){
    rule_univ = as.formula(paste0(outcome, " ~ ", cov))
    fit_univ = glm(rule_univ, data = data_wk8, family = binomial)
    pv_univ = drop1(fit_univ, test = "Chisq")[2, "Pr(>Chi)"]
    # cat(cov, pv_univ, '\n')
    if (!is.na(pv_univ) && pv_univ < 0.25){
      cov_name = c(cov_name, cov)
    }
  }
  cv_tab = val_tab = imp_tab = c()
  for (i in 1:length(ft_list)){
    ft_type = names(ft_list)[i]
    ft_name = ft_list[[i]]
    data_merge = data_wk8 %>% select(id, all_of(c(outcome, ft_name, cov_name)))
    data_merge = data_merge[complete.cases(data_merge),] %>% data.frame()
    
    # internal cross-validation
    data_clean = data_merge %>% select(all_of(c(outcome, ft_name, cov_name)))
    data_clean[,outcome] = factor(data_clean[,outcome], levels = 0:1, labels = c('x0','x1'))
    max_len = length(ft_name)
    ft_count_list = if(max_len < 20) seq(0, max_len, 1) else c(0:19, seq(20, min(max_len, 50), 1))
    # external validation
    val_df = data_wk8_val %>% select(id, all_of(c(outcome, ft_name, cov_name))) %>% data.frame()
    val_df[,outcome] = factor(val_df[,outcome], levels = 0:1, labels = c('x0','x1'))
    
    for (ft_count in ft_count_list){
      cat('#### Outcome: ', outcome, ', Data type: ', ft_type, ', Feature count: ', ft_count, ' ####\n', sep='')
      set.seed(seed)
      ## feature selection --------------------------------
      if (ft_count>0){
        mrmr_ft = data_clean %>% select(all_of(c(outcome, ft_name)))
        mrmr_ft[,outcome] = as.numeric(mrmr_ft[,outcome]=='x1')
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
                                search = 'grid', 
                                classProbs = TRUE,summaryFunction = twoClassSummary,
                                allowParallel = T, verboseIter = T)
      rule = as.formula(paste0(outcome, '~', str_flatten(c(ft_sel, cov_name), '+')))
      caret_fit = train(rule, data = data_clean, method="rf", tuneGrid = rfGrid,
                        trControl=fitControl, metric = 'ROC', verbosity = 0)
      stopCluster(cl)
      # plot(caret_fit)
      metric = caret_fit$results %>% filter(mtry==caret_fit$bestTune$mtry[1])
      imp = caret_fit$finalModel$importance
      cat('ROC AUC on test set (CV):', round(metric$ROC, 4), '\n')
      cv_tab = rbind(cv_tab, data.frame(outcome, ft_type, sample_size = nrow(data_clean), 
                                        feature_count = ft_count, 
                                        roc_auc=metric$ROC, sensitivity=metric$Sens, specificity=metric$Spec,
                                        roc_auc_sd = metric$ROCSD, sensitivity_sd=metric$SensSD, specificity_sd=metric$SpecSD))
      imp_tab = rbind(imp_tab, data.frame(outcome, ft_type, sample_size = nrow(data_clean),
                                          feature_count = ft_count, ft_name = rownames(imp),
                                          MeanDecreaseGini = imp[,1]))
      
      ## random forest validation ---------------------------------------
      y_pred = predict(caret_fit, newdata = val_df, type = "prob")
      roc_curve = roc(val_df[,outcome], y_pred$x1, direction = '<', levels = c('x0','x1'))
      roc_auc = auc(roc_curve)
      y_pred2 = predict(caret_fit, newdata = val_df)
      sensitivity = caret::sensitivity(y_pred2, val_df[,outcome], 'x0')
      specificity = caret::specificity(y_pred2, val_df[,outcome], 'x1')
      cat('ROC AUC on validation set:', round(roc_auc, 4), '\n')
      val_tab = rbind(val_tab, data.frame(outcome, ft_type, sample_size = nrow(data_clean), 
                                          feature_count = ft_count, 
                                          roc_auc, sensitivity, specificity))
    }
    write.xlsx(cv_tab, paste0('results/predict_test/',outcome,'_prediction_multiomics_cv_test.xlsx'))
    write.xlsx(imp_tab, paste0('results/predict_test/',outcome,'_prediction_multiomics_feature_imp.xlsx'))
    write.xlsx(val_tab, paste0('results/predict_test/',outcome,'_prediction_multiomics_validation.xlsx'))
  }
}

# Define best-simple model for time_to_delivery prediction ---------------------------------------------------------
rlt_tab = read.xlsx('results/predict_test/wk_to_delivery2_prediction_multiomics_cv_test.xlsx')
val_tab = read.xlsx('results/predict_test/wk_to_delivery2_prediction_multiomics_validation.xlsx')
val_tab = val_tab %>% select(1,2,4,5) %>% mutate(roc_auc2 = as.numeric(roc_auc)) %>% select(-roc_auc)
best_auc = rlt_tab %>% 
  left_join(val_tab) %>% 
  group_by(outcome, ft_type) %>% 
  mutate(best_k = find_best_auc2(roc_auc, roc_auc2, feature_count, eps=0.01)) %>% 
  filter(feature_count == best_k | (feature_count==0 & ft_type=='Virome+Bacteriome+Metabolome')) %>% select(-best_k)

# ROC of best-simple model for time_to_delivery prediction ----------------------------------------------------
# internal cross-validation data (within 8 weeks)
data_all = data_all %>% mutate(wk_to_delivery = wk_delivery-wk) %>% 
  relocate(wk_delivery, .after = group) %>% 
  relocate(wk_to_delivery, .after = wk)
data_wk8 = data_all %>% filter(wk_to_delivery<=8) %>% 
  mutate(wk_to_delivery2 = as.numeric(wk_to_delivery<2),
         wk_to_delivery4 = as.numeric(wk_to_delivery<4))

# external validation data (within 8 weeks)
data_wk8_val = data_val %>% filter(wk_to_delivery<=8) %>% 
  mutate(wk_to_delivery2 = as.numeric(wk_to_delivery<2),
         wk_to_delivery4 = as.numeric(wk_to_delivery<4))

seed = 123
roc_tab = roc_tab_val =  c()
auc_sd_val = c()
for (ll in 1:nrow(best_auc)){
  outcome = best_auc$outcome[ll]
  if (best_auc$feature_count[ll]==0){
    ft_type = 'Baseline'
    ft_name = c()
  } else{
    ft_type = best_auc$ft_type[ll]
    ft_name = ft_list[[ft_type]]
  }
  # screen baseline variables
  cov_name_all = c('wk','age','BMI_prep','parity','smk','drk','no_inflam_prep',"transit_grp2",
                   "cat_carbo","cat_meat","cat_egg","cat_dairy","cat_vege","cat_fruit")
  cov_name = c()
  for (cov in cov_name_all){
    rule_univ = as.formula(paste0(outcome, " ~ ", cov))
    fit_univ = glm(rule_univ, data = data_wk8, family = binomial)
    pv_univ = drop1(fit_univ, test = "Chisq")[2, "Pr(>Chi)"]
    # cat(cov, pv_univ, '\n')
    if (!is.na(pv_univ) && pv_univ < 0.25){
      cov_name = c(cov_name, cov)
    }
  }
  data_merge = data_wk8 %>% select(id, all_of(c(outcome, ft_name, cov_name)))
  data_merge = data_merge[complete.cases(data_merge),] %>% data.frame()
  
  # internal cross-validation
  data_clean = data_merge %>% select(all_of(c(outcome, ft_name, cov_name)))
  data_clean[,outcome] = factor(data_clean[,outcome], levels = 0:1, labels = c('x0','x1'))
  # external validation
  val_df = data_wk8_val %>% select(id, all_of(c(outcome, ft_name, cov_name))) %>% data.frame()
  val_df[,outcome] = factor(val_df[,outcome], levels = 0:1, labels = c('x0','x1'))
  
  ft_count = best_auc$feature_count[ll]
  cat('#### Outcome: ', outcome, ', Data type: ', ft_type, ', Feature count: ', ft_count, ' ####\n', sep='')
  ## feature selection --------------------------------
  set.seed(seed)
  if (ft_count>0){
    mrmr_ft = data_clean %>% select(all_of(c(outcome, ft_name)))
    mrmr_ft[,outcome] = as.numeric(mrmr_ft[,outcome]=='x1')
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
                            search = 'grid', savePredictions = 'all',
                            classProbs = TRUE,summaryFunction = twoClassSummary,
                            allowParallel = T, verboseIter = T)
  rule = as.formula(paste0(outcome, '~', str_flatten(c(ft_sel, cov_name), '+')))
  caret_fit = train(rule, data = data_clean, method="rf", tuneGrid = rfGrid,
                    trControl=fitControl, metric = 'ROC', verbosity = 0)
  stopCluster(cl)
  
  best_mtry =  caret_fit$bestTune$mtry[1]
  roc_list = caret_fit$pred %>%
    filter(mtry == best_mtry) %>%
    group_by(Resample) %>%
    do(roc_obj = roc(.$obs, .$x1, direction='<', quiet = TRUE)) %>%
    mutate(auc = as.numeric(auc(roc_obj)))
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
  roc_tab = rbind(roc_tab, cbind(outcome, ft_type, mean_roc))
  
  ## random forest validation -------------------------------------
  y_pred = predict(caret_fit, newdata = val_df, type = "prob")
  roc_curve = roc(val_df[,outcome], y_pred$x1, direction = '<', levels = c('x0','x1'))
  auc_sd = sqrt(var(roc_curve, method = 'bootstrap'))
  cat(sprintf('ROC AUC (Val): %.4f, %.4f\n', as.numeric(best_auc$roc_auc2[ll]), as.numeric(roc_curve$auc)))
  roc_data = data.frame(sens = roc_curve$sensitivities,
                        spec = roc_curve$specificities) %>%
    arrange(sens, desc(spec)) %>% 
    mutate(fpr = 1 - spec)
  roc_tab_val = rbind(roc_tab_val, cbind(outcome, ft_type, roc_data))
  auc_sd_val = rbind(auc_sd_val, data.frame(outcome, ft_type, ft_count, roc_auc_sd = auc_sd))
}
write.xlsx(roc_tab, 'results/predict_test/wk_to_delivery2_prediction_multiomics_cv_roc.xlsx')
write.xlsx(roc_tab_val, 'results/predict_test/wk_to_delivery2_prediction_multiomics_val_roc.xlsx')
write.xlsx(auc_sd_val, 'results/predict_test/wk_to_delivery2_prediction_multiomics_val_auc_sd.xlsx')

