##############################################################################
# Analyses in Fig 6; gestational week prediction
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
# library(rfPermute)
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
# bacteria
bdiff = read.xlsx('results/diff_16s_preterm_clr_iphop_all.xlsx')
blist = bdiff %>% pull(exposure) %>% unique()
blist = intersect(blist, names(data_val))
# metabolite
mlist = read.xlsx('results/diff_metabolite_preterm_logz.xlsx')
mlist = mlist %>% pull(exposure) %>% unique()
mlist = intersect(mlist, names(data_val))

ft_list = list(vlist, blist, mlist, c(vlist, blist), c(vlist, mlist), c(blist, mlist), c(vlist, blist, mlist))
names(ft_list) = c('Virome','Bacteriome','Metabolome',
                   'Virome+Bacteriome', 'Virome+Metabolome', 'Bacteriome+Metabolome',
                   'Virome+Bacteriome+Metabolome')

# internal cross-validation/external validation for gestational week prediction --------------------------------------------------
# i = 3; outcome = 'wk'; ft_count = 20;
seed = 123
for (outcome in c('wk')){
  cv_tab = val_tab = imp_tab = c()
  cov_name_all = c('age','BMI_prep','parity','smk','drk','no_inflam_prep',"transit_grp2",
                   "cat_carbo","cat_meat","cat_egg","cat_dairy","cat_vege","cat_fruit")
  cov_name = c()
  for (cov in cov_name_all){
    rule_univ = as.formula(paste0(outcome, " ~ ", cov))
    fit_univ = glm(rule_univ, data = data_all, family = gaussian)
    pv_univ = drop1(fit_univ, test = "Chisq")[2, "Pr(>Chi)"]
    # cat(cov, pv_univ, '\n')
    if (!is.na(pv_univ) && pv_univ < 0.25){
      cov_name = c(cov_name, cov)
    }
  }
  for (i in 1:length(ft_list)){
    ft_type = names(ft_list)[i]
    ft_name = ft_list[[i]]
    data_merge = data_all %>% select(id, all_of(c(outcome, ft_name, cov_name)))
    data_merge = data_merge[complete.cases(data_merge),] %>% data.frame()
    
    # internal cross-validation
    data_clean = data_merge %>% select(all_of(c(outcome, ft_name, cov_name)))
    max_len = length(ft_name)
    # external validation
    val_df = data_val %>% select(id, all_of(c(outcome, ft_name, cov_name))) %>% data.frame()
    for (ft_count in c(0:19, seq(20, min(max_len, 50), 1))){
      cat('#### Outcome: ', outcome, ', Data type: ', ft_type, ', Feature count: ', ft_count, ' ####\n', sep='')
      set.seed(seed)
      ## feature selection --------------------------------
      if (ft_count>0){
        mrmr_ft = data_clean %>% select(all_of(c(outcome, ft_name)))
        mrmr_fit = mRMR.classic(data = mRMR.data(data = mrmr_ft), target_indices = 1, feature_count = ft_count)
        ft_sel = names(mrmr_ft)[mrmr_fit@filters[[1]]]
      } else{
        ft_sel = c()
      }
      ## random forest cv-test ---------------------------------------
      cl <- makeCluster(30)
      registerDoParallel(cl)
      # 5-fold cv for hyperparameter tuning
      rfGrid = expand.grid(mtry = 1:min(ft_count + length(cov_name), 20))
      fitControl = trainControl(method = "repeatedcv", number = 5, repeats = 5,
                                verboseIter = T, search = 'grid', allowParallel = T)
      rule = as.formula(paste0(outcome, '~', str_flatten(c(ft_sel, cov_name), '+')))
      caret_fit = train(rule, data = data_clean, method="rf", tuneGrid = rfGrid,
                        trControl=fitControl, metric = 'RMSE', verbosity = 0)
      stopCluster(cl)
      # plot(caret_fit)
      metric = caret_fit$results %>% filter(mtry==caret_fit$bestTune$mtry[1])
      imp = caret_fit$finalModel$importance
      cat('RMSE on test set (CV):', round(metric$RMSE, 4), '\t')
      cat('R squared on test set (CV):', round(metric$Rsquared, 4), '\n')
      cv_tab = rbind(cv_tab, data.frame(outcome, ft_type, sample_size = nrow(data_clean),
                                        feature_count = ft_count,
                                        metric %>% select(-mtry)))
      imp_tab = rbind(imp_tab, data.frame(outcome, ft_type, sample_size = nrow(data_clean),
                                          feature_count = ft_count, ft_name = rownames(imp),
                                          IncNodePurity = imp[,1]))
      
      ## random forest validation ---------------------------------------
      y_pred = predict(caret_fit, newdata = val_df)
      rmse = sqrt(mean((val_df[,outcome] - y_pred)^2))
      mae = mean(abs(val_df[,outcome] - y_pred))
      r_squared = 1 - sum((val_df[,outcome] - y_pred)^2) / sum((val_df[,outcome] - mean(val_df[,outcome]))^2)
      cat('RMSE on validation set:', round(rmse, 4), '\t')
      cat('rho on validation set:', round(cor(val_df[,outcome], y_pred), 4), '\t')
      cat('R squared on validation set:', round(r_squared, 4), '\n')
      # varImp(caret_fit)
      val_tab = rbind(val_tab, data.frame(outcome, ft_type, sample_size = nrow(data_clean),
                                          feature_count = ft_count,
                                          RMSE=rmse, MAE=mae, Rsquared=r_squared))
    }
    write.xlsx(cv_tab, paste0('results/predict_test/',outcome,'_prediction_multiomics_cv_test.xlsx'))
    write.xlsx(imp_tab, paste0('results/predict_test/',outcome,'_prediction_multiomics_feature_imp.xlsx'))
    write.xlsx(val_tab, paste0('results/predict_test/',outcome,'_prediction_multiomics_validation.xlsx'))
  }
}
