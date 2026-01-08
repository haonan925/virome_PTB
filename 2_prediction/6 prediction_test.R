##############################################################################
# Analyses in Fig 6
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

# loading data and feature sets -----------------------------------------------------------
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

# multi-omics feature sets
vlist = read.xlsx('results/diff_contigs_preterm_mixed.xlsx')
vlist = vlist %>% filter(pv_FDR<0.2) %>% pull(exposure) %>% unique()
vlist = filter_ft_sd(vlist, data_all, data_val, sd_thre = 0.5)
vname_std = data.frame(ID = vlist, name = vlist, source = 'Virome')

blist = read.xlsx('results/diff_16s_preterm_clr_iphop_all.xlsx')
bname_std = blist %>% filter(pv_FDR<0.2) %>% select(ID = exposure, name = genus2) %>% unique() %>% mutate(source= 'Bacteriome')
blist = blist %>% filter(pv_FDR<0.2) %>% pull(exposure) %>% unique()
blist = filter_ft_sd(blist, data_all, data_val, sd_thre = 0.5)

mlist = read.xlsx('results/diff_metabolite_preterm_logz.xlsx')
mname_std = mlist %>% filter(pv_FDR<0.05) %>% select(ID = exposure, name = sugg_cmpd_name) %>% unique() %>% mutate(source= 'Metabolome')
mlist = mlist %>% filter(pv_FDR<0.05) %>% pull(exposure) %>% unique()
mlist = filter_ft_sd(mlist, data_all, data_val, sd_thre = 0.5)

ft_list = list(vlist, blist, mlist, c(vlist, blist), c(vlist, mlist), c(blist, mlist), c(vlist, blist, mlist))
names(ft_list) = c('Virome','Bacteriome','Metabolome',
                   'Virome+Bacteriome', 'Virome+Metabolome', 'Bacteriome+Metabolome',
                   'Virome+Bacteriome+Metabolome')
cname_std = data.frame(ID = c('age','BMI_prep','smk','drk','no_inflam_prep'),
                       name = c('Maternal age','Pre-pregnancy BMI','Smoking status','Drinking status','Pre-pregnancy inflammation'),
                       source = 'Covariates')
name_std = bind_rows(vname_std, bname_std, mname_std, cname_std)
write.xlsx(name_std, 'data/prediction_feature_standard_name.xlsx')

# internal cross-validation for PTB prediction ----------------------------------------------------
# i = 1; t = 'T2'; ft_count = 5
seed = 1111
cv_tab = imp_tab = c()
for (i in 1:length(ft_list)){
  ft_type = names(ft_list)[i]
  ft_name = ft_list[[i]]
  cov_name = c('age','BMI_prep','smk','drk','no_inflam_prep')
  data_merge = data_all %>% select(id, period, group, all_of(c(ft_name, cov_name)))
  data_merge = data_merge[complete.cases(data_merge),]
  
  for (t in c('T1','T2','T3')){
    set.seed(seed)
    data_clean = data_merge %>% filter(period == t) %>% 
      select(group, all_of(c(ft_name, cov_name)))
    data_clean$group = factor(data_clean$group, levels = 0:1, labels = c('x0','x1'))
    max_len = length(ft_name)
    
    for (ft_count in c(0:19, seq(20, min(max_len, 50), 5))){
      cat('#### Outcome: preterm, Data type: ', ft_type, ', Period: ', t, ', Feature count: ', ft_count, ' ####\n', sep='')
      ## feature selection --------------------------------
      if (ft_count>0){
        set.seed(seed)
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
      rfGrid = expand.grid(mtry = 1:(ft_count + length(cov_name)))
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

# internal cross-validation/external validation for time_to_delivery prediction -----------------------------------------------------------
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

# i = 2; outcome = 'wk_to_delivery2'; ft_count = 20;
seed = 9999 
for (outcome in c('wk_to_delivery2','wk_to_delivery4')){
  cv_tab = val_tab = imp_tab = c()
  for (i in 1:length(ft_list)){
    ft_type = names(ft_list)[i]
    ft_name = ft_list[[i]]
    cov_name = c()
    data_merge = data_wk8 %>% select(id, all_of(c(outcome, ft_name, cov_name)))
    data_merge = data_merge[complete.cases(data_merge),] %>% data.frame()
    
    # internal cross-validation
    data_clean = data_merge %>% select(all_of(c(outcome, ft_name, cov_name)))
    data_clean[,outcome] = factor(data_clean[,outcome], levels = 0:1, labels = c('x0','x1'))
    max_len = length(ft_name)
    # external validation
    val_df = data_wk8_val %>% select(id, all_of(c(outcome, ft_name, cov_name))) %>% data.frame()
    val_df[,outcome] = factor(val_df[,outcome], levels = 0:1, labels = c('x0','x1'))
    
    for (ft_count in seq(1, min(max_len, 50), 1)){
      cat('#### Outcome: ', outcome, ', Data type: ', ft_type, ', Feature count: ', ft_count, ' ####\n', sep='')
      ## feature selection --------------------------------
      if (ft_count>0){
        set.seed(seed)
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
      rfGrid = expand.grid(mtry = 1:(ft_count + length(cov_name)))
      fitControl = trainControl(method = "repeatedcv", number = 5, repeats = 5,
                                search = 'grid', 
                                classProbs = TRUE,summaryFunction = twoClassSummary,
                                allowParallel = T, verboseIter = T)
      rule = as.formula(paste0(outcome, '~', str_flatten(c(ft_sel, cov_name), '+')))
      caret_fit = train(rule, data = data_clean, method="rf", tuneGrid = rfGrid,
                        trControl=fitControl, metric = 'ROC', verbosity = 0)
      stopCluster(cl)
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

# internal cross-validation/external validation for gestational week prediction --------------------------------------------------
# i = 3; outcome = 'wk'; ft_count = 20;
seed = 1111
for (outcome in c('wk')){
  cv_tab = val_tab = imp_tab = c()
  for (i in 1:length(ft_list)){
    ft_type = names(ft_list)[i]
    ft_name = ft_list[[i]]
    cov_name = c()
    data_merge = data_all %>% select(id, all_of(c(outcome, ft_name, cov_name)))
    data_merge = data_merge[complete.cases(data_merge),] %>% data.frame()
    
    # internal cross-validation
    data_clean = data_merge %>% select(all_of(c(outcome, ft_name, cov_name)))
    max_len = length(ft_name)
    # external validation
    val_df = data_val %>% select(id, all_of(c(outcome, ft_name, cov_name))) %>% data.frame()
    
    for (ft_count in c(1:19, seq(20, min(max_len, 50), 5))){
      cat('#### Outcome: ', outcome, ', Data type: ', ft_type, ', Feature count: ', ft_count, ' ####\n', sep='')
      ## feature selection --------------------------------
      if (ft_count>0){
        set.seed(seed)
        mrmr_ft = data_clean %>% select(all_of(c(outcome, ft_name)))
        mrmr_fit = mRMR.classic(data = mRMR.data(data = mrmr_ft), target_indices = 1, feature_count = ft_count)
        ft_sel = names(mrmr_ft)[mrmr_fit@filters[[1]]]
      } else{
        ft_sel = c()
      }
      ## random forest cv-test ---------------------------------------
      cl <- makeCluster(16)
      registerDoParallel(cl)
      # 5-fold cv for hyperparameter tuning
      rfGrid = expand.grid(mtry = 1:(ft_count + length(cov_name)))
      fitControl = trainControl(method = "repeatedcv", number = 5, repeats = 5,
                                verboseIter = T, search = 'grid', allowParallel = T)
      rule = as.formula(paste0(outcome, '~', str_flatten(c(ft_sel, cov_name), '+')))
      caret_fit = train(rule, data = data_clean, method="rf", tuneGrid = rfGrid,
                        trControl=fitControl, metric = 'RMSE', verbosity = 0)
      stopCluster(cl)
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
      val_tab = rbind(val_tab, data.frame(outcome, ft_type, sample_size = nrow(data_clean),
                                          feature_count = ft_count,
                                          RMSE=rmse, MAE=mae, Rsquared=r_squared))
    }
    write.xlsx(cv_tab, paste0('results/predict_test/',outcome,'_prediction_multiomics_cv_test.xlsx'))
    write.xlsx(imp_tab, paste0('results/predict_test/',outcome,'_prediction_multiomics_feature_imp.xlsx'))
    write.xlsx(val_tab, paste0('results/predict_test/',outcome,'_prediction_multiomics_validation.xlsx'))
  }
}



