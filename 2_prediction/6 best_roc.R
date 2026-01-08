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

# multi-omics feature sets
vlist = read.xlsx('results/diff_contigs_preterm_mixed.xlsx')
vlist = vlist %>% filter(pv_FDR<0.2) %>% pull(exposure) %>% unique()
vlist = filter_ft_sd(vlist, data_all, data_val, sd_thre = 0.5)

blist = read.xlsx('results/diff_16s_preterm_clr_iphop_all.xlsx')
blist = blist %>% filter(pv_FDR<0.2) %>% pull(exposure) %>% unique()
blist = filter_ft_sd(blist, data_all, data_val, sd_thre = 0.5)

mlist = read.xlsx('results/diff_metabolite_preterm_logz.xlsx')
mlist = mlist %>% filter(pv_FDR<0.05) %>% pull(exposure) %>% unique()
mlist = filter_ft_sd(mlist, data_all, data_val, sd_thre = 0.5)

ft_list = list(vlist, blist, mlist, c(vlist, blist), c(vlist, mlist), c(blist, mlist), c(vlist, blist, mlist))
names(ft_list) = c('Virome','Bacteriome','Metabolome',
                   'Virome+Bacteriome', 'Virome+Metabolome', 'Bacteriome+Metabolome',
                   'Virome+Bacteriome+Metabolome')

# Define best-simple model for PTB prediction ---------------------------------------------------------
rlt_tab = read.xlsx('results/predict_test/metab_0.05/preterm_prediction_multiomics_cv_test.xlsx')
best_auc = rlt_tab %>% 
  group_by(outcome, period, ft_type) %>% 
  mutate(best_k = find_best_auc(roc_auc, feature_count, eps=0.02)) %>% 
  filter(feature_count == best_k) %>% select(-best_k)

# ROC of best-simple model for PTB prediction ----------------------------------------------------
seed = 1111
roc_tab =  c()
for (ll in 1:nrow(best_auc)){
  ft_type = best_auc$ft_type[ll]
  ft_name = ft_list[[ft_type]]
  cov_name = c('age','BMI_prep','smk','drk','no_inflam_prep')
  data_merge = data_all %>% select(id, period, group, all_of(c(ft_name, cov_name)))
  data_merge = data_merge[complete.cases(data_merge),]
  
  t = best_auc$period[ll]
  set.seed(seed)
  data_clean = data_merge %>% filter(period == t) %>% 
    select(group, all_of(c(ft_name, cov_name)))
  data_clean$group = factor(data_clean$group, levels = 0:1, labels = c('x0','x1'))
  
  ft_count = best_auc$feature_count[ll]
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
  # check AUC
  trap_auc <- function(x,y) sum( (x[-1]-x[-length(x)]) * (y[-1]+y[-length(y)])/2 )
  mean_curve_auc = trap_auc(mean_roc$fpr, mean_roc$mean_sens)
  cat(sprintf('ROC AUC (CV): %.4f, %.4f, %.4f\n', best_auc$roc_auc[ll], mean(roc_list$auc), mean_curve_auc))
  roc_tab = rbind(roc_tab, cbind(outcome='preterm', period = t, ft_type, mean_roc))
}
write.xlsx(roc_tab, 'results/predict_test/metab_0.05/preterm_prediction_multiomics_cv_roc.xlsx')

# Define best-simple model for time_to_delivery prediction ---------------------------------------------------------
rlt_tab = read.xlsx('results/predict_test/metab_0.05/wk_to_delivery2_prediction_multiomics_cv_test.xlsx')
val_tab = read.xlsx('results/predict_test/metab_0.05/wk_to_delivery2_prediction_multiomics_validation.xlsx')
val_tab = val_tab %>% select(1,2,4,5) %>% mutate(roc_auc2 = as.numeric(roc_auc)) %>% select(-roc_auc)
best_auc = rlt_tab %>% 
  left_join(val_tab) %>% 
  group_by(outcome, ft_type) %>% 
  mutate(best_k = find_best_auc2(roc_auc, roc_auc2, feature_count, eps=0.02)) %>% 
  filter(feature_count == best_k) %>% select(-best_k)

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

seed = 9999
roc_tab = roc_tab_val =  c()
auc_sd_val = c()
for (ll in 1:nrow(best_auc)){
  outcome = best_auc$outcome[ll]
  ft_type = best_auc$ft_type[ll]
  ft_name = ft_list[[ft_type]]
  cov_name = c()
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
                            search = 'grid', sampling = 'up',
                            savePredictions = 'all',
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
  # check AUC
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
write.xlsx(roc_tab, 'results/predict_test/metab_0.05/wk_to_delivery2_prediction_multiomics_cv_roc.xlsx')
write.xlsx(roc_tab_val, 'results/predict_test/metab_0.05/wk_to_delivery2_prediction_multiomics_val_roc.xlsx')
write.xlsx(auc_sd_val, 'results/predict_test/metab_0.05/wk_to_delivery2_prediction_multiomics_val_auc_sd.xlsx')
