################################################################################
# Utility functions for data processing, statistical testing, and visualization
################################################################################
tableNA <- function(...){
  table(..., useNA = 'always')
}
z_trans <- function(x){
  (x-mean(x, na.rm=T))/sd(x, na.rm = T)
}
arcsin_sqrt <- function(x){
  asin(sqrt(x))
}
select_micro <- function(x, min.abundance=1e-4, min.prevalence=0.1){
  # input: count_tab or relab_tab
  abund_mean = colMeans(decostand(x, 'total', 1), na.rm = T)
  prevalence = colMeans(x > 0, na.rm = T)
  names(which(abund_mean > min.abundance & prevalence > min.prevalence))
}
median_func <- function(x, idx){
  return(median(x[idx], na.rm = T))
}
weight_pcor <- function(var1, var2, wt, cov_name, data){
  data = data %>% select(all_of(c(var1, var2, wt, cov_name)))
  data_comp = data[complete.cases(data),]
  data_comp[,wt] = data_comp[,wt]*nrow(data)/nrow(data_comp) # 等比例放大恢复研究人群
  preds_mtx = model.matrix(~., data_comp[,cov_name])[,-1]
  pcor = wtd.partial.cor(x=data_comp[,var1], y=data_comp[,var2], preds=preds_mtx, 
                         weight=data_comp[,wt], collapse = TRUE)
  return(data.frame(Var1=var1, Var2=var2, rho=pcor[1,1], pv=pcor[1,4]))
}
weight_rmcorr <- function(var1, var2, wt, cov.names, dataset){
  datai = dataset %>% select(id, all_of(c(wt, var1, var2, cov.names))) %>% data.frame()
  datai = datai[complete.cases(datai),]
  rule1 = as.formula(paste0(var1,'~(1|id)+',str_flatten(cov.names,'+')))
  fit1 = lmer(rule1, datai, REML = F, weights = datai[,wt])
  res1 = residuals(fit1, type='response')
  rule2 = as.formula(paste0(var2,'~(1|id)+',str_flatten(cov.names,'+')))
  fit2 = lmer(rule2, datai, REML = F, weights = datai[,wt])
  res2 = residuals(fit2, type='response')
  fit = weights::wtd.cor(res1, res2, weight = datai[,wt])
  rho = fit[1,1]
  pv = fit[1,4]
  return(data.frame(Var1=var1, Var2=var2, rho, pv))
}
weighted_dist_R2 <- function(dist_obj, y, w) {
  if (inherits(dist_obj, "dist")) {
    D = as.matrix(dist_obj)
  } else {
    D = as.matrix(dist_obj)
  }
  n = nrow(D)
  if (length(y) != n || length(w) != n) stop("Length of y / w must match distance size.")
  y = as.numeric(y)
  w = as.numeric(w)
  D2 = D^2
  
  a = w / sum(w)
  C = diag(n) - matrix(1, n, 1) %*% t(a)
  B = -0.5 * C %*% D2 %*% t(C)
  Wsqrt = diag(sqrt(w), n, n)
  Bw = Wsqrt %*% B %*% Wsqrt
  X = cbind(Intercept = 1, Y = y)
  Xw = Wsqrt %*% X
  XtX = t(Xw) %*% Xw
  H = Xw %*% solve(XtX) %*% t(Xw)
  
  SS_total = sum(diag(Bw))
  SS_model = sum(diag(H %*% Bw))
  R2 = SS_model / SS_total
  R2
}
get_PCA_dim <- function(M1, ndim = 2){
  tmp = as.matrix(M1)
  obj = prcomp(tmp, center = T, scale. = F)
  df = data.frame(tmp %*% obj$rotation[,1:ndim])
  print(obj)
  cont_dim = (obj$sdev[1:ndim])^2/sum(obj$sdev^2)*100
  colnames(df) <- paste0("PC", 1:ndim)
  return(list(df=df, contr=cont_dim))
}
get_PC <- function(X, thre = 0.9, ndim = NULL){
  X = as.matrix(X)
  obj = prcomp(X, center = T, scale. = F)
  cont_dim = (obj$sdev)^2/sum(obj$sdev^2)
  cum_cont = cumsum(cont_dim)
  if (is.null(ndim)){
    ndim = which(cum_cont > thre)[1]
  }
  df = data.frame(X %*% obj$rotation[,1:ndim])
  colnames(df) <- paste0("PC", 1:ndim)
  return(list(df=df, contr=cum_cont[ndim]))
}
wt.mediation.binary <- function(X, M, Y, data, cov.names){
  data = data %>% data.frame() %>% 
    mutate(wt = ifelse(group==1, 314/6983/0.5, (1 - 314/6983)/0.5), .after = group)
  data$wt = data$wt / mean(data$wt)
  datai = data[complete.cases(data %>% dplyr::select(all_of(c(X,M,Y)))),]
  datai[,X] = z_trans(datai[,X])
  
  rule_med =  as.formula(paste0(M,'~',X,'+',str_flatten(cov.names,'+')))
  fit_med = lm(rule_med, datai, weights = wt)
  fit_med$call$formula = rule_med
  rule_out = as.formula(paste0(Y,'~',str_flatten(c(X,M,cov.names),'+')))
  fit_out = glm(rule_out, datai, family=binomial(), weights = wt)
  fit_out$call$formula = rule_out
  set.seed(9999)
  med.out = mediation::mediate(fit_med, fit_out, treat = X, mediator = M,
                               treat.value = 1, control.value = 0, boot = TRUE, sims = 2000)
  rlt = summary(med.out)
  TE = rlt$tau.coef
  TE.pv = rlt$tau.p
  prop = rlt$n.avg
  prop.pv = rlt$n.avg.p
  ADE = rlt$z.avg
  ADE.pv = rlt$z.avg.p
  ACME = rlt$d.avg
  ACME.pv = rlt$d.avg.p
  return(data.frame(X, M, TE, TE.pv, prop, prop.pv, ADE, ADE.pv, ACME, ACME.pv))
}
generate_mtry_grid <- function(num_features) {
  base_mtry <- round(sqrt(num_features))
  mtry_values <- unique(c(
    max(1, base_mtry - 2),         
    max(1, base_mtry - 1),     
    base_mtry,                   
    min(base_mtry + 1, num_features),
    min(base_mtry + 2, num_features),
    min(round(num_features / 3), num_features), 
    min(round(num_features / 2), num_features)
  ))
  if (num_features > 50) {
    mtry_values <- c(mtry_values, min(round(num_features * 0.7), num_features))
  }
  mtry_values <- sort(unique(mtry_values))
  tuneGrid <- expand.grid(mtry = mtry_values)
  return(tuneGrid)
}
filter_ft_sd <- function(ft_list, data_d, data_v, sd_thre = 0.5){
  sd_d = apply(data_d %>% select(all_of(ft_list)), 2, sd)
  sd_v = apply(data_v %>% select(all_of(ft_list)), 2, sd)
  names(which(sd_v > 0.5*sd_d))
}
get_dist_pair <- function(group){
  idx = expand.grid(i = 1:length(group), j = 1:length(group))
  idx = idx %>% filter(i < j)
  idx$group_i = group[idx$i]
  idx$group_j = group[idx$j]
  idx = idx %>% filter(group_i==group_j)
  return(idx)
}
metab_std_name <- function(x){
  name_mapping <- c(
    "L-Glutamic acid" = "L-Glutamate",
    "L-Aspartic acid" = "L-Aspartate",
    "L-Asparagine Anhydrous" = "L-Asparagine",
    "S-(5-Adenosy)-L-Homocysteine" = "S-Adenosylhomocysteine",
    "Ureidosuccinic acid" = "N-Carbamoyl-L-Aspartate",
  )
  x = str_replace(x, 'Acid', 'acid')
  ifelse(x %in% names(name_mapping), name_mapping[x], x)
}
genus_std_name <- function(x){
  name_mapping <- c(
    'Burkholderia-Caballeronia-Paraburkholderia'='Burkholderia',
    'Escherichia-Shigella'='Escherichia'
  )
  x = str_remove(x, '^g__')
  ifelse(x %in% names(name_mapping), name_mapping[x], x)
}
plot_prediction_file <- function(filename, metric=NULL, title, free_y=FALSE){
  rlt_tab = read.xlsx(filename)
  metric_list = c("roc_auc","pr_auc","f1_score","sensitivity","specificity","precision","RMSE","MAE","Rsquared")
  metric_list = metric_list[metric_list %in% names(rlt_tab)]
  if (!is.null(metric)){
    metric_list = metric[metric %in% metric_list]
  }
  rlt_tab = rlt_tab %>% mutate_at(metric_list, as.numeric) %>% 
    select(ft_type, feature_count, all_of(metric_list)) %>% 
    reshape2::melt(id.vars = 1:2)
  rlt_tab$ft_type = factor(rlt_tab$ft_type, levels = c('Virome', 'Bacteriome', 'Metabolome',
                                                       'Virome+Bacteriome', 'Virome+Metabolome', 'Bacteriome+Metabolome',
                                                       'Virome+Bacteriome+Metabolome'))
  type_col = c("#FF8882", "#839B97", "#4A7B9D","#9B6B6C","#6E7582","#B6A39E",'black')
  ggplot(rlt_tab, aes(x=feature_count, y=value, group=ft_type, color = ft_type))+
    facet_wrap(~variable, scales = ifelse(free_y, 'free_y', 'fixed'))+
    geom_line()+
    geom_point(size = 0.4)+
    labs(x = "Number of selected markers", y = "", color = "Models", title = title)+
    scale_color_manual(values = type_col) +
    theme_bw() +
    theme(panel.grid = element_blank(),
          panel.background = element_blank(),
          strip.background = element_rect(fill = "grey90", color = 'black'),
          strip.text = element_text(size = 10),
          axis.title = element_text(size = 10, color = "black"),
          axis.text = element_text(size = 9, color = 'black'))
}
plot_prediction_file_preterm <- function(filename, metric=NULL, title, free_y=FALSE){
  rlt_tab = read.xlsx(filename)
  metric_list = c("roc_auc","pr_auc","f1_score","sensitivity","specificity","precision","RMSE","MAE","Rsquared")
  metric_list = metric_list[metric_list %in% names(rlt_tab)]
  if (!is.null(metric)){
    metric_list = metric[metric %in% metric_list]
  }
  rlt_tab = rlt_tab %>% mutate_at(metric_list, as.numeric) %>% 
    select(period, ft_type, feature_count, all_of(metric_list)) %>% 
    reshape2::melt(id.vars = 1:3)
  rlt_tab$ft_type = factor(rlt_tab$ft_type, levels = c('Virome', 'Bacteriome', 'Metabolome',
                                                       'Virome+Bacteriome', 'Virome+Metabolome', 'Bacteriome+Metabolome',
                                                       'Virome+Bacteriome+Metabolome'))
  type_col = c("#FF8882", "#839B97", "#4A7B9D","#9B6B6C","#6E7582","#B6A39E",'black')
  ggplot(rlt_tab, aes(x=feature_count, y=value, group=ft_type, color = ft_type))+
    facet_grid(period~variable, scales = ifelse(free_y, 'free_y', 'fixed'))+
    geom_line()+
    geom_point(size = 0.4)+
    labs(x = "Number of selected markers", y = "", color = "Models", title = title)+
    scale_color_manual(values = type_col) +
    theme_bw() +
    theme(panel.grid = element_blank(),
          panel.background = element_blank(),
          strip.background = element_rect(fill = "grey90", color = 'black'),
          strip.text = element_text(size = 10),
          axis.title = element_text(size = 10, color = "black"),
          axis.text = element_text(size = 9, color = 'black'))
}
find_best_auc <- function(auc, ft_count, eps = 0){
  ft_count[which(auc >= (max(auc) - eps))][1]
}
find_best_auc2 <- function(auc1, auc2, ft_count, eps = 0){
  idx = which(auc1 >= (max(auc1) - eps))
  ft_count[idx[which.max(auc2[idx])]]
}
