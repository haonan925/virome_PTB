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
  abund_mean = colMeans(decostand(x, 'total', 1), na.rm = T)
  prevalence = colMeans(x > 0, na.rm = T)
  names(which(abund_mean > min.abundance & prevalence > min.prevalence))
}
median_func <- function(x, idx){
  return(median(x[idx], na.rm = T))
}
clean_vcontact_name <- function(name_vec) {
  sapply(name_vec, function(x){
    if (!str_detect(x, "novel_family")) {
      return(x)
    }
    fam_num <- str_extract(x, "(?<=novel_family_)\\d+")
    ord_num <- str_extract(x, "(?<=novel_order_)\\d+")
    tax <- case_when(
      str_detect(x, "Duplodnaviria\\|Monodnaviria") ~ "Duplodnaviria|Monodnaviria",
      str_detect(x, "Duplodnaviria") ~ "Duplodnaviria",
      str_detect(x, "Monodnaviria") ~ "Monodnaviria",
      str_detect(x, "Caudoviricetes") ~ "Caudoviricetes",
      str_detect(x, "Crassvirales") ~ "Crassvirales",
      str_detect(x, "Petitvirales") ~ "Petitvirales",
      TRUE ~ "Unclassified virus"
    )
    if (str_detect(x, "novel_order")) {
      return(paste0(tax, " novel F", fam_num, " (O", ord_num, ")"))
    }
    paste0(tax, " novel F", fam_num)
  })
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
  datai$wt = datai[,wt]
  rule1 = as.formula(paste0(var1,'~(1|id)+',str_flatten(cov.names,'+')))
  fit1 = lmer(rule1, datai, REML = F, weights = wt)
  res1 = residuals(fit1, type='response')
  rule2 = as.formula(paste0(var2,'~(1|id)+',str_flatten(cov.names,'+')))
  fit2 = lmer(rule2, datai, REML = F, weights = wt)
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
  
  # 加权中心化矩阵 C_w = I - 1 a^T, 其中 a = w / sum(w)
  a = w / sum(w)
  C = diag(n) - matrix(1, n, 1) %*% t(a)
  
  # 加权 Gower 双中心化 (与未加权差异在中心向量 a)
  # B 类似于“内积”矩阵（可能含负特征值；对于非欧氏距离是正常的）
  B = -0.5 * C %*% D2 %*% t(C)
  
  # 将权重通过平方根放入：Bw = W^{1/2} B W^{1/2}
  Wsqrt = diag(sqrt(w), n, n)
  Bw = Wsqrt %*% B %*% Wsqrt
  
  # 设计矩阵 X（含截距 + 连续变量）
  X = cbind(Intercept = 1, Y = y)
  Xw = Wsqrt %*% X    # 加权后的设计矩阵
  XtX = t(Xw) %*% Xw
  if (rcond(XtX) < 1e-12) stop("设计矩阵 (加权后) 近似奇异。")
  
  # 加权 Hat 矩阵 H = Xw (Xw'Xw)^{-1} Xw'
  H = Xw %*% solve(XtX) %*% t(Xw)
  
  # 总平方和 (类似 inertia)
  SS_total = sum(diag(Bw))
  if (SS_total <= 0) stop("总平方和(加权) <= 0，可能全部距离为0 或 权重问题。")
  
  # 模型解释平方和
  SS_model = sum(diag(H %*% Bw))
  
  # 计算 R²
  R2 = SS_model / SS_total
  R2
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
my.mediation.binary <- function(X, M, Y, data, cov.names){
  # X='s8110112.contig770'
  # M = 'MEDN1395'
  # Y = 'group'
  # data = data_merge
  # cov.names = cov_name

  datai = data[complete.cases(data %>% dplyr::select(all_of(c(X,M,Y)))),]
  datai[,X] = z_trans(datai[,X])
  
  rule_med = paste0(M,'~',X,'+',str_flatten(cov.names,'+'))
  fit_med = lm(as.formula(rule_med), datai)
  rule_out = paste0(Y,'~',str_flatten(c(X,M,cov.names),'+'))
  fit_out = glm(as.formula(rule_out), datai, family=binomial())
  # 均值丰度提升一个标准差带来的效应
  set.seed(9999)
  med.out = mediation::mediate(fit_med, fit_out, treat = X, mediator = M, 
                               treat.value = 1, control.value = 0, sims = 2000)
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
filter_ft_sd <- function(ft_list, data_d, data_v, sd_thre = 0.5){
  ft_list = intersect(ft_list, names(data_v))
  sd_d = apply(data_d %>% select(all_of(ft_list)), 2, sd)
  sd_v = apply(data_v %>% select(all_of(ft_list)), 2, sd)
  names(which(sd_v > sd_thre*sd_d))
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
    ""
  )
  x = str_replace(x, 'Acid', 'acid')
  x = str_replace(x, 'beta', 'β')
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
    reshape2::melt(id.vars = 1:2) %>% 
    mutate(variable = as.character(variable)) %>% 
    mutate(variable = case_match(variable, "roc_auc"~"AUC", "pr_auc"~"PRAUC", "f1_score"~"F1 score",
                                 "sensitivity"~"Sensitivity", "specificity"~"Specificity", "precision"~"Precision",
                                 "RMSE"~"RMSE", "MAE"~"MAE", "Rsquared"~"R-squared"))
  rlt_tab$ft_type = factor(rlt_tab$ft_type, levels = c('Virome', 'Bacteriome', 'Metabolome',
                                                       'Virome+Bacteriome', 'Virome+Metabolome', 'Bacteriome+Metabolome',
                                                       'Virome+Bacteriome+Metabolome'))
  type_col = c("#FF8882", "#839B97", "#4A7B9D","#9B6B6C","#6E7582","#B6A39E",'black')
  ggplot(rlt_tab, aes(x=feature_count, y=value, group=ft_type, color = ft_type))+
    facet_wrap(~variable, scales = ifelse(free_y, 'free_y', 'fixed'))+
    geom_line(linewidth = 0.3)+
    geom_point(size = 0.1)+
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
    reshape2::melt(id.vars = 1:3) %>% 
    mutate(variable = as.character(variable)) %>% 
    mutate(variable = case_match(variable, "roc_auc"~"AUC", "pr_auc"~"PRAUC", "f1_score"~"F1 score",
                                 "sensitivity"~"Sensitivity", "specificity"~"Specificity", "precision"~"Precision",
                                 "RMSE"~"RMSE", "MAE"~"MAE", "Rsquared"~"R-squared"))
  rlt_tab$ft_type = factor(rlt_tab$ft_type, levels = c('Virome', 'Bacteriome', 'Metabolome',
                                                       'Virome+Bacteriome', 'Virome+Metabolome', 'Bacteriome+Metabolome',
                                                       'Virome+Bacteriome+Metabolome'))
  type_col = c("#FF8882", "#839B97", "#4A7B9D","#9B6B6C","#6E7582","#B6A39E",'black')
  ggplot(rlt_tab, aes(x=feature_count, y=value, group=ft_type, color = ft_type))+
    facet_grid(period~variable, scales = ifelse(free_y, 'free_y', 'fixed'))+
    geom_line(linewidth = 0.3)+
    geom_point(size = 0.1)+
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
