##############################################################################
# Analyses in Fig 5
# Integrated analysis of omic features and blood cell profiles.
##############################################################################
library(dplyr)
library(data.table)
library(stringr)
library(reshape2)
library(openxlsx)
library(ggplot2)
library(patchwork)
library(vegan)
library(lme4)
library(lmerTest)
library(doSNOW)
library(patchwork)
source('help_func.R')
select = dplyr::select

# loading data ---------------------------------------
# blood cells (92/90/94)
blood_data = readRDS('data/lib_data/血常规data_三期_单次检测.rds')
mdata = readRDS('data/metabolite_merge_logz.rds')
id_info = readRDS('data/id_cov_long.rds')
vdata = readRDS('data/virome_mixed_relab.rds')
bdata = readRDS('data/16s_clr.rds')

blood_info = read.xlsx('data/lib_data/血常规_code.xlsx')
minfo = read.xlsx('data/metabolites_info_623_THSBC_merge_corrected.xlsx')
topclass = c('Amino acid and its metabolites')
minfo = minfo %>% mutate(Class.I = str_to_sentence(Class.I)) %>% 
  mutate(type = ifelse(Class.I %in% topclass, Class.I, 'Others'))
hostinfo = fread('data/hostinfo_iphop.txt')
binfo = fread('data/g_genus_new.txt')

# omic features list
df = read.xlsx('results/diff_metabolite_preterm_logz.xlsx')
mlist = df %>% filter(pv_FDR<0.05) %>% pull(exposure) %>% unique()
rlt_pool = read.xlsx('results/diff_contigs_preterm_mixed.xlsx')
rlt_pool = rlt_pool %>% filter(pv_FDR < 0.2) %>% rename(contig.id=exposure)
vlist = unique(rlt_pool %>% pull(contig.id))
bdiff = read.xlsx('results/diff_16s_preterm_clr_iphop_all.xlsx')
glist = bdiff %>% filter(pv_FDR<0.2) %>% pull(exposure) %>% unique()
blood_list = c("WBC","MONO","MONO_pct","LYM","LYM_pct",
               "NEU","NEU_pct","ALY","ALY_pct",
               "PLT", "NLR","PLR","MLR","LLR","SII","SIRI")

datac = id_info %>% 
  left_join(blood_data %>% select(id,period, all_of(blood_list))) %>% 
  left_join(vdata %>% select(-group)) %>% 
  left_join(bdata %>% select(-group)) %>% 
  left_join(mdata)
datac = datac %>% mutate_at(blood_list, log) %>% 
  mutate_at(blood_list, z_trans)
# IPW for selection bias
data_merge = datac %>% data.frame() %>% 
  mutate(wt = ifelse(group=='Preterm', 314/6983/0.5, (1 - 314/6983)/0.5)) %>% 
  group_by(period) %>% 
  mutate(wt_A = wt * n()/sum(wt),
         wt_B = wt * sum(wt)/sum(wt^2)) %>% 
  ungroup()

# Associations between blood cells and PTB --------------------------------------------
data_merge$group = as.numeric(data_merge$group == 'Preterm')
# single period
rlt = c()
cov_name = c('age','BMI_prep', 'wk','smk','drk','no_inflam_prep')
for (t in c('T1','T2','T3')){
  for (microi in blood_list) {
    datac_new = data_merge %>% filter(period == t) %>% data.frame()
    rule = as.formula(paste0('group~',microi,'+',str_flatten(cov_name,'+')))
    fit = glm(rule, data = datac_new, family = binomial)
    beta = summary(fit)$coefficients[microi, 'Estimate']
    pv = summary(fit)$coefficients[microi, 'Pr(>|z|)']
    ntab = data.frame(exposure = microi, outcome = 'Preterm', period = t,
                      beta = beta, pv = pv)
    rlt = rbind(rlt, ntab)
  }
}
# pooled LMM
cov_name = c('age','BMI_prep','wk','smk','drk','no_inflam_prep','period')
for (microi in blood_list) {
  rule = as.formula(paste0(microi,'~(1|id) + group +',str_flatten(cov_name,'+')))
  fit = lmer(rule, data = data_merge, REML = F)
  beta = summary(fit)$coefficients['group', 'Estimate']
  pv = summary(fit)$coefficients['group', 'Pr(>|t|)']
  ntab = data.frame(exposure = microi, outcome = 'Preterm', period = 'Pooled',
                    beta = beta, pv = pv)
  rlt = rbind(rlt, ntab)
}
rlt = rlt %>% group_by(period) %>% 
  mutate(pv_FWER = p.adjust(pv, 'bonferroni'),
         pv_FDR = p.adjust(pv, 'BH')) %>% 
  ungroup() %>% 
  left_join(blood_info, by=c('exposure'='varname'))
write.xlsx(rlt, 'results/diff_blood_count_preterm_logz.xlsx')

# Pairwise associations between omic features and blood cells --------------------------------------------------------
pair_list = expand.grid(blood_name = blood_list, 
                        omics_name = c(mlist, glist, vlist), 
                        stringsAsFactors = F)
cov_name = c('age','BMI_prep','smk','drk','no_inflam_prep','wk')

cl <- makeCluster(getOption("cl.cores", 10))
registerDoSNOW(cl)
pb <- txtProgressBar(max = nrow(pair_list), style = 3)
progress <- function(n) setTxtProgressBar(pb, n)
opts <- list(progress = progress)
rlt = foreach(ll = 1:nrow(pair_list), 
              .combine = rbind, 
              .packages = c('lme4','lmerTest','stringr'),
              .options.snow = opts) %dopar% {
    blood_name = pair_list[ll, 1]
    omics_name = pair_list[ll, 2]
    rule = as.formula(paste(blood_name, '~(1|id)+', omics_name, '+', str_flatten(cov_name, '+')))
    fit = lmer(rule, data = data_merge, REML = F, weights = wt_A)
    beta = summary(fit)$coefficients[omics_name, 'Estimate']
    pv = summary(fit)$coefficients[omics_name, 'Pr(>|t|)']
    data.frame(blood_name, omics_name, beta, pv)
}
stopCluster(cl)
close(pb)
rlt = rlt %>% mutate(source = case_when(str_detect(omics_name, 'contig')~'virus',
                                        str_detect(omics_name, 'newg')~'bact',
                                        .default = 'metab'))
rlt = rlt %>% left_join(blood_info, by = c('blood_name'='varname')) %>% 
  left_join(binfo %>% select(omics_name = ID, genus = genus2) %>% unique()) %>% 
  left_join(hostinfo %>% select(omics_name=contig.id, host_name=genus2)) %>% 
  left_join(minfo, by=c('omics_name'='Index'))
rlt = rlt %>% mutate(std_name = case_when(!is.na(sugg_cmpd_name) ~ sugg_cmpd_name,
                                          !is.na(genus) ~ genus, .default = omics_name),
                     .after = abbreviation)
# FDR correction
rlt = rlt %>% group_by(source) %>% 
  mutate(pv_FWER = p.adjust(pv, 'bonferroni'),
         pv_FDR = p.adjust(pv, 'fdr'), .after = pv) %>% 
  ungroup()
write.xlsx(rlt, 'results/bloodcount_omics_lme_adjwt.xlsx')

# bi-directional mediation analysis MONO-Asp-PTB ----------------------------------------------
library(mediation)
# Focus on MONO-realted parameters
blood_list = c('MONO','MONO_pct','MLR','SIRI')
# L-Aspartate, L-Asparagine, N-Carbamoyl-L-Aspartate, L-Glutamate
mlist = c('MEDN0009','MEDN0042','MEDN1306','MEDN0011')
data_merge$group = as.numeric(data_merge$group == 'Preterm')

# Asp - MONO - preterm
cov_name = c('age','BMI_prep','wk','smk','drk','no_inflam_prep') # 使用代谢物wk
pair_list = expand.grid(X = mlist, M = blood_list, stringsAsFactors = F)
rlt = c()
for (i in 2:3){
  for (j in i:3){
    period_metab = paste0('T', i)
    period_blood = paste0('T', j)
    data_med = data_merge %>% filter(period==period_metab) %>% 
      select(id, group, all_of(c(cov_name, mlist))) %>% 
      left_join(data_merge %>% filter(period==period_blood) %>% 
                  select(id, all_of(blood_list)), by = 'id') %>% 
      data.frame()
    
    cl <- makeCluster(getOption("cl.cores", 8)) # 自行调整核数
    registerDoSNOW(cl)
    pb <- txtProgressBar(max = nrow(pair_list), style = 3)
    progress <- function(n) setTxtProgressBar(pb, n)
    opts <- list(progress = progress)
    rlt_tmp = foreach(ll=1:nrow(pair_list), .combine = rbind, .options.snow = opts,
                  .packages = c('dplyr','stringr','mediation')) %dopar% {
                    cbind(period_metab, period_blood, 
                    tryCatch(
                      wt.mediation.binary(pair_list$X[ll], pair_list$M[ll], 'group', data_med, cov_name),
                      error = function(e) {
                        data.frame(X=pair_list$X[ll], M=pair_list$M[ll], 
                                   TE=NA, TE.pv=NA, prop=NA, prop.pv=NA, 
                                   ADE=NA, ADE.pv=NA, ACME=NA, ACME.pv=NA)
                      }) )
                  }
    stopCluster(cl)
    close(pb)
    rlt = rbind(rlt, rlt_tmp)
  }
}
rlt = rlt %>% left_join(minfo, by=c('X'='Index')) %>% 
  left_join(blood_info, by = c('M'='varname'))
write.xlsx(rlt, 'results/mediation_pairwise_metab_to_bloodcount.xlsx')


# MONO - Asp - preterm
pair_list = expand.grid(X = blood_list, M = mlist, stringsAsFactors = F)
rlt = c()
for (i in 2:3){
  for (j in i:3){
    period_blood = paste0('T', i)
    period_metab = paste0('T', j)
    data_med = data_merge %>% filter(period==period_blood) %>% 
      select(id, group, all_of(c(cov_name, blood_list))) %>% 
      left_join(data_merge %>% filter(period==period_metab) %>% 
                  select(id, all_of(mlist)), by = 'id') %>% 
      data.frame()
    
    cl <- makeCluster(getOption("cl.cores", 8))
    registerDoSNOW(cl)
    pb <- txtProgressBar(max = nrow(pair_list), style = 3)
    progress <- function(n) setTxtProgressBar(pb, n)
    opts <- list(progress = progress)
    rlt_tmp = foreach(ll=1:nrow(pair_list), .combine = rbind, .options.snow = opts,
                      .packages = c('dplyr','stringr','mediation')) %dopar% {
      cbind(period_blood, period_metab, 
            tryCatch(
              wt.mediation.binary(pair_list$X[ll], pair_list$M[ll], 'group', data_med, cov_name),
              error = function(e) {
                data.frame(X=pair_list$X[ll], M=pair_list$M[ll], 
                           TE=NA, TE.pv=NA, prop=NA, prop.pv=NA, 
                           ADE=NA, ADE.pv=NA, ACME=NA, ACME.pv=NA)
              }) )
    }
    stopCluster(cl)
    close(pb)
    rlt = rbind(rlt, rlt_tmp)
  }
}
rlt = rlt %>% left_join(minfo, by=c('M'='Index')) %>% 
  left_join(blood_info, by = c('X'='varname'))
write.xlsx(rlt, 'results/mediation_pairwise_bloodcount_to_metab.xlsx')
