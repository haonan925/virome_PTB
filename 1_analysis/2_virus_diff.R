###################################################################################
# Analyses in Fig 2 and S3
# Viral contig diversity, temporal dynamics, and PTB associations
###################################################################################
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
library(doParallel)
library(patchwork)
source('help_func.R')
select = dplyr::select

# Differential viral contigs analyses ---------------------------------------------
vdata = readRDS('data/virome_mixed_relab.rds')
id_info = readRDS('data/id_cov_long.rds')
datac = id_info %>% left_join(vdata %>% select(-group))
datac$group = factor(datac$group, levels = c('Term','Preterm'))
vlist = names(vdata %>% select(contains('contig')))
datac = datac %>% mutate_at(vlist, z_trans)

# single period
rlt = c()
cov_name = c('wk','age','BMI_prep','parity','smk','drk','no_inflam_prep',"transit_grp2",
             "cat_carbo","cat_meat","cat_egg","cat_dairy","cat_vege","cat_fruit")
for (t in c('T1','T2','T3')){
  cat(t, '\n')
  cl <- makeCluster(getOption("cl.cores", 8))
  registerDoParallel(cl)
  ntab = foreach(microi=vlist, .packages = c('dplyr','stringr'), .combine = rbind) %dopar% {
    datac_new = datac %>% filter(period == t) %>% data.frame()
    rule = as.formula(paste0('group~',microi,'+',str_flatten(cov_name,'+')))
    fit = glm(rule, data = datac_new, family = binomial)
    beta = summary(fit)$coefficients[microi, 'Estimate']
    pv = summary(fit)$coefficients[microi, 'Pr(>|z|)']
    data.frame(exposure = microi, outcome = 'Preterm', 
               period = t, beta = beta, pv = pv)
  }
  stopCluster(cl)
  rlt = rbind(rlt, ntab)
}
rlt = rlt %>% group_by(period) %>% 
  mutate(pv_FWER = p.adjust(pv, 'bonferroni'),
         pv_FDR = p.adjust(pv, 'BH')) %>% 
  ungroup()
write.xlsx(rlt, 'results/diff_contigs_preterm_mixed.xlsx')

# Correlations among differential viruses -------------------------------------------------------------
rlt_pool = read.xlsx('results/diff_contigs_preterm_mixed.xlsx')
vlist = rlt_pool %>% filter(pv_FDR<0.05) %>% pull(exposure) %>% unique()
vdata = readRDS('data/virome_mixed_relab.rds')
id_info = readRDS('data/id_cov_long.rds')
datac = id_info %>% left_join(vdata %>% select(-group))
datac = datac %>% data.frame() %>% 
  mutate(wt = ifelse(group=='Preterm', 314/6983/0.5, (1 - 314/6983)/0.5))
cov_name = c('wk','age','BMI_prep','parity','smk','drk','no_inflam_prep',"transit_grp2",
             "cat_carbo","cat_meat","cat_egg","cat_dairy","cat_vege","cat_fruit")
cor_grid = expand.grid(vlist, vlist, stringsAsFactors = F) %>% filter(Var1<Var2)

# repeated measured
cl <- makeCluster(getOption("cl.cores", 8))
registerDoParallel(cl)
rm_cor = foreach(i=1:nrow(cor_grid), .packages = c('lme4','dplyr','stringr','weights'), .combine = rbind) %dopar%
  weight_rmcorr(cor_grid[i,1], cor_grid[i,2], 'wt', cov_name, datac)
stopCluster(cl)
rownames(rm_cor) = NULL

rm_cor$pv_FWER = p.adjust(rm_cor$pv, 'bonferroni')
rm_cor$pv_FDR = p.adjust(rm_cor$pv, 'fdr')
write.xlsx(rm_cor, 'results/diff_contigs_correlation.xlsx')

# Temporal variance explained by differential viruses ---------------------------------------------------------
rlt_pool = read.xlsx('results/diff_contigs_preterm_mixed.xlsx')
vlist = rlt_pool %>% filter(pv_FDR<0.05) %>% pull(exposure) %>% unique()

vdata = readRDS('data/virome_relab.rds')
id_info = readRDS('data/id_cov_long.rds')
datac = id_info %>% left_join(vdata %>% select(-group))
datac$group = factor(datac$group, levels = c('Term','Preterm'))
# original
vdist = vegdist(datac %>% select(all_of(vlist)), 'bray')
data_tmp = datac %>% select(group, wk, period)
fit = adonis2(vdist~wk+period, data = data_tmp, strata = data_tmp$group, permutations = 0)
R2_original=sum(fit$R2[1:2])
# random set
set.seed(1111)
seed_random = sample(1:1e+9, 1e+4)
cl <- makeCluster(8)
registerDoSNOW(cl)
R2_random = foreach(seed=seed_random, .packages = c('dplyr','vegan'), .combine = 'c') %dopar% {
  set.seed(seed)
  vlist_random = sample(names(vdata %>% select(contains('contig'))), length(vlist))
  vdist = vegdist(datac %>% select(all_of(vlist_random)), 'bray')
  data_tmp = datac %>% select(group, wk, period)
  fit = adonis2(vdist~wk+period, data = data_tmp, strata = data_tmp$group, permutations = 0)
  sum(fit$R2[1:2])
}
stopCluster(cl)
save(R2_original, R2_random, file='results/random_virus_explained_R2.rdata')

# Differential viral family analyses ------------------------------------------
vdata = readRDS('data/virome_family_asinsqrtz_relab.rds')
vinfo = read.xlsx('data/virome_family_info.xlsx')
id_info = readRDS('data/id_cov_long.rds')
datac = id_info %>% left_join(vdata %>% select(-group))
datac$group = factor(datac$group, levels = c('Term','Preterm'))
vlist = vinfo %>% filter(prevalence > 0.2 & mean_abund > 1e-5) %>% 
  filter(Family != 'Unassigned') %>% pull(Family)
datac = datac %>% mutate_at(vlist, z_trans)

# single period
rlt = c()
cov_name = c('wk','age','BMI_prep','parity','smk','drk','no_inflam_prep',"transit_grp2",
             "cat_carbo","cat_meat","cat_egg","cat_dairy","cat_vege","cat_fruit")
for (t in c('T1','T2','T3')){
  cat(t, '\n')
  ntab = foreach(microi=vlist, .packages = c('dplyr','stringr'), .combine = rbind) %do% {
    datac_new = datac %>% filter(period == t) %>% data.frame()
    names(datac_new) = make.names(names(datac_new))
    if (all(datac_new[,make.names(microi)]==datac_new[1,make.names(microi)])){
      data.frame(exposure = microi, outcome = 'Preterm',
                 period = t, beta = NA, pv = NA, lci=NA, uci=NA)
    } else{
      rule = as.formula(paste0('group~',make.names(microi),'+',str_flatten(cov_name,'+')))
      fit = glm(rule, data = datac_new, family = binomial)
      beta = summary(fit)$coefficients[make.names(microi), 'Estimate']
      pv = summary(fit)$coefficients[make.names(microi), 'Pr(>|z|)']
      ci = confint(fit, make.names(microi), 0.95)
      data.frame(exposure = microi, outcome = 'Preterm', 
                 period = t, beta = beta, pv = pv, lci=ci[1], uci=ci[2])
    }
  }
  rlt = rbind(rlt, ntab)
}
rlt = rlt %>% group_by(period) %>% 
  mutate(pv_FWER = p.adjust(pv, 'bonferroni'),
         pv_FDR = p.adjust(pv, 'BH')) %>% 
  ungroup()
rlt = rlt %>% left_join(vinfo, by=c('exposure'='Family'))
write.xlsx(rlt, 'results/diff_virus_family_preterm_arcsinz_01.xlsx')

# Differential viral contigs analyses (PTB subtype) ---------------------------------------------
id_info = readRDS('data/id_cov_long.rds')
add_info = read.xlsx('data/病毒组50对-协变量.xlsx', startRow = 2) %>% 
  mutate(id= as.character(id), reason_preterm = str_remove(reason_preterm, ' preterm ?'))
id_info = id_info %>% left_join(add_info %>% select(id, reason_preterm))
vdata = readRDS('data/virome_mixed_relab.rds')
datac = id_info %>% left_join(vdata %>% select(-group)) %>% relocate(reason_preterm, .after = group)
# within PTB cases
datac = datac %>% filter(group=='Preterm' & !is.na(reason_preterm))
datac$reason_preterm = factor(datac$reason_preterm, levels = c('Latrogenic','Spontaneous'))
table(datac %>% select(period, reason_preterm))
vlist = names(vdata %>% select(contains('contig')))
datac = datac %>% mutate_at(vlist, z_trans)

# single period
rlt = c()
cov_name = c('wk','age','BMI_prep','parity','smk','drk','no_inflam_prep',"transit_grp2",
             "cat_carbo","cat_meat","cat_egg","cat_dairy","cat_vege","cat_fruit")
for (t in c('T1','T2','T3')){
  cat(t, '\n')
  cl <- makeCluster(getOption("cl.cores", 8))
  registerDoParallel(cl)
  ntab = foreach(microi=vlist, .packages = c('dplyr','stringr'), .combine = rbind) %dopar% {
    datac_new = datac %>% filter(period == t) %>% data.frame()
    if (all(datac_new[,microi]==datac_new[1,microi])){
      data.frame(exposure = microi, outcome = 'Preterm',
                 period = t, beta = NA, pv = NA)
    } else{
      rule = as.formula(paste0('reason_preterm~',microi,'+',str_flatten(cov_name,'+')))
      fit = glm(rule, data = datac_new, family = binomial)
      beta = summary(fit)$coefficients[microi, 'Estimate']
      pv = summary(fit)$coefficients[microi, 'Pr(>|z|)']
      data.frame(exposure = microi, outcome = 'Preterm', 
                 period = t, beta = beta, pv = pv)
    }
    
  }
  stopCluster(cl)
  rlt = rbind(rlt, ntab)
}
rlt = rlt %>% group_by(period) %>% 
  mutate(pv_FWER = p.adjust(pv, 'bonferroni'),
         pv_FDR = p.adjust(pv, 'BH')) %>% 
  ungroup() # no sigificant
write.xlsx(rlt, 'results/diff_contigs_Latrogenic_vs_Spontaneous_mixed.xlsx')
