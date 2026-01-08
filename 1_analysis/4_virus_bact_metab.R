##############################################################################
# Analyses in Fig 4
# Virome-bacteriome-metabolome integration.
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
library(aplot)
source('help_func.R')
select = dplyr::select

# Associations between metabolites and PTB -------------------------------------------------------------
mdata = readRDS('data/metabolite_merge_logz.rds')
minfo = read.xlsx('data/metabolites_info_623_THSBC_merge_corrected.xlsx')
mlist = minfo %>% filter(sugg_analysis==1 & Level < 2) %>% pull(Index)
id_info = readRDS('data/id_cov_long.rds')
datac = id_info %>% left_join(mdata)
datac$group = factor(datac$group, levels = c('Term','Preterm'))

# single period
rlt = c()
cov_name = c('age','BMI_prep','wk','smk','drk','no_inflam_prep')
for (t in c('T1','T2','T3')){
  cat(t, '\n')
  cl <- makeCluster(getOption("cl.cores", 8))
  registerDoSNOW(cl)
  ntab = foreach(metai=mlist, .packages = c('dplyr','stringr'), .combine = rbind) %dopar% {
    datac_new = datac %>% filter(period == t) %>% data.frame()
    rule = as.formula(paste0('group~',metai,'+',str_flatten(cov_name,'+')))
    fit = glm(rule, data = datac_new, family = binomial)
    beta = summary(fit)$coefficients[metai, 'Estimate']
    pv = summary(fit)$coefficients[metai, 'Pr(>|z|)']
    data.frame(exposure = metai, outcome = 'Preterm', 
               period = t, beta = beta, pv = pv)
  }
  stopCluster(cl)
  rlt = rbind(rlt, ntab)
}
# pooled LMM
library(lme4)
library(lmerTest)
cov_name = c('age','BMI_prep','wk','smk','drk','no_inflam_prep','period')
for (metai in mlist) {
  if (match(metai, mlist) %% 50 == 0){
    cat('Pooled: ', match(metai, mlist), '/', length(mlist), '\n', sep = '')
  }
  rule = as.formula(paste0(metai,'~(1|id) + group +',str_flatten(cov_name,'+')))
  fit = lmer(rule, data = datac, REML = F)
  beta = summary(fit)$coefficients['groupPreterm', 'Estimate']
  pv = summary(fit)$coefficients['groupPreterm', 'Pr(>|t|)']
  ntab = data.frame(exposure = metai, outcome = 'Preterm', period = 'Pooled',
                    beta = beta, pv = pv)
  rlt = rbind(rlt, ntab)
}
rlt = rlt %>% group_by(period) %>% 
  mutate(pv_FWER = p.adjust(pv, 'bonferroni'),
         pv_FDR = p.adjust(pv, 'BH')) %>% 
  ungroup()
rlt = rlt %>% left_join(minfo, by=c('exposure'='Index'))
write.xlsx(rlt, 'results/diff_metabolite_preterm_logz.xlsx') 

# Pairwise associations between bacteria/viruses and metabolites ----------------------------------------------
id_info = readRDS('data/id_cov_long.rds')
mdata = readRDS('data/metabolite_merge_logz.rds')
vdata = readRDS('data/virome_mixed_relab.rds')
bdata = readRDS('data/16s_clr.rds')
minfo = read.xlsx('data/metabolites_info_623_THSBC_merge_corrected.xlsx')
hostinfo = fread('data/hostinfo_iphop.txt')
binfo = fread('data/g_genus_new.txt')
datac = id_info %>% left_join(vdata %>% select(-group)) %>% 
  left_join(bdata) %>% left_join(mdata)
# differential biomarker
mdiff = read.xlsx('results/diff_metabolite_preterm_logz.xlsx')
mlist = mdiff %>% filter(pv_FDR<0.05) %>% pull(exposure) %>% unique()
vdiff = read.xlsx('results/diff_contigs_preterm_mixed.xlsx')
vlist = vdiff %>% filter(pv_FDR<0.2) %>% pull(exposure) %>% unique()
bdiff = read.xlsx('results/diff_16s_preterm_clr_iphop_all.xlsx')
glist = bdiff %>% filter(pv_FDR<0.2) %>% pull(exposure) %>% unique()
# IPW for selection bias
data_merge = datac %>% data.frame() %>% 
  mutate(wt = ifelse(group=='Preterm', 314/6983/0.5, (1 - 314/6983)/0.5)) %>% 
  group_by(period) %>% 
  mutate(wt_A = wt * n()/sum(wt),
         wt_B = wt * sum(wt)/sum(wt^2)) %>% 
  ungroup()

# pairwise list
pair_list = expand.grid(meta_name = mlist, micro_name = c(glist, vlist), stringsAsFactors = F)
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
  meta_name = pair_list[ll, 1]
  micro_name = pair_list[ll, 2]
  rule = as.formula(paste(meta_name, '~(1|id)+', micro_name, '+', str_flatten(cov_name, '+')))
  fit = lmer(rule, data = data_merge, REML = F, weights = wt_A)
  beta = summary(fit)$coefficients[micro_name, 'Estimate']
  se = summary(fit)$coefficients[micro_name, 'Std. Error']
  pv = summary(fit)$coefficients[micro_name, 'Pr(>|t|)']
  data.frame(meta_name, micro_name, beta, se, pv)
}
stopCluster(cl)
close(pb)
rlt = rlt %>% mutate(source = case_when(str_detect(micro_name, 'contig')~'virus',
                                        str_detect(micro_name, 'newg')~'bact'))
rlt = rlt %>% left_join(binfo %>% select(micro_name = ID, genus = genus2) %>% unique()) %>% 
  left_join(hostinfo %>% select(micro_name=contig.id, host_name=genus2)) %>% 
  left_join(minfo, by=c('meta_name'='Index'))
# FDR correction
rlt = rlt %>% group_by(source) %>% 
  mutate(pv_FWER = p.adjust(pv, 'bonferroni'),
         pv_FDR = p.adjust(pv, 'fdr'), .after = pv) %>% 
  ungroup()
write.xlsx(rlt, 'results/metab_micro_lme_adjwt_new.xlsx')

# Pairwise associations in validation subcohort ----------------------------------------------
id_info = readRDS('data/validation_id_cov_long.rds')
mdata = readRDS('data/validation_metabolite_merge_logz.rds')
vdata = readRDS('data/validation_virome_mixed_relab.rds') # same transformation
bdata = readRDS('data/validation_16s_clr.rds')
minfo = read.xlsx('data/metabolites_info_623_THSBC_merge_corrected.xlsx')
hostinfo = fread('data/hostinfo_iphop.txt')
binfo = fread('data/validation_g_genus_new.txt')
datac = id_info %>% left_join(vdata) %>% 
  left_join(bdata %>% select(-batch, -sample_id)) %>% 
  left_join(mdata %>% select(-batch, -sample_id))
datac = datac %>% tidyr::drop_na() %>% 
  group_by(id) %>% filter(n()==3) %>% ungroup() # 108*3
# case id for IPW in validation subcohort
icp_list = read.xlsx('../ICP菌群/data/TSBC_omics_disease_info_7281.xlsx')
icp_list = icp_list %>% filter(ICP==1) %>% pull(id)

# differential metabolites # 34
df = read.xlsx('results/diff_metabolite_preterm_logz.xlsx')
mlist = df %>% filter(pv_FDR<0.05) %>% pull(exposure) %>% unique()
# differential viral contigs # 170
rlt_pool = read.xlsx('results/diff_contigs_preterm_mixed.xlsx')
rlt_pool = rlt_pool %>% filter(pv_FDR < 0.2) %>% rename(contig.id=exposure)
vlist = unique(rlt_pool %>% pull(contig.id))
# Evaluating validation data distribution
# Removing features with SD < 0.5*SD in the discovery subcohort
contig_type = read.xlsx('results/virome_abundance_table.xlsx')
val_summary = data.frame(contig.id = vlist,
                         mean = vdata %>% select(all_of(vlist)) %>% colMeans(),
                         sd = apply(vdata %>% select(all_of(vlist)), 2, sd)) %>% 
  left_join(contig_type %>% select(contig.id, type))
vlist = val_summary %>% filter(sd > 0.5) %>% pull(contig.id) # 97
bdiff = read.xlsx('results/diff_16s_preterm_clr_iphop_all.xlsx')
glist = bdiff %>% filter(pv_FDR<0.2) %>% pull(exposure) %>% unique()

# IPW in validation subcohort
case_prevalence = 458/7281
case_prop = mean(datac$id %in% icp_list)
data_merge = datac %>% data.frame() %>% 
  mutate(wt = ifelse(id %in% icp_list, case_prevalence/case_prop, (1 - case_prevalence)/(1- case_prop))) %>% 
  group_by(period) %>% 
  mutate(wt_A = wt * n()/sum(wt),
         wt_B = wt * sum(wt)/sum(wt^2)) %>% 
  ungroup()

pair_list = expand.grid(meta_name = mlist, micro_name = c(glist, vlist), stringsAsFactors = F)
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
    meta_name = pair_list[ll, 1]
    micro_name = pair_list[ll, 2]
    rule = as.formula(paste(meta_name, '~(1|id)+', micro_name, '+', str_flatten(cov_name, '+')))
    fit = lmer(rule, data = data_merge, REML = F, weights = wt_A)
    beta = summary(fit)$coefficients[micro_name, 'Estimate']
    se = summary(fit)$coefficients[micro_name, 'Std. Error']
    pv = summary(fit)$coefficients[micro_name, 'Pr(>|t|)']
    data.frame(meta_name, micro_name, beta, se, pv)
}
stopCluster(cl)
close(pb)
rlt = rlt %>% mutate(source = case_when(str_detect(micro_name, 'contig')~'virus',
                                        str_detect(micro_name, 'newg')~'bact'))
rlt = rlt %>% left_join(binfo %>% select(micro_name = ID, genus = genus2) %>% unique()) %>% 
  left_join(hostinfo %>% select(micro_name=contig.id, host_name=genus2)) %>% 
  left_join(minfo, by=c('meta_name'='Index'))
# FDR correction
rlt = rlt %>% group_by(source) %>% 
  mutate(pv_FWER = p.adjust(pv, 'bonferroni'),
         pv_FDR = p.adjust(pv, 'fdr'), .after = pv) %>% 
  ungroup()
write.xlsx(rlt, 'results/metab_micro_lme_adjwt_validation_new.xlsx')

# Pairwise associations meta-analysis ------------------------------------
# Pairwise associations in discovery subcohort
rlt_lme = read.xlsx('results/metab_micro_lme_adjwt_new.xlsx')
vm_cor = rlt_lme %>% filter(source == 'virus')
bm_cor = rlt_lme %>% filter(source == 'bact')
vm_cor = vm_cor %>% filter(pv_FDR < 0.05) # 720
# write.xlsx(vm_cor, 'results/corr_virus_metab_lme_adjwt.xlsx')
bm_cor = bm_cor %>% filter(pv_FDR < 0.05) # 42
# write.xlsx(bm_cor, 'results/corr_bact_metab_lme_adjwt.xlsx')

# Pairwise associations in validation subcohort
val_lme = read.xlsx('results/metab_micro_lme_adjwt_validation_new.xlsx')
vm_cor = val_lme %>% filter(source == 'virus')
bm_cor = val_lme %>% filter(source == 'bact')
vm_cor_discovery = rlt_lme %>% filter(source == 'virus') %>% filter(pv_FDR < 0.05)
bm_cor_discovery = rlt_lme %>% filter(source == 'bact') %>% filter(pv_FDR < 0.05)

# meta-analysis for virus-metabolite associations
library(metafor)
rlt_2c = vm_cor_discovery %>% mutate(source='Discovery') %>% 
  bind_rows(vm_cor %>% mutate(source = 'Validation')) %>% 
  group_by(micro_name, meta_name) %>% 
  filter(n()==2) %>% ungroup()
meta_2c = rlt_2c %>% group_by(micro_name, meta_name, sugg_cmpd_name) %>% 
  do(metafor = rma(yi = beta, sei = se, data = ., method = "FE")) %>% 
  mutate(beta = metafor$beta[1,1], pv = metafor$pv,
         Q_stat = metafor$QE, Q_pv = metafor$QEp, Q_df = metafor$k - 1) %>% 
  ungroup() %>% select(-metafor) %>% 
  mutate(pv_FDR = p.adjust(pv, 'fdr'))
write.xlsx(meta_2c, 'results/corr_virus_metab_lme_metafor_validated.xlsx')

# meta-analysis for bacteria-metabolite associations
rlt_2c = bm_cor_discovery %>% mutate(source='Discovery') %>% 
  bind_rows(bm_cor %>% mutate(source = 'Validation')) %>% 
  group_by(micro_name, meta_name) %>% 
  filter(n()==2) %>% ungroup()
meta_2c = rlt_2c %>% group_by(micro_name, meta_name, sugg_cmpd_name) %>% 
  do(metafor = rma(yi = beta, sei = se, data = ., method = "FE")) %>% 
  mutate(beta = metafor$beta[1,1], pv = metafor$pv,
         Q_stat = metafor$QE, Q_pv = metafor$QEp, Q_df = metafor$k - 1) %>% 
  ungroup() %>% select(-metafor) %>% 
  mutate(pv_FDR = p.adjust(pv, 'fdr'))
write.xlsx(meta_2c, 'results/corr_bact_metab_lme_metafor_validated.xlsx')

# virus-metabolite biological link ------------------------------
# 1. Filter by significant pairwise associations
vm_cor = read.xlsx('results/metab_micro_lme_adjwt_new.xlsx')
vm_cor = vm_cor %>% filter(source=='virus' & pv_FDR < 0.05)
vm_val = read.xlsx('results/corr_virus_metab_lme_metafor_validated.xlsx')
vm_val = vm_val %>% filter(pv_FDR < 0.05 & Q_pv > 0.05)
# 2. filter by cumulative probability > 0.9
virus_func = fread('data/enzyme_result_with_probability_merge.csv')
ec_info = fread('data/ec_info.csv')
ec_info = ec_info %>% select(ID, name, reaction:website)
virus_func = virus_func %>% 
  mutate(score = FirstProbability*SecondProbability*ThirdProbability) %>% 
  mutate(score = ifelse(ThirdProbability==1, score, score*FourthProbability)) %>% 
  select(Accession, contig.id, score, FinalResult:other_names) %>% 
  filter(score > 0.9)
virus_func = virus_func %>% left_join(ec_info, by = c('FinalResult'='ID'))

# Pathway-enriched metabolites + Virus-associated metabolites 
enrich_index = c('MEDN0009','MEDN0042','MEDN1306','MEDN0011','MEDN0074','MEDP0012')
cor_sel = vm_cor %>% filter(meta_name %in% enrich_index) %>%
  group_by(micro_name) %>%
  summarise(cmpd = str_flatten(metab_std_name(sugg_cmpd_name), ', '))
check_list = cor_sel %>% inner_join(virus_func, by=c('micro_name'='contig.id')) %>% 
  arrange(cmpd, micro_name, FinalResult)
# manual check: Enzyme-catalyzed reactions
check_list_short = unique(check_list %>% select(FinalResult:website))
mterm = c("aspa", "gluta", "orni")
pattern = str_flatten(mterm, "|")
check_cols = c("reaction", "comment", "accepted_name", "other_names")
without_terms <- check_list_short %>%
  filter(
    if_all(all_of(check_cols),
           ~ !str_detect(coalesce(.x, ""), regex(pattern, ignore_case = TRUE)))
  )
with_terms <- check_list_short %>%
  filter(
    if_any(all_of(check_cols),
           ~ str_detect(coalesce(.x, ""), regex(pattern, ignore_case = TRUE)))
  )
check_list = check_list %>% filter(FinalResult %in% with_terms$FinalResult)
write.xlsx(check_list, 'structure_docking/biological_link_check_list.xlsx')
