##############################################################################
# Analyses in Fig 4 and S6-S8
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
cov_name = c('wk','age','BMI_prep','parity','smk','drk','no_inflam_prep',"cat_carbo",
             "cat_meat","cat_egg","cat_dairy","cat_vege","cat_fruit", "transit_grp2")

# single period
rlt = c()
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
## discovery -------------------------------------------------------
id_info = readRDS('data/id_cov_long.rds')
mdata = readRDS('data/metabolite_merge_logz.rds')
vdata = readRDS('data/virome_mixed_relab.rds')
bdata = readRDS('data/16s_clr.rds')
minfo = read.xlsx('data/metabolites_info_623_THSBC_merge_corrected.xlsx')
hostinfo = fread('data/hostinfo_iphop.txt')
binfo = fread('data/g_genus.txt')
datac = id_info %>% left_join(vdata %>% select(-group)) %>% 
  left_join(bdata) %>% left_join(mdata)

# PTB-associated multi-omics biomarker
mdiff = read.xlsx('results/diff_metabolite_preterm_logz.xlsx')
mlist = mdiff %>% filter(pv_FDR<0.05) %>% pull(exposure) %>% unique()
# HSEA/FDR virus
gsea_rlt = readRDS('results/gsea_nosign_contig_host.rds')
gsea_rlt = gsea_rlt %>% filter(padj < 0.1) %>% 
  filter(pathway %in% c('Klebsiella','Prevotella','Actinomyces','Colidextribacter','Subdoligranulum'))
vdiff = read.xlsx('results/diff_contigs_preterm_mixed.xlsx')
vlist = union(unlist(gsea_rlt$leadingEdge), vdiff %>% filter(pv_FDR<0.05) %>% pull(exposure))
# HSEA/FDR bact
bdiff = read.xlsx('results/diff_16s_preterm_clr_iphop_all.xlsx')
glist = union(c('g10', 'g94', 'g70', 'g129','g9'), bdiff %>% filter(pv_FDR<0.05) %>% pull(exposure))

# IPW for selection bias
data_merge = datac %>% data.frame() %>% 
  mutate(wt = ifelse(group=='Preterm', 314/6983/0.5, (1 - 314/6983)/0.5)) %>% 
  group_by(period) %>% 
  mutate(wt_A = wt * n()/sum(wt),
         wt_B = wt * sum(wt)/sum(wt^2)) %>% 
  ungroup()

# pairwise list
pair_list = expand.grid(meta_name = mlist, micro_name = c(glist, vlist), stringsAsFactors = F)
cov_name = c('wk','age','BMI_prep','parity','smk','drk','no_inflam_prep',"cat_carbo",
             "cat_meat","cat_egg","cat_dairy","cat_vege","cat_fruit", "transit_grp2")

cl <- makeCluster(getOption("cl.cores", 10))
registerDoSNOW(cl)
pb <- txtProgressBar(max = nrow(pair_list), style = 3)
progress <- function(n) setTxtProgressBar(pb, n)
opts <- list(progress = progress)
rlt = foreach(ll = 1:nrow(pair_list), .combine = rbind, .options.snow = opts, 
              .packages = c('lme4','lmerTest','stringr')) %dopar% {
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
                                        str_detect(micro_name, '^g\\d+')~'bact'))
rlt = rlt %>% left_join(binfo, by = c('micro_name'='ID')) %>% 
  left_join(hostinfo %>% select(micro_name=contig.id, host_name = genus, SILVA_genus:SILVA_lineage)) %>% 
  left_join(minfo, by=c('meta_name'='Index'))
rlt = rlt %>% group_by(source) %>% 
  mutate(pv_FWER = p.adjust(pv, 'bonferroni'),
         pv_FDR = p.adjust(pv, 'fdr'), .after = pv) %>% 
  ungroup()
write.xlsx(rlt, 'results/metab_micro_lme_adjwt_core_micro.xlsx')

## validation ----------------------------------------------
id_info = readRDS('data/validation_id_cov_long.rds')
mdata = readRDS('data/validation_metabolite_merge_logz.rds')
vdata = readRDS('data/validation_virome_mixed_relab.rds') # same transformation
bdata = readRDS('data/validation_16s_clr.rds')
minfo = read.xlsx('data/metabolites_info_623_THSBC_merge_corrected.xlsx')
hostinfo = fread('data/hostinfo_iphop.txt')
binfo = fread('data/g_genus.txt')
datac = id_info %>% left_join(vdata) %>% 
  left_join(bdata %>% select(-batch, -sample_id)) %>% 
  left_join(mdata %>% select(-batch, -sample_id))
datac = datac %>% tidyr::drop_na() %>% 
  group_by(id) %>% filter(n()==3) %>% ungroup() # 108*3
icp_list = read.xlsx('../ICP菌群/data/TSBC_omics_disease_info_7281.xlsx')
icp_list = icp_list %>% filter(ICP==1) %>% pull(id)

# PTB-associated multi-omics biomarker
mdiff = read.xlsx('results/diff_metabolite_preterm_logz.xlsx')
mlist = mdiff %>% filter(pv_FDR<0.05) %>% pull(exposure) %>% unique()
# HSEA/FDR virus
gsea_rlt = readRDS('results/gsea_nosign_contig_host.rds')
gsea_rlt = gsea_rlt %>% filter(padj < 0.1) %>% 
  filter(pathway %in% c('Klebsiella','Prevotella','Actinomyces','Colidextribacter','Subdoligranulum'))
vdiff = read.xlsx('results/diff_contigs_preterm_mixed.xlsx')
vlist = union(unlist(gsea_rlt$leadingEdge), vdiff %>% filter(pv_FDR<0.05) %>% pull(exposure))
# HSEA/FDR bact
bdiff = read.xlsx('results/diff_16s_preterm_clr_iphop_all.xlsx')
glist = union(c('g10', 'g94', 'g70', 'g129','g9'), bdiff %>% filter(pv_FDR<0.05) %>% pull(exposure))

# Evaluating validation data distribution
# Removing features with SD = 0
contig_type = read.xlsx('results/virome_abundance_table.xlsx')
val_summary = data.frame(contig.id = vlist,
                         mean = vdata %>% select(all_of(vlist)) %>% colMeans(),
                         sd = apply(vdata %>% select(all_of(vlist)), 2, sd)) %>% 
  left_join(contig_type %>% select(contig.id, type))
vlist = val_summary %>% filter(sd > 0) %>% pull(contig.id) # 136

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
cov_name = c('wk','age','BMI_prep','parity','smk','drk','no_inflam_prep',"cat_carbo",
             "cat_meat","cat_egg","cat_dairy","cat_vege","cat_fruit", "transit_grp2")

cl <- makeCluster(getOption("cl.cores", 10))
registerDoSNOW(cl)
pb <- txtProgressBar(max = nrow(pair_list), style = 3)
progress <- function(n) setTxtProgressBar(pb, n)
opts <- list(progress = progress)
rlt = foreach(ll = 1:nrow(pair_list), .combine = rbind, .options.snow = opts,
              .packages = c('lme4','lmerTest','stringr')) %dopar% {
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
                                        str_detect(micro_name, '^g\\d+')~'bact'))
rlt = rlt %>% left_join(binfo, by = c('micro_name'='ID')) %>% 
  left_join(hostinfo %>% select(micro_name=contig.id, host_name = genus, SILVA_genus:SILVA_lineage)) %>% 
  left_join(minfo, by=c('meta_name'='Index'))
rlt = rlt %>% group_by(source) %>% 
  mutate(pv_FWER = p.adjust(pv, 'bonferroni'),
         pv_FDR = p.adjust(pv, 'fdr'), .after = pv) %>% 
  ungroup()
write.xlsx(rlt, 'results/metab_micro_lme_adjwt_validation_core_micro.xlsx')

## meta-analysis ------------------------------------
# Pairwise associations in discovery subcohort
rlt_lme = read.xlsx('results/metab_micro_lme_adjwt_core_micro.xlsx')
vm_cor = rlt_lme %>% filter(source == 'virus')
bm_cor = rlt_lme %>% filter(source == 'bact')
vm_cor = vm_cor %>% filter(pv_FDR < 0.05) # 480/5495
bm_cor = bm_cor %>% filter(pv_FDR < 0.05) # 51/700

# Pairwise associations in validation subcohort
val_lme = read.xlsx('results/metab_micro_lme_adjwt_validation_core_micro.xlsx')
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
write.xlsx(meta_2c, 'results/corr_virus_metab_lme_metafor_validated_core_micro.xlsx')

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
write.xlsx(meta_2c, 'results/corr_bact_metab_lme_metafor_validated_core_micro.xlsx')

# Bacteria/viruses -> metabolites interaction -------------------------------------------------
## discovery -----------------------------------------------
id_info = readRDS('data/id_cov_long.rds')
mdata = readRDS('data/metabolite_merge_logz.rds')
vdata = readRDS('data/virome_mixed_relab.rds')
bdata = readRDS('data/16s_clr.rds')
minfo = read.xlsx('data/metabolites_info_623_THSBC_merge_corrected.xlsx')
hostinfo = fread('data/hostinfo_iphop.txt')
binfo = fread('data/g_genus.txt')
datac = id_info %>% left_join(vdata %>% select(-group)) %>% 
  left_join(bdata) %>% left_join(mdata)
cov_name = c('wk','age','BMI_prep','parity','smk','drk','no_inflam_prep',"cat_carbo",
             "cat_meat","cat_egg","cat_dairy","cat_vege","cat_fruit", "transit_grp2")
# PTB-associated multi-omics biomarker # metabolites
mdiff = read.xlsx('results/diff_metabolite_preterm_logz.xlsx')
mlist = mdiff %>% filter(pv_FDR<0.05) %>% pull(exposure) %>% unique()
# HSEA-enriched viruses
gsea_rlt = readRDS('results/gsea_nosign_contig_host.rds')
gsea_rlt = gsea_rlt %>% filter(padj < 0.1) %>% 
  filter(pathway %in% c('Klebsiella','Prevotella','Actinomyces','Colidextribacter','Subdoligranulum'))
vlist = unique(unlist(gsea_rlt$leadingEdge))
# HSEA-enriched bacteria
glist = c('g10', 'g94', 'g70', 'g129','g9')

# IPW for selection bias
data_merge = datac %>% data.frame() %>% 
  mutate(wt = ifelse(group=='Preterm', 314/6983/0.5, (1 - 314/6983)/0.5)) %>% 
  group_by(period) %>% 
  mutate(wt_A = wt * n()/sum(wt),
         wt_B = wt * sum(wt)/sum(wt^2)) %>% 
  ungroup() %>% 
  select(id, period, wt_A, all_of(c(cov_name, mlist, glist, vlist))) %>% 
  tidyr::drop_na()

rlt_r2 = c()
for (k in 1:length(mlist)){
  for (bacti in glist){
    cat(sprintf('#### %s | %s (%d/%d) ####\n', format(Sys.time()), bacti, k, length(mlist)))
    meta_name = mlist[k]
    bname = case_match(bacti, 'g10'~'g__Prevotella', 'g94'~'g__Klebsiella',
                       'g70'~"g__Actinomyces", 'g129'~"g__Colidextribacter",
                       'g9'~"g__Subdoligranulum")
    vmatch = intersect(vlist, hostinfo %>% filter(SILVA_genus==bname) %>% pull(contig.id))
    # get virome PC5
    PC_vir = get_PC(data_merge %>% select(all_of(vmatch)), thre = 0, ndim = 5)
    names(PC_vir$df) = paste0('v', bacti, names(PC_vir$df))
    data_tmp = bind_cols(data_merge, PC_vir$df)
    # NULL model
    rule_null = as.formula(paste(meta_name, '~(1|id)+', str_flatten(cov_name, '+')))
    fit_null = lmer(rule_null, data = data_tmp, weights = wt_A)
    R2_null = MuMIn::r.squaredGLMM(fit_null)[1]
    # Virus model
    rule_virus = as.formula(paste(meta_name, '~(1|id)+', str_flatten(c(names(PC_vir$df), cov_name), '+')))
    fit_virus = lmer(rule_virus, data = data_tmp, weights = wt_A)
    R2_virus = MuMIn::r.squaredGLMM(fit_virus)[1] - R2_null
    pv_virus = anova(fit_virus, fit_null)[2, 'Pr(>Chisq)']
    # Bacteria model
    rule_bact = as.formula(paste(meta_name, '~(1|id)+', str_flatten(c(bacti, cov_name), '+')))
    fit_bact = lmer(rule_bact, data = data_tmp, weights = wt_A)
    R2_bact = MuMIn::r.squaredGLMM(fit_bact)[1] - R2_null
    pv_bact = anova(fit_bact, fit_null)[2, 'Pr(>Chisq)']
    # Bacteria + Virus model
    rule_add = as.formula(paste(meta_name, '~(1|id)+', str_flatten(c(names(PC_vir$df), bacti, cov_name), '+')))
    fit_add = lmer(rule_add, data = data_tmp, weights = wt_A)
    R2_add = MuMIn::r.squaredGLMM(fit_add)[1] - R2_null
    pv_add = anova(fit_add, fit_null)[2, 'Pr(>Chisq)']
    # Bacteria * Virus PC1 model
    rule_inter = as.formula(paste(meta_name, '~(1|id)+',paste0('v',bacti,'PC1:',bacti,'+'), str_flatten(c(names(PC_vir$df), bacti, cov_name), '+')))
    fit_inter = lmer(rule_inter, data = data_tmp, weights = wt_A)
    R2_inter = MuMIn::r.squaredGLMM(fit_inter)[1] - R2_null
    pv_inter = anova(fit_inter, fit_add)[2, 'Pr(>Chisq)']
    pv_total = anova(fit_inter, fit_null)[2, 'Pr(>Chisq)']
    # R2 summary
    R2_virus_net = R2_add - R2_bact
    R2_bact_net = R2_add - R2_virus
    R2_both = R2_virus + R2_bact - R2_add
    R2_both2 = R2_both + R2_inter - R2_add
    tmp_rlt = data.frame(meta_name, genus=bname, 
                         R2_virus_net, R2_bact_net, R2_both, R2_both2,
                         R2_virus, R2_bact, R2_add, R2_inter, 
                         pv_virus, pv_bact, pv_add, pv_inter, pv_total)
    rlt_r2 = rbind(rlt_r2, tmp_rlt)
  }
}
rlt_r2 = rlt_r2 %>% left_join(minfo, by=c('meta_name'='Index'))
rlt_r2 = rlt_r2 %>% relocate(sugg_cmpd_name, .after=meta_name)
write.xlsx(rlt_r2, 'results/total_micro_to_metab_lmeR2_adjwt.xlsx')

## validation -----------------------------------------------------------
id_info = readRDS('data/validation_id_cov_long.rds')
mdata = readRDS('data/validation_metabolite_merge_logz.rds')
vdata = readRDS('data/validation_virome_mixed_relab.rds') # same transformation
bdata = readRDS('data/validation_16s_clr.rds')
minfo = read.xlsx('data/metabolites_info_623_THSBC_merge_corrected.xlsx')
hostinfo = fread('data/hostinfo_iphop.txt')
binfo = fread('data/g_genus.txt')
datac = id_info %>% left_join(vdata) %>% 
  left_join(bdata %>% select(-batch, -sample_id)) %>% 
  left_join(mdata %>% select(-batch, -sample_id))
datac = datac %>% tidyr::drop_na() %>% 
  group_by(id) %>% filter(n()==3) %>% ungroup() # 108*3
icp_list = read.xlsx('../ICP菌群/data/TSBC_omics_disease_info_7281.xlsx')
icp_list = icp_list %>% filter(ICP==1) %>% pull(id)

cov_name = c('wk','age','BMI_prep','parity','smk','drk','no_inflam_prep',"cat_carbo",
             "cat_meat","cat_egg","cat_dairy","cat_vege","cat_fruit", "transit_grp2")
# PTB-associated multi-omics biomarker # metabolites
mdiff = read.xlsx('results/diff_metabolite_preterm_logz.xlsx')
mlist = mdiff %>% filter(pv_FDR<0.05) %>% pull(exposure) %>% unique()
# HSEA-enriched viruses
gsea_rlt = readRDS('results/gsea_nosign_contig_host.rds')
gsea_rlt = gsea_rlt %>% filter(padj < 0.1) %>% 
  filter(pathway %in% c('Klebsiella','Prevotella','Actinomyces','Colidextribacter','Subdoligranulum'))
vlist = unique(unlist(gsea_rlt$leadingEdge))
# HSEA-enriched bacteria
glist = c('g10', 'g94', 'g70', 'g129','g9')

# Evaluating validation data distribution
# Removing features with SD = 0
contig_type = read.xlsx('results_v1/virome_abundance_table.xlsx')
val_summary = data.frame(contig.id = vlist,
                         mean = vdata %>% select(all_of(vlist)) %>% colMeans(),
                         sd = apply(vdata %>% select(all_of(vlist)), 2, sd)) %>% 
  left_join(contig_type %>% select(contig.id, type))
vlist = val_summary %>% filter(sd > 0) %>% pull(contig.id) # 120

# IPW for selection bias
case_prevalence = 458/7281
case_prop = mean(datac$id %in% icp_list)
data_merge = datac %>% data.frame() %>% 
  mutate(wt = ifelse(id %in% icp_list, case_prevalence/case_prop, (1 - case_prevalence)/(1- case_prop))) %>% 
  group_by(period) %>% 
  mutate(wt_A = wt * n()/sum(wt),
         wt_B = wt * sum(wt)/sum(wt^2)) %>% 
  ungroup() %>% 
  select(id, period, wt_A, all_of(c(cov_name, mlist, glist, vlist))) %>% 
  tidyr::drop_na()

rlt_r2 = c()
for (k in 1:length(mlist)){
  for (bacti in glist){
    cat(sprintf('#### %s | %s (%d/%d) ####\n', format(Sys.time()), bacti, k, length(mlist)))
    meta_name = mlist[k]
    bname = case_match(bacti, 'g10'~'g__Prevotella', 'g94'~'g__Klebsiella',
                       'g70'~"g__Actinomyces", 'g129'~"g__Colidextribacter",
                       'g9'~"g__Subdoligranulum")
    vmatch = intersect(vlist, hostinfo %>% filter(SILVA_genus==bname) %>% pull(contig.id))
    # get virome PC5
    PC_vir = get_PC(data_merge %>% select(all_of(vmatch)), thre = 0, ndim = 5)
    names(PC_vir$df) = paste0('v', bacti, names(PC_vir$df))
    data_tmp = bind_cols(data_merge, PC_vir$df)
    # NULL model
    rule_null = as.formula(paste(meta_name, '~(1|id)+', str_flatten(cov_name, '+')))
    fit_null = lmer(rule_null, data = data_tmp, weights = wt_A)
    R2_null = MuMIn::r.squaredGLMM(fit_null)[1]
    # Virus model
    rule_virus = as.formula(paste(meta_name, '~(1|id)+', str_flatten(c(names(PC_vir$df), cov_name), '+')))
    fit_virus = lmer(rule_virus, data = data_tmp, weights = wt_A)
    R2_virus = MuMIn::r.squaredGLMM(fit_virus)[1] - R2_null
    pv_virus = anova(fit_virus, fit_null)[2, 'Pr(>Chisq)'] # 自动拟合ML
    # Bacteria model
    rule_bact = as.formula(paste(meta_name, '~(1|id)+', str_flatten(c(bacti, cov_name), '+')))
    fit_bact = lmer(rule_bact, data = data_tmp, weights = wt_A)
    R2_bact = MuMIn::r.squaredGLMM(fit_bact)[1] - R2_null
    pv_bact = anova(fit_bact, fit_null)[2, 'Pr(>Chisq)']
    # Bacteria + Virus model
    rule_add = as.formula(paste(meta_name, '~(1|id)+', str_flatten(c(names(PC_vir$df), bacti, cov_name), '+')))
    fit_add = lmer(rule_add, data = data_tmp, weights = wt_A)
    R2_add = MuMIn::r.squaredGLMM(fit_add)[1] - R2_null
    pv_add = anova(fit_add, fit_null)[2, 'Pr(>Chisq)']
    # Bacteria * Virus PC1 model
    rule_inter = as.formula(paste(meta_name, '~(1|id)+',paste0('v',bacti,'PC1:',bacti,'+'), str_flatten(c(names(PC_vir$df), bacti, cov_name), '+')))
    fit_inter = lmer(rule_inter, data = data_tmp, weights = wt_A)
    R2_inter = MuMIn::r.squaredGLMM(fit_inter)[1] - R2_null
    pv_inter = anova(fit_inter, fit_add)[2, 'Pr(>Chisq)']
    pv_total = anova(fit_inter, fit_null)[2, 'Pr(>Chisq)']
    # R2 summary
    R2_virus_net = R2_add - R2_bact
    R2_bact_net = R2_add - R2_virus
    R2_both = R2_virus + R2_bact - R2_add
    R2_both2 = R2_both + R2_inter - R2_add
    tmp_rlt = data.frame(meta_name, genus=bname, R2_virus_net, R2_bact_net, R2_both, R2_both2,
                         R2_virus, R2_bact, R2_add, R2_inter, 
                         pv_virus, pv_bact, pv_add, pv_inter, pv_total)
    rlt_r2 = rbind(rlt_r2, tmp_rlt)
  }
}
rlt_r2 = rlt_r2 %>% left_join(minfo, by=c('meta_name'='Index'))
rlt_r2 = rlt_r2 %>% relocate(sugg_cmpd_name, .after=meta_name)
write.xlsx(rlt_r2, 'results/total_micro_to_metab_lmeR2_adjwt_validation.xlsx')

# Virus-metabolite biological link ------------------------------
# 1. Filter by HSEA/FDR virus
gsea_rlt = readRDS('results/gsea_nosign_contig_host.rds')
gsea_rlt = gsea_rlt %>% filter(padj < 0.1) %>% 
  filter(pathway %in% c('Klebsiella','Prevotella','Actinomyces','Colidextribacter','Subdoligranulum'))
vdiff = read.xlsx('results/diff_contigs_preterm_mixed.xlsx')
vlist = union(unlist(gsea_rlt$leadingEdge), vdiff %>% filter(pv_FDR<0.05) %>% pull(exposure))

# 2. filter by cumulative probability > 0.9
ec_info = fread('data/ec_info.csv')
ec_info = ec_info %>% select(ID, name, reaction:website)
virus_func = fread('data/enzyme_result/enzyme_result_with_probability_merge.csv')
virus_func = virus_func %>% filter(contig.id %in% vlist) %>% 
  mutate(score = FirstProbability*SecondProbability*ThirdProbability) %>% 
  mutate(score = ifelse(ThirdProbability==1, score, score*FourthProbability)) %>% 
  select(Accession, contig.id, score, FinalResult:other_names) %>% 
  filter(score > 0.9)
virus_func = virus_func %>% left_join(ec_info, by = c('FinalResult'='ID'))
n_distinct(virus_func$FinalResult) # 196 EC
n_distinct(virus_func$contig.id) # 117 virus

# manual check: Enzyme-catalyzed reactions
check_list = virus_func %>% select(FinalResult:comment) %>% unique()
check_list = check_list %>%
  mutate(
    EC_level3 = str_extract(FinalResult, "^\\d+\\.\\d+\\.\\d+"),
    module = case_when(
      # Peptidases
      str_starts(EC_level3, "3\\.4\\.") ~ "Peptidases",
      # Aspartate metabolism
      FinalResult %in% c("2.6.1.1", "2.1.3.2", "6.3.4.5", "1.4.3.16", "6.3.1.1", "6.3.5.4", "1.2.1.11") ~ "Aspartate metabolism",
      # Glutamate-coupled aminotransferases
      str_starts(EC_level3, "2\\.6\\.1") & FinalResult!='2.6.1.119' ~ "Glutamate-coupled aminotransferases",
      # Nucleotide metabolism
      FinalResult %in% c("1.3.1.14", "1.3.98.1", "1.17.4.1", "1.1.98.6", "2.1.1.45", "2.1.1.148", "3.6.1.23", "2.7.4.8", "2.7.4.25") ~ "Nucleotide metabolism",
      TRUE ~ "Other AMGs"
    ), .before = FinalResult
  )
virus_func = virus_func %>% select(Accession:FinalResult) %>% left_join(check_list)
write.xlsx(virus_func, 'results/enzyme_predict_ec196.xlsx')

