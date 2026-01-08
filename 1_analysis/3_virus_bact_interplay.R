###################################################################################
# Analyses in Fig 3
# virome-bacteriome interaction analysis. 
###################################################################################
library(dplyr)
library(data.table)
library(stringr)
library(reshape2)
library(openxlsx)
library(ggplot2)
library(vegan)
library(lme4)
library(lmerTest)
library(doParallel)
library(patchwork)
source('help_func.R')
select = dplyr::select

# Associations between bacterial genera and PTB --------------------------------------
vdata = readRDS('data/virome_mixed_relab.rds')
bdata = readRDS('data/16s_clr.rds')
hostinfo = fread('data/hostinfo_iphop.txt')
binfo = fread('data/g_genus_new.txt')
id_info = readRDS('data/id_cov_long.rds')
datac = id_info %>% left_join(vdata %>% select(-group)) %>% left_join(bdata)
# bacterial genera with 16S data
glist=c("g__Agathobacter", "g__Alistipes", "g__Alloprevotella",
        "g__Bacteroides", "g__Bifidobacterium", "g__Blautia",
        "g__Butyricicoccus", "g__Eggerthella", "g__Eubacterium",
        "g__Faecalibacterium", "g__Lachnospira", "g__Megamonas",
        "g__Odoribacter", "g__Parabacteroides", "g__Phascolarctobacterium",
        "g__Prevotella", "g__Pseudomonas", "g__Rhodococcus",
        "g__Roseburia", "g__Rothia", "g__Ruminococcus",
        "g__Streptococcus", "g__Burkholderia-Caballeronia-Paraburkholderia", "g__Escherichia-Shigella") #24
# check for prevalence and mean relative abundance
bdata_relab = readRDS('data/16s_relab.rds') %>% select(-c(1:4))
abund_tab = data.frame(ID = colnames(bdata_relab),
                       prevalence=colMeans(bdata_relab > 0, na.rm = T),
                       mean_abund=colMeans(bdata_relab, na.rm = T),
                       prevalence_T1=colMeans(bdata_relab[bdata$period=='T1',] > 0, na.rm = T),
                       mean_abund_T1=colMeans(bdata_relab[bdata$period=='T1',], na.rm = T),
                       prevalence_T2=colMeans(bdata_relab[bdata$period=='T2',] > 0, na.rm = T),
                       mean_abund_T2=colMeans(bdata_relab[bdata$period=='T2',], na.rm = T),
                       prevalence_T3=colMeans(bdata_relab[bdata$period=='T3',] > 0, na.rm = T),
                       mean_abund_T3=colMeans(bdata_relab[bdata$period=='T3',], na.rm = T))
abund_tab = abund_tab %>% left_join(binfo %>% select(ID, genus=genus2)) %>% 
  filter(genus %in% glist) %>% relocate(genus, .after = ID)
# write.xlsx(abund_tab, 'results/genus_abundance_table.xlsx')
# Pseudomonas and Rhodococcus are very rare

glist = unique(binfo %>% select(genus2, ID)) %>% 
  filter(genus2 %in% glist) %>% 
  filter(ID %in% names(bdata))
datac$group = factor(datac$group, levels = c('Term','Preterm'))

# single period
rlt = c()
cov_name = c('age','BMI_prep', 'wk','smk','drk','no_inflam_prep')
for (t in c('T1','T2','T3')){
  for (microi in glist$ID) {
    datac_new = datac %>% filter(period == t) %>% data.frame()
    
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
library(lme4)
library(lmerTest)
cov_name = c('age','BMI_prep','wk','smk','drk','no_inflam_prep','period')
for (microi in glist$ID) {
  rule = as.formula(paste0(microi,'~(1|id) + group +',str_flatten(cov_name,'+')))
  fit = lmer(rule, data = datac, REML = F)
  beta = summary(fit)$coefficients[2, 'Estimate']
  pv = summary(fit)$coefficients[2, 'Pr(>|t|)']
  ntab = data.frame(exposure = microi, outcome = 'Preterm', period = 'Pooled',
                    beta = beta, pv = pv)
  rlt = rbind(rlt, ntab)
}
rlt = rlt %>% left_join(unique(binfo %>% select(genus2, ID)), by=c('exposure'='ID')) %>% 
  group_by(period) %>% 
  mutate(pv_FWER = p.adjust(pv, 'bonferroni'),
         pv_FDR = p.adjust(pv, 'BH')) %>% 
  ungroup()
write.xlsx(rlt, 'results/diff_16s_preterm_clr_iphop.xlsx')

# Bact-virus partial Pearson correlations ----------------------------------------
vdata = readRDS('data/virome_mixed_relab.rds')
bdata = readRDS('data/16s_clr.rds')
hostinfo = fread('data/hostinfo_iphop.txt')
binfo = fread('data/g_genus_new.txt')
id_info = readRDS('data/id_cov_long.rds')
datac = id_info %>% left_join(vdata %>% select(-group)) %>% left_join(bdata)
# differential viral contigs
rlt_pool = read.xlsx('results/diff_contigs_preterm_mixed.xlsx')
rlt_pool = rlt_pool %>% filter(pv_FDR < 0.2) %>% rename(contig.id=exposure)
vlist = unique(rlt_pool %>% pull(contig.id))  # 170 contigs
vlist = list(T1 = vlist, T2 = vlist, T3 = vlist)
# differential bacterial hosts
glist = c('g__Bifidobacterium','g__Burkholderia-Caballeronia-Paraburkholderia',
          'g__Blautia','g__Streptococcus', 'g__Bacteroides',
          'g__Escherichia-Shigella', 'g__Agathobacter', 'g__Alistipes','g__Prevotella')
hostlist = do.call(rbind, lapply(vlist, function(x){
  hostinfo %>% 
    mutate(genus2 = case_match(genus2, 'g__Burkholderia'~'g__Burkholderia-Caballeronia-Paraburkholderia',
                               'g__Escherichia'~'g__Escherichia-Shigella', .default = genus2)) %>% 
    filter(genus2 %in% glist) %>% 
    filter(contig.id %in% x) %>%
    select(genus=genus2, contains('contig')) %>% 
    arrange(genus) %>% 
    left_join(binfo %>% select(genus, gid=ID)) %>% 
    relocate(gid, .before = 1) %>% 
    data.frame()
}))
hostlist$period = str_remove(rownames(hostlist), '\\..*$')
table(hostlist %>% select(genus, period))

# Concurrent associations & testing for temporal variation/trends
library(pbkrtest)
rlt = c()
cov_name = c('age','BMI_prep','smk','drk','no_inflam_prep')
datac = datac %>% data.frame() %>% 
  mutate(wt = ifelse(group=='Preterm', 314/6983/0.5, (1 - 314/6983)/0.5)) %>% 
  group_by(period) %>% 
  mutate(wt_A = wt * n()/sum(wt),
         wt_B = wt * sum(wt)/sum(wt^2)) %>% 
  ungroup()
datac_trend = datac %>% mutate(period = as.numeric(str_remove(period, 'T')))
for (bact_i in glist){
  vmatch = unique(hostlist %>% filter(genus==bact_i) %>% pull(contig.id))
  microi = unique(hostlist %>% filter(genus==bact_i) %>% pull(gid))
  for (virus_i in vmatch){
    # temporal variation
    rule0 = as.formula(paste(microi,'~(1|id)+',virus_i,'+period+',str_flatten(cov_name, '+')))
    fit0 = lmer(rule0, data=datac, REML = F, weights = wt_A)
    rule1 = as.formula(paste(microi,'~(1|id)+',virus_i,'*period+',str_flatten(cov_name, '+')))
    fit1 = lmer(rule1, data=datac, REML = F, weights = wt_A)
    pv_interact = anova(fit0, fit1, type=2, ddf="Kenward-Roger")$`Pr(>Chisq)`[2]
    # trends
    rule1 = as.formula(paste(microi,'~(1|id)+',virus_i,'*period+',str_flatten(cov_name, '+')))
    fit1 = lmer(rule1, data=datac_trend, REML = F, weights = wt_A)
    pv_trend = summary(fit1)$coefficients[paste0(virus_i,':period'),'Pr(>|t|)']
    rlt = rbind(rlt, data.frame(bid = microi, bact_name=bact_i, contig.id=virus_i, pv_interact, pv_trend))
  }
}
# write.xlsx(rlt, 'results/diff_contig_16shost_time_change_correlation.xlsx')

# period-specific correlations
cor_all = c()
cov_name = c('age','BMI_prep','smk','drk','no_inflam_prep','wk')
for (i in c('T1','T2','T3')){
  for (j in c('T1','T2','T3')){
    if (i != j) next
    data_virus = datac %>% filter(period==i) %>% 
      select(id, wt, contains('contig'), all_of(cov_name))
    data_bact = datac %>% filter(period==j) %>% select(id, matches('^newg\\d+'))
    hostlist_i = hostlist %>% filter(period==i)
    data_merge = data_virus %>% left_join(data_bact) %>% data.frame()
    cor_rlt = foreach(k=1:nrow(hostlist_i), .packages = c('dplyr','weights'), .combine = rbind) %do% 
      weight_pcor(hostlist_i[k,1], hostlist_i[k,3], 'wt', cov_name, data_merge)
    cor_rlt = cbind(hostlist_i$genus, cor_rlt) %>% mutate(period_virus=i, period_bact=j)
    cor_all = rbind(cor_all, cor_rlt)
  }
}
names(cor_all) = c('genus','gid','contig.id','rho','pv','period_virus','period_bact')

# Pooled correlations
cl <- makeCluster(8)
registerDoParallel(cl)
hostlist_i = hostlist %>% filter(period=='T1')
rm_cor = foreach(i=1:nrow(hostlist_i), .packages = c('lme4','dplyr','stringr','weights'), .combine = rbind) %dopar%
  weight_rmcorr(hostlist_i[i,1], hostlist_i[i,3], 'wt', cov_name, datac)
stopCluster(cl)
rm_cor = cbind(hostlist_i$genus, data.frame(rm_cor)) %>%
  mutate(period_virus='Pooled', period_bact='Pooled')
names(rm_cor) = c('genus','gid','contig.id','rho','pv','period_virus','period_bact')

cor_all = rbind(cor_all, rm_cor)
cor_all = cor_all %>% arrange(period_virus, period_bact, pv) %>% 
  group_by(period_virus, period_bact) %>% 
  mutate(pv_FWER = p.adjust(pv, 'bonferroni'),
         pv_FDR = p.adjust(pv, 'fdr')) %>% 
  ungroup()
write.xlsx(cor_all, 'results/diff_contig_16shost_correlation_eachperiod.xlsx')

# Bact->virus variance explained --------------------------------------------------
# Bray-Curtis adonis2 R2
vdata = readRDS('data/virome_relab.rds')
bdata = readRDS('data/16s_clr.rds')
hostinfo = fread('data/hostinfo_iphop.txt')
binfo = fread('data/g_genus_new.txt')
id_info = readRDS('data/id_cov_long.rds')
datac = id_info %>% left_join(vdata %>% select(-group)) %>% left_join(bdata)

# differential viral contigs
rlt_pool = read.xlsx('results/diff_contigs_preterm_mixed.xlsx')
rlt_pool = rlt_pool %>% filter(pv_FDR < 0.2) %>% rename(contig.id=exposure)
vlist = unique(rlt_pool %>% pull(contig.id))
vlist = list(T1 = vlist, T2 = vlist, T3 = vlist)
# differential bacterial hosts
glist = c('g__Bifidobacterium','g__Eubacterium','g__Burkholderia-Caballeronia-Paraburkholderia',
          'g__Blautia','g__Streptococcus', 'g__Rothia', 'g__Bacteroides',
          'g__Escherichia-Shigella', 'g__Agathobacter', 'g__Alistipes','g__Prevotella')
hostlist = do.call(rbind, lapply(vlist, function(x){
  hostinfo %>% 
    mutate(genus2 = case_match(genus2, 'g__Burkholderia'~'g__Burkholderia-Caballeronia-Paraburkholderia',
                               'g__Escherichia'~'g__Escherichia-Shigella', .default = genus2)) %>% 
    filter(genus2 %in% glist) %>% 
    filter(contig.id %in% x) %>%
    select(genus=genus2, contains('contig')) %>% 
    arrange(genus) %>% 
    left_join(binfo %>% select(genus, gid=ID)) %>% 
    relocate(gid, .before = 1) %>% 
    data.frame()
}))
hostlist$period = str_remove(rownames(hostlist), '\\..*$')
table(hostlist %>% select(genus, period))
datac = datac %>% data.frame() %>% 
  mutate(wt = ifelse(group=='Preterm', 314/6983/0.5, (1 - 314/6983)/0.5)) %>% 
  group_by(period) %>% 
  mutate(wt_A = wt * n()/sum(wt),
         wt_B = wt * sum(wt)/sum(wt^2)) %>% 
  ungroup()

R2_rlt = c()
n_random = 1e+3; seed = 9999
seed_random = sample(1:1e+9, n_random)
for (i in c('T1','T2','T3')){
  for (j in c('T1','T2','T3')){
    if (i < j) next
    cat('\n', format(Sys.time()),i, j, ':')
    data_virus = datac %>% filter(period==i) %>% select(id, wt, contains('contig'))
    data_bact = datac %>% filter(period==j) %>% select(id, matches('^newg\\d+'))
    hostlist_i = hostlist %>% filter(period==i)
    data_merge = data_virus %>% left_join(data_bact, by='id') %>% data.frame()
    
    for (microi in unique(hostlist_i$gid)){
      cat(microi, '\t')
      v_match = hostlist_i %>% filter(gid==microi) %>% pull(contig.id)
      v_unmatch = setdiff(vlist[[i]], v_match)
      
      data_merge_clean = data_merge %>% select(wt, all_of(c(microi, vlist[[i]])))
      data_merge_clean = data_merge_clean[complete.cases(data_merge_clean),]
      wt_input = data_merge_clean$wt
      Y = as.matrix(data_merge_clean[,microi])
      
      # matched # distances between zero vectors are zero
      X_match = as.matrix(data_merge_clean[,v_match])
      bray_dist = vegdist(X_match, method = 'bray')
      bray_dist[is.nan(bray_dist)] = 0
      R2_match = weighted_dist_R2(bray_dist, y = Y, w = wt_input)
      # beta_test = adonis2(bray_dist ~ Y, permutations = 0)
      # R2_match = beta_test$R2[1]
      
      # unmatched # distances between zero vectors are zero
      # random sampling of equal-sized viral sets
      cl <- makeCluster(16)
      registerDoParallel(cl)
      R2_unmatch = foreach(seedi=seed_random, .packages = c('dplyr','vegan'), .combine = 'c') %dopar% {
        set.seed(seedi)
        v_random = sample(v_unmatch, length(v_match))
        X_unmatch = as.matrix(data_merge_clean[,v_random])
        bray_dist = vegdist(X_unmatch, method = 'bray')
        bray_dist[is.nan(bray_dist)] = 0
        weighted_dist_R2(bray_dist, y = Y, w = wt_input)
        # beta_test = adonis2(bray_dist ~ Y, permutations = 0)
        # beta_test$R2[1]
      }
      stopCluster(cl)
      pv = 2*min(sum(R2_unmatch > R2_match), sum(R2_unmatch < R2_match))/length(R2_unmatch)
      R2_rlt = rbind(R2_rlt, data.frame(gid=microi, genus=hostlist_i[hostlist_i$gid==microi,2][1], 
                                        period_virus=i, period_bact=j, v_count = length(v_match),
                                        R2_match, R2_unmatch_50 = median(R2_unmatch),
                                        R2_unmatch_75 = quantile(R2_unmatch, 0.75),
                                        R2_unmatch_90 = quantile(R2_unmatch, 0.90),
                                        pv = pv))
    }
  }
}
write.xlsx(R2_rlt, 'results/16shost_to_contig_brayR2_anyperiod_iphop.xlsx')

# Virus->bact variance explained --------------------------------------------------
# linear/ridge regression R2
library(glmnet)
vdata = readRDS('data/virome_mixed_relab.rds')
bdata = readRDS('data/16s_clr.rds')
hostinfo = fread('data/hostinfo_iphop.txt')
binfo = fread('data/g_genus_new.txt')
id_info = readRDS('data/id_cov_long.rds')
datac = id_info %>% left_join(vdata %>% select(-group)) %>% left_join(bdata)
# differential viral contigs
rlt_pool = read.xlsx('results/diff_contigs_preterm_mixed.xlsx')
rlt_pool = rlt_pool %>% filter(pv_FDR < 0.2) %>% rename(contig.id=exposure)
vlist = unique(rlt_pool %>% pull(contig.id))
vlist = list(T1 = vlist, T2 = vlist, T3 = vlist)
# differential bacterial hosts
glist = c('g__Bifidobacterium','g__Eubacterium','g__Burkholderia-Caballeronia-Paraburkholderia',
          'g__Blautia','g__Streptococcus', 'g__Rothia', 'g__Bacteroides',
          'g__Escherichia-Shigella', 'g__Agathobacter', 'g__Alistipes','g__Prevotella')
hostlist = do.call(rbind, lapply(vlist, function(x){
  hostinfo %>% 
    mutate(genus2 = case_match(genus2, 'g__Burkholderia'~'g__Burkholderia-Caballeronia-Paraburkholderia',
                               'g__Escherichia'~'g__Escherichia-Shigella', .default = genus2)) %>% 
    filter(genus2 %in% glist) %>% 
    filter(contig.id %in% x) %>%
    select(genus=genus2, contains('contig')) %>% 
    arrange(genus) %>% 
    left_join(binfo %>% select(genus, gid=ID)) %>% 
    relocate(gid, .before = 1) %>% 
    data.frame()
}))
hostlist$period = str_remove(rownames(hostlist), '\\..*$')
table(hostlist %>% select(genus, period))
datac = datac %>% data.frame() %>% 
  mutate(wt = ifelse(group=='Preterm', 314/6983/0.5, (1 - 314/6983)/0.5)) %>% 
  group_by(period) %>% 
  mutate(wt_A = wt * n()/sum(wt),
         wt_B = wt * sum(wt)/sum(wt^2)) %>% 
  ungroup()

R2_rlt = c()
n_random = 1e+3; seed = 9999
seed_random = sample(1:1e+9, n_random)
for (i in c('T1','T2','T3')){
  for (j in c('T1','T2','T3')){
    if (i > j) next
    cat('\n', format(Sys.time()),i, j, ':')
    data_virus = datac %>% filter(period==i) %>% select(id, wt, contains('contig'))
    data_bact = datac %>% filter(period==j) %>% select(id, matches('^newg\\d+'))
    hostlist_i = hostlist %>% filter(period==i)
    data_merge = data_virus %>% left_join(data_bact, by='id') %>% data.frame()
    
    for (microi in unique(hostlist_i$gid)){
      cat(microi, '\t')
      v_match = hostlist_i %>% filter(gid==microi) %>% pull(contig.id)
      v_unmatch = setdiff(vlist[[i]], v_match)
      
      data_merge_clean = data_merge %>% select(wt, all_of(c(microi, vlist[[i]])))
      data_merge_clean = data_merge_clean[complete.cases(data_merge_clean),]
      wt_input = data_merge_clean$wt
      Y_input = as.matrix(data_merge_clean[,microi])
      wt_mean = weighted.mean(Y_input, w = wt_input)
      
      # matched
      X_match = as.matrix(data_merge_clean[,v_match])
      set.seed(seed)
      if (length(v_match) > 5){
        fit = cv.glmnet(X_match, Y_input, alpha=0, nfolds = 10, weights = wt_input, family = "gaussian")
        pred = predict(fit, X_match, s = "lambda.min")
        R2_match = 1 - sum(wt_input * (Y_input - pred)^2) / sum(wt_input * (Y_input - wt_mean)^2)
      } else{
        # linear regression
        fit = lm(Y_input~X_match, weights = wt_input)
        pred = predict(fit)
        R2_match = 1 - sum(wt_input * (Y_input - pred)^2) / sum(wt_input * (Y_input - wt_mean)^2)
      }
      
      # unmatched # random sampling of equal-sized viral sets
      cl <- makeCluster(16)
      registerDoParallel(cl)
      R2_unmatch = foreach(seedi=seed_random, .packages = c('glmnet'), .combine = 'c') %dopar% {
        set.seed(seedi)
        v_random = sample(v_unmatch, length(v_match))
        X_unmatch = as.matrix(data_merge_clean[,v_random])
        if (length(v_random) > 5){
          fit = cv.glmnet(X_unmatch, Y_input, alpha=0, nfolds = 10, weights = wt_input, family = "gaussian")
          pred = predict(fit, X_unmatch, s = "lambda.min")
          R2 = 1 - sum(wt_input * (Y_input - pred)^2) / sum(wt_input * (Y_input - wt_mean)^2)
        } else{
          fit = lm(Y_input~X_unmatch, weights = wt_input)
          pred = predict(fit)
          R2 = 1 - sum(wt_input * (Y_input - pred)^2) / sum(wt_input * (Y_input - wt_mean)^2)
        }
        R2
      }
      stopCluster(cl)
      pv = 2*min(sum(R2_unmatch > R2_match), sum(R2_unmatch < R2_match))/length(R2_unmatch)
      R2_rlt = rbind(R2_rlt, data.frame(gid=microi, genus=hostlist_i[hostlist_i$gid==microi,2][1], 
                                        period_virus=i, period_bact=j,v_count = length(v_match),
                                        R2_match, R2_unmatch_50 = median(R2_unmatch),
                                        R2_unmatch_75 = quantile(R2_unmatch, 0.75),
                                        R2_unmatch_90 = quantile(R2_unmatch, 0.90),
                                        pv = pv))
    }
  }
}
write.xlsx(R2_rlt, 'results/contig_to_16shost_ridgeR2_anyperiod_iphop.xlsx')
