########################################################################
# Analyses in Fig 1
# Profiling maternal virome composition and temporal variation
# See 'plot_fig1.R' for Fig 1g specific analysis
########################################################################
library(dplyr)
library(data.table)
library(stringr)
library(reshape2)
library(openxlsx)
library(ggplot2)
library(patchwork)
library(vegan)
source('help_func.R')
select = dplyr::select

# Tab1 Subject characteristics and clinical metadata ---------------------------------------------
library(tableone)
id_info = readRDS('data/id_cov_short.rds')
id_info_wk = readRDS('data/id_cov_long.rds')
id_info_wk = id_info_wk %>% 
  select(id, period, wk) %>% 
  reshape2::dcast(id ~ period, value.var = 'wk')
names(id_info_wk) = c('id','wk_T1','wk_T2','wk_T3')
id_info = id_info %>% left_join(id_info_wk)
tab1 = CreateTableOne(vars = c('age','BMI_prep','smk','drk','no_inflam_prep','wk_T1','wk_T2','wk_T3'),
                      strata = 'group', data = id_info, addOverall = F,
                      factorVars = c('smk','drk','no_inflam_prep'))
tab1 = print(tab1, quote = F, printToggle = F, showAllLevels=F, contDigits = 1)
tab1 = cbind(' ' = rownames(tab1), tab1) %>% data.table()
write.xlsx(tab1, 'results/tableone100.xlsx')

# Rarefaction curve calculation --------------------------------
base_info = readRDS('data/id_cov_long.rds')
vdata = fread('data/virome.count.result.txt')
vdata = reshape2::melt(vdata, id.vars = 1, variable.name = 'sample') %>% 
  dcast(sample~contig.id, value.var = 'value')
vdata = vdata %>% mutate(id = str_extract(sample, '\\d{7}'),
                         period = str_extract(sample, '[A-C]'),
                         period = case_match(period, 'A'~'T1', 'B'~'T2', 'C'~'T3'),
                         .after = sample) %>% 
  left_join(base_info %>% select(id, period, group)) %>% relocate(group, .after = period)
vdata_count = vdata %>% select(contains('contig'))
# rowSums(vdata_count) %>% summary()
# wilcox.test(rowSums(vdata_count)~vdata$group) # no difference
rarecurve_data = rarecurve(vdata_count, step = 1e+4, sample = NULL)
save(rarecurve_data, file='results/virus_rarecurve.rdata')

# Variance partitioning of viral community -------------------------------------------------
vdata = readRDS('data/virome_relab.rds')
id_info = readRDS('data/id_cov_long.rds')
datac = id_info %>% left_join(vdata %>% select(-group))
datac$group = factor(datac$group, levels = c('Term','Preterm'))
cov_list = c('wk','age','BMI_prep','smk','drk','no_inflam_prep')

set.seed(1111)
var_explain = c()
for (t in c('All','T1','T2','T3')){
  if (t != 'All'){
    data_t = datac %>% filter(period==t)
  } else{
    data_t = datac
  }
  vdist = vegdist(data_t %>% select(contains('contig')), 'bray')
  vdist1 = vegdist(data_t %>% filter(group=='Preterm') %>% select(contains('contig')), 'bray')
  vdist0 = vegdist(data_t %>% filter(group=='Term') %>% select(contains('contig')), 'bray')
  for (i in 1:length(cov_list)){
    cov_name = cov_list[i]
    cat('Period:',t, ' Cov:',cov_name, '\n')
    if (cov_name=='wk' & t=='All') cov_name = c('wk','period')
    data_tmp = data_t %>% select(group, all_of(cov_name))
    rule = as.formula(paste0('vdist~', str_flatten(cov_name,'+')))
    fit = adonis2(rule, data = data_tmp, strata = data_tmp$group, by=NULL, permutations = 999, parallel = 8)
    # preterm
    rule = as.formula(paste0('vdist1~', str_flatten(cov_name,'+')))
    fit1 = adonis2(rule, data = data_tmp %>% filter(group=='Preterm'), by=NULL, permutations = 999, parallel = 8)
    # term
    rule = as.formula(paste0('vdist0~', str_flatten(cov_name,'+')))
    fit0 = adonis2(rule, data = data_tmp %>% filter(group=='Term'), by=NULL, permutations = 999, parallel = 8)
    
    rlt_tmp = data.frame(period=t, var_name=cov_name[1], 
                         R2=fit$R2[1], pv = fit$`Pr(>F)`[1],
                         R2_preterm=fit1$R2[1], pv_preterm = fit1$`Pr(>F)`[1],
                         R2_term = fit0$R2[1], pv_term = fit0$`Pr(>F)`[1])
    var_explain = rbind(var_explain, rlt_tmp)
  }
}
write.xlsx(var_explain, 'results/variance_explain_virus_relab_bray_grouped.xlsx')
