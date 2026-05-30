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
id_info = readRDS('data/id_cov_long.rds')
var_a = c('age','BMI_prep','parity','smk','drk','no_inflam_prep','wk_delivery')
var_rm = c('wk',"cat_carbo","cat_meat","cat_egg","cat_dairy","cat_vege","cat_fruit","transit_grp2")
id_info_wide = id_info %>% filter(period=='T1') %>% 
  select(id, group, all_of(var_a))
repeated_info_wide = id_info %>% select(id, period, all_of(var_rm)) %>%
  tidyr::pivot_wider(id_cols = id, names_from = period,
                     values_from = all_of(var_rm), 
                     names_glue = "{.value}_{period}")
id_info = id_info_wide %>% left_join(repeated_info_wide)
tab1 = CreateTableOne(vars = c(var_a, names(repeated_info_wide)[-1]), strata = 'group', data = id_info, addOverall = F,
                      factorVars = c('parity','smk','drk','no_inflam_prep', names(repeated_info_wide)[5:25]))
tab1 = print(tab1, quote = F, printToggle = F, showAllLevels=F, contDigits = 1)
tab1 = cbind(Variable = rownames(tab1), tab1) %>% data.table()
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
  left_join(base_info %>% select(id, period, group)) %>% 
  relocate(group, .after = period)
vdata_count = vdata %>% select(contains('contig'))
# rowSums(vdata_count) %>% summary()
# wilcox.test(rowSums(vdata_count)~vdata$group) # no difference
rarecurve_data <- lapply(seq_len(nrow(vdata_count)), function(i) {
  total_count = sum(vdata_count[i,])
  sample_id = as.character(vdata$sample[i])
  log_step = c(exp(seq(0, log(total_count), length.out = 100))+0.1, total_count) %>% 
    sort() %>% floor() %>% unique()
  rare_fit = rarefy(vdata_count[i,], se = FALSE, sample = log_step, MARGIN = 1)
  x = as.numeric(str_remove(colnames(rare_fit), 'N'))
  tmp = data.frame(sample=sample_id, x, y=rare_fit[1,])
  rownames(tmp) = NULL
  return(tmp)
})
save(rarecurve_data, file='results/virus_rarecurve.rdata')

# Variance partitioning of viral community -------------------------------------------------
vdata = readRDS('data/virome_relab.rds')
id_info = readRDS('data/id_cov_long.rds')
datac = id_info %>% left_join(vdata %>% select(-group))
datac$group = factor(datac$group, levels = c('Term','Preterm'))
cov_list = c('wk','age','BMI_prep','parity','smk','drk','no_inflam_prep',
             "cat_carbo","cat_meat","cat_egg","cat_dairy","cat_vege","cat_fruit", "transit_grp2")

set.seed(1234)
var_explain = c()
for (t in c('T1','T2','T3')){
  data_t = datac %>% filter(period==t)
  data_preterm = data_t %>% filter(group=='Preterm')
  data_term = data_t %>% filter(group=='Term')
  vdist1 = vegdist(data_preterm %>% select(contains('contig')), 'bray')
  vdist0 = vegdist(data_term %>% select(contains('contig')), 'bray')
  cat('Period:',t, '\n')
  # preterm
  rule = as.formula(paste0('vdist1~', str_flatten(cov_list,'+')))
  fit1 = adonis2(rule, data = data_preterm, by='margin', permutations = 999, parallel = 8)
  fit1 = data.frame(var_name = rownames(fit1), R2_preterm = fit1$R2, pv_preterm = fit1$`Pr(>F)`)
  fit1 = head(fit1, length(cov_list))
  # term
  rule = as.formula(paste0('vdist0~', str_flatten(cov_list,'+')))
  fit0 = adonis2(rule, data = data_term, by='margin', permutations = 999, parallel = 8)
  fit0 = data.frame(var_name = rownames(fit0), R2_term = fit0$R2, pv_term = fit0$`Pr(>F)`)
  fit0 = head(fit0, length(cov_list))
  
  rlt_tmp = fit1 %>% left_join(fit0) %>% mutate(period=t, .before = 1)
  var_explain = rbind(var_explain, rlt_tmp)
}
write.xlsx(var_explain, 'results/margin_variance_explain_virus_relab_bray_grouped.xlsx')

