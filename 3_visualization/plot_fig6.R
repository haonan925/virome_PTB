##############################################################################
# Visualization and statistical testing for Figure 6 and Figure S10
##############################################################################
library(dplyr)
library(stringr)
library(reshape2)
library(openxlsx)
library(ggplot2)
library(ggh4x)
library(patchwork)
source('help_func.R')

# figS10a Prediction performance of PTB ----------------------------------------------
p1 = plot_prediction_file_preterm(filename = 'results/predict_test/preterm_prediction_multiomics_cv_test.xlsx',
                                  title = NULL, metric = NULL)
p1 + theme(legend.position = 'none')
ggsave('graph/figS10a_preterm_prediction_cv_test.pdf', width = 5.2, height = 5)

# fig6a/b ROC curves and AUC for PTB prediction ------------------------------------
roc_data = read.xlsx('results/predict_test/preterm_prediction_multiomics_cv_roc.xlsx')
omic_level = c('Virome', 'Bacteriome', 'Metabolome',
               'Virome+Bacteriome', 'Virome+Metabolome', 'Bacteriome+Metabolome',
               'Virome+Bacteriome+Metabolome')
omic_label = c('V','B','M','V+B','V+M','B+M','V+B+M')
# add point (0,0)
roc_data = rbind(unique(roc_data %>% select(1:3)) %>% mutate(fpr = 0, mean_sens=0), roc_data)
roc_data$ft_type = factor(roc_data$ft_type, levels = omic_level, labels = omic_label)
type_col = c("#FF8882", "#839B97", "#4A7B9D","#9B6B6C","#6E7582","#B6A39E",'black')
col_period = c('T1'='#f5d89a','T2'='#9bd7c7','T3'='#bce0f7')
p1 = ggplot(roc_data, aes(x = fpr, y = mean_sens, color = ft_type))+
  facet_wrap2(~period, strip = strip_themed(background_x= elem_list_rect(fill = col_period)))+
  geom_line(linewidth = 0.4, alpha = 0.9)+
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey30") +
  scale_color_manual(values = type_col) +
  scale_x_continuous(limits = c(0,1))+
  scale_y_continuous(limits = c(0,1))+
  labs(x = "1 - Specificity", y = "Sensitivity", color = "Models")+
  coord_equal()+
  theme_bw()+
  theme(
    axis.title = element_text(size = 12, color = "black"), 
    axis.text = element_text(size = 9, color = "grey10"),
    panel.grid= element_line(linetype = 2, color = 'grey95'),
    legend.position = 'none', 
    legend.justification = c(1, 0),
    legend.text = element_text(size = 8),
    strip.text = element_text(size = 12),
    panel.spacing = unit(3, "mm")
  )
# heatmap
rlt_tab = read.xlsx('results/predict_test/preterm_prediction_multiomics_cv_test.xlsx')
best_auc = rlt_tab %>% 
  group_by(outcome, period, ft_type) %>% 
  mutate(best_k = find_best_auc(roc_auc, feature_count, eps=0.01)) %>% 
  filter(feature_count == best_k) %>% select(-best_k)
base_model = unique(rlt_tab %>% filter(feature_count==0) %>% select(-ft_type)) %>% mutate(ft_type = 'Baseline')
best_auc = bind_rows(base_model, best_auc)
best_auc$ft_type = factor(best_auc$ft_type, levels = c('Baseline', omic_level),
                          labels = c('Baseline', omic_label))
best_auc = best_auc %>% mutate(auc_label = sprintf('%.3f\n(%.3f)', roc_auc, roc_auc_sd))
p2 = ggplot(best_auc, aes(x = period, y = ft_type))+
  geom_tile(aes(fill=roc_auc), color = 'white')+
  geom_text(aes(label = auc_label, color = ifelse(roc_auc>0.85, 'white', 'black')), 
            show.legend = F, size = 3)+
  scale_color_manual(values = c('black', 'white'))+
  scale_x_discrete(expand = c(0,0))+
  scale_y_discrete(limits = rev(c('Baseline', omic_label)),
                   expand = c(0,0))+
  scale_fill_gradientn(
    colors = c("#F2F7FA", "#D4E4ED", "#AFC9D9", "#7DA8C3", "#4A7B9D", "#28506B", "#0E2F40"),
    limits = c(0.5, 1.0),
    breaks = seq(0.5, 1, 0.1),
    oob = scales::squish,
    name = "AUC (SD)",
    labels = scales::number_format(accuracy = 0.1)
  ) +
  theme_bw()+
  theme(axis.text.x = element_text(size = 12, color = 'black'),
        axis.text.y = element_text(size = 12, color = rev(c('grey',type_col))),
        axis.title = element_blank())
(p1 | p2) + plot_layout(widths = c(3, 0.55))
ggsave('graph/fig6ab_preterm_cv_roc_auc.pdf', width = 12.3, height = 3.9, device = cairo_pdf)

# fig6c Feature importance for PTB prediction -----------------------------
rlt_tab = read.xlsx('results/predict_test/preterm_prediction_multiomics_cv_test.xlsx')
best_auc = rlt_tab %>% 
  group_by(outcome, period, ft_type) %>% 
  mutate(best_k = find_best_auc(roc_auc, feature_count, eps=0.01)) %>%
  filter(feature_count == best_k) %>% select(-best_k) %>%
  filter(ft_type == 'Virome+Bacteriome+Metabolome')
imp_tab = read.xlsx('results/predict_test/preterm_prediction_multiomics_feature_imp.xlsx')
imp_tab = imp_tab %>% filter(ft_type == 'Virome+Bacteriome+Metabolome') %>% 
  inner_join(best_auc %>% select(period, ft_type, feature_count))

# add standard name
name_std = read.xlsx('data/prediction_feature_standard_name_preterm.xlsx')
cov_name = name_std %>% filter(source=='Covariates') %>% pull(ID)
omic_name = name_std %>% filter(source!='Covariates') %>% pull(ID)
pattern = str_flatten(paste0('^',cov_name), '|')
imp_tab = imp_tab %>% mutate(ft_name=ifelse(ft_name %in% omic_name,ft_name,str_extract(ft_name, pattern))) %>% 
  group_by(outcome,period,ft_type,sample_size,feature_count,ft_name) %>% 
  summarise(MeanDecreaseGini = sum(MeanDecreaseGini)) %>% 
  ungroup()
imp_tab = imp_tab %>% left_join(name_std, by = c('ft_name' = 'ID')) %>% 
  mutate(name = metab_std_name(genus_std_name(name)))

# sort by cumulative importance
imp_tab = imp_tab %>% 
  group_by(period) %>% 
  mutate(imp_value = MeanDecreaseGini / sum(MeanDecreaseGini)) %>% 
  ungroup()
imp_tab$source = factor(imp_tab$source, levels = c('Metabolome','Virome', 'Bacteriome', 'Covariates'))

col_period = c('T1'='#f5d89a','T2'='#9bd7c7','T3'='#bce0f7')
col_source = c("#4A7B9D","#FF8882", "#839B97",'grey80')
col_source2 = c("#447190", "#ff756e", "#78928e", "grey60")
ggplot(imp_tab, aes(x = imp_value, y = tidytext::reorder_within(name, imp_value, period), fill = source)) +
  facet_manual(~period, scales = "free_y", design = "A\nB\nC", 
               heights = c(8, 44, 9), strip.position = "left",
               strip = strip_themed(background_y = elem_list_rect(fill = col_period))) +
  geom_col(width = 0.79) +
  geom_text(aes(label = name, x = imp_value+0.005, color = source), 
            hjust = 0, size = 3.1)+
  scale_fill_manual(values = col_source, limits = c('Metabolome','Virome', 'Bacteriome', 'Covariates'),
                    labels = c('M','V','B','Covariates')) +
  scale_color_manual(values = col_source2, limits = c('Metabolome','Virome', 'Bacteriome', 'Covariates'),
                     labels = c('M','V','B','Covariates')) +
  tidytext::scale_y_reordered() +
  scale_x_continuous(expand = c(0, 0.004), limits = c(0, 0.51)) +
  labs(x = "Normalized importance")+
  guides(color = 'none')+
  theme_classic(base_line_size = 0.5) +
  theme(
    axis.title.y = element_blank(), axis.text.y = element_blank(),
    axis.ticks.y = element_blank(), axis.line.y = element_blank(),
    axis.title.x = element_text(size = 10, color = "black"),
    axis.text.x = element_text(size = 9, color = "black"),
    strip.text = element_text(size = 10.5, color = 'black'),
    strip.background = element_rect(color = 'transparent'),
    panel.spacing = unit(0.6, "mm"),
    legend.title = element_blank(),
    legend.position = c(1,0),
    legend.justification = c(1,0),
    legend.background = element_blank(),
    legend.key.size = unit(3,'mm'),
    legend.text = element_text(size = 8),
    plot.background = element_blank()
  )
ggsave('graph/fig6c_preterm_cv_ft_imp.pdf', width = 4, height = 8, device = cairo_pdf)


# figS10b Prediction performance of time-to-delivery (< 2w) ----------------------------------------------
p1 = plot_prediction_file(filename = 'results/predict_test/wk_to_delivery2_prediction_multiomics_cv_test.xlsx',
                          title = 'Internal', metric = 'roc_auc')
p2 = plot_prediction_file(filename = 'results/predict_test/wk_to_delivery2_prediction_multiomics_validation.xlsx',
                          title = 'External', metric = 'roc_auc')
(p1 / p2) & theme(legend.position = 'none')
ggsave('graph/figS10b_wk_to_delivery2_prediction.pdf', width = 2.7, height = 5.6)

# fig6d/e ROC curves and AUC for time-to-delivery (< 2w) prediction ------------------------------------
cv_data = read.xlsx('results/predict_test/wk_to_delivery2_prediction_multiomics_cv_roc.xlsx')
val_data = read.xlsx('results/predict_test/wk_to_delivery2_prediction_multiomics_val_roc.xlsx')
roc_data = bind_rows(cv_data %>% mutate(data_source = 'Internal') %>% rename(sens=mean_sens),
                     val_data %>% mutate(data_source = 'External') %>% select(-spec)) %>% 
  filter(ft_type != 'Baseline')
omic_level = c('Virome', 'Bacteriome', 'Metabolome',
               'Virome+Bacteriome', 'Virome+Metabolome', 'Bacteriome+Metabolome',
               'Virome+Bacteriome+Metabolome')
omic_label = c('V','B','M','V+B','V+M','B+M','V+B+M')
# add point (0,0)
roc_data = rbind(unique(roc_data %>% select(1,2,5)) %>% mutate(fpr = 0, sens=0), roc_data)
roc_data$ft_type = factor(roc_data$ft_type, levels = omic_level, labels = omic_label)
roc_data$data_source = factor(roc_data$data_source, levels = c('Internal','External'))
type_col = c("#FF8882", "#839B97", "#4A7B9D","#9B6B6C","#6E7582","#B6A39E",'black')
col_source = c('Repeated CV'='#e66236','External'='#65599f')
p1 = ggplot(roc_data, aes(x = fpr, y = sens, color = ft_type))+
  facet_wrap2(~data_source, ncol = 1, 
              strip = strip_themed(background_x= elem_list_rect(fill = col_source)))+
  geom_line(linewidth = 0.4, alpha = 0.9)+
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey30") +
  scale_color_manual(values = type_col) +
  scale_x_continuous(limits = c(0,1))+
  scale_y_continuous(limits = c(0,1))+
  labs(x = "1 - Specificity", y = "Sensitivity", color = "Models")+
  theme_bw()+
  theme(
    axis.title = element_text(size = 12, color = "black"), 
    axis.text = element_text(size = 9, color = "grey10"),
    panel.grid= element_line(linetype = 2, color = 'grey95'),
    legend.position = 'none', 
    strip.text = element_text(size = 12, color = 'white'),
    panel.spacing = unit(2, "mm")
  )

# heatmap
rlt_tab = read.xlsx('results/predict_test/wk_to_delivery2_prediction_multiomics_cv_test.xlsx')
val_tab = read.xlsx('results/predict_test/wk_to_delivery2_prediction_multiomics_validation.xlsx')
val_tab = val_tab %>% mutate(roc_auc = as.numeric(roc_auc))
val_tab = val_tab %>% select(1,2,4,5) %>% rename(roc_auc2 = roc_auc)
best_auc = rlt_tab %>% 
  left_join(val_tab) %>% 
  group_by(outcome, ft_type) %>% 
  mutate(best_k = find_best_auc2(roc_auc, roc_auc2, feature_count, eps=0.01)) %>% 
  filter(feature_count == best_k) %>% select(-best_k)
# add baseline
base_in = unique(rlt_tab %>% filter(feature_count==0) %>% select(-ft_type)) %>% mutate(ft_type = 'Baseline')
base_ex = unique(val_tab %>% filter(feature_count==0) %>% select(-ft_type)) %>% mutate(ft_type = 'Baseline')
best_auc = bind_rows(base_in %>% left_join(base_ex), best_auc)
# add validation bootstrap SD
val_sd = read.xlsx('results/predict_test/wk_to_delivery2_prediction_multiomics_val_auc_sd.xlsx')
val_sd = val_sd %>% rename(feature_count = ft_count) %>% 
  left_join(bind_rows(base_ex, val_tab)) %>% 
  rename(roc_auc = roc_auc2) %>% 
  mutate(data_source = 'External')

best_auc = bind_rows(best_auc %>% mutate(data_source = 'Internal'), val_sd)
best_auc$ft_type = factor(best_auc$ft_type, levels = c('Baseline', omic_level), labels = c('Baseline', omic_label))
best_auc$data_source = factor(best_auc$data_source, levels = c('Internal','External'))
best_auc = best_auc %>% mutate(auc_label = sprintf('%.3f\n(%.3f)', roc_auc, roc_auc_sd))
p2 = ggplot(best_auc, aes(x = data_source, y = ft_type))+
  geom_tile(aes(fill=roc_auc), color = 'white')+
  geom_text(aes(label = auc_label, color = ifelse(roc_auc>0.85, 'white', 'black')), 
            show.legend = F, size = 3)+
  scale_color_manual(values = c('black', 'white'))+
  scale_x_discrete(expand = c(0,0), limits = c('External','Internal'))+
  scale_y_discrete(limits = c('Baseline',omic_label), expand = c(0,0))+
  scale_fill_gradientn(
    colors = c("#F2F7FA", "#D4E4ED", "#AFC9D9", "#7DA8C3", "#4A7B9D", "#28506B", "#0E2F40"),
    limits = c(0.5, 1.0),
    breaks = seq(0.5, 1, 0.1),
    oob = scales::squish,
    name = "AUC (SD)",
    labels = scales::number_format(accuracy = 0.1)
  ) +
  coord_flip()+
  theme_bw()+
  theme(axis.text.x = element_text(size = 12, color = c('grey',type_col), angle = 40, vjust = 1, hjust = 1),
        axis.text.y = element_text(size = 12, color = 'black'),
        axis.title = element_blank())
(p1 / p2) + plot_layout(heights = c(3,0.5))&
  theme(legend.position = 'none',
        plot.background = element_blank())
ggsave('graph/fig6de_wk_to_delivery2_cv_roc_auc.pdf', width = 4.6, height = 9.2, device = cairo_pdf)

# fig6f Feature importance for time-to-delivery (< 2w) prediction ------------------------------------
# preterm core features
# metab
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
blist = union(c('g10', 'g94', 'g70', 'g129','g9'), bdiff %>% filter(pv_FDR<0.05) %>% pull(exposure))
ptb_ft = c(mlist, vlist, blist)

rlt_tab = read.xlsx('results/predict_test/wk_to_delivery2_prediction_multiomics_cv_test.xlsx')
val_tab = read.xlsx('results/predict_test/wk_to_delivery2_prediction_multiomics_validation.xlsx')
val_tab = val_tab %>% select(1,2,4,5) %>% rename(roc_auc2 = roc_auc)
best_auc = rlt_tab %>% 
  left_join(val_tab) %>% 
  group_by(outcome, ft_type) %>%
  mutate(best_k = find_best_auc2(roc_auc, as.numeric(roc_auc2), feature_count, eps=0.01)) %>%
  filter(feature_count == best_k) %>% select(-best_k) %>%
  filter(ft_type == 'Virome+Bacteriome+Metabolome')
imp_tab = read.xlsx('results/predict_test/wk_to_delivery2_prediction_multiomics_feature_imp.xlsx')
imp_tab = imp_tab %>% filter(ft_type == 'Virome+Bacteriome+Metabolome') %>% 
  inner_join(best_auc %>% select(ft_type, feature_count)) %>%
  mutate(core = as.numeric(ft_name %in% ptb_ft))

# add standard name
name_std = read.xlsx('data/prediction_feature_standard_name.xlsx')
cov_name = name_std %>% filter(source=='Covariates') %>% pull(ID)
omic_name = name_std %>% filter(source!='Covariates') %>% pull(ID)
pattern = str_flatten(paste0('^',cov_name), '|')
imp_tab = imp_tab %>% mutate(ft_name=ifelse(ft_name %in% omic_name,ft_name,str_extract(ft_name, pattern))) %>% 
  group_by(outcome,ft_type,sample_size,feature_count,ft_name, core) %>% 
  summarise(MeanDecreaseGini = sum(MeanDecreaseGini)) %>% 
  ungroup()
imp_tab = imp_tab %>% left_join(name_std, by = c('ft_name' = 'ID')) %>% 
  mutate(name = metab_std_name(genus_std_name(name))) %>% 
  mutate(imp_value = MeanDecreaseGini / sum(MeanDecreaseGini))

# Fisher's exact P
total_count = sum(name_std$source!='Covariates') # total 2510 -> 49
ptb_count = length(intersect(ptb_ft, name_std$ID)) # ptb 212 -> 13
mtx = matrix(c(13, 212-13, 49-13, 2510-49-13-212), nrow=2)
test = fisher.test(mtx)
sprintf("Fisher's~exact~italic(P) == '%.2e'", test$p.value)

# plotting
ft_order = imp_tab %>% arrange(imp_value) %>% pull(name) %>% unique()
imp_tab$name = factor(imp_tab$name, levels = ft_order)
imp_tab$source = factor(imp_tab$source, levels = c('Metabolome','Virome', 'Bacteriome','Covariates'))
col_source = c("#4A7B9D","#FF8882", "#839B97",'grey80')
col_source2 = c("#447190", "#ff756e", "#78928e", "grey60")
ggplot(imp_tab, aes(x = imp_value, y = name))+
  geom_col(aes(fill = source), width = 0.79, alpha = 0.8, show.legend = F)+
  geom_text(aes(label = name, x = imp_value+0.0005, color = source), hjust = 0, size = 3.2)+
  geom_text(data = imp_tab %>% filter(core==1), aes(label = '*', x = imp_value-0.00015), 
            hjust = 1, size = 4, color='black', vjust = 0.69)+
  annotate('text', x = 0.049, y = 4, hjust = 1, size = 3.2, parse = TRUE,
           label = sprintf('Odds~ratio == %.2f', test$estimate))+
  annotate('text', x = 0.049, y = 3, hjust = 1, size = 3.2, parse = TRUE, 
           label = sprintf("\"Fisher's exact\" ~ italic(P) == '%.2e'", test$p.value))+
  scale_fill_manual(values = col_source, limits = c('Metabolome','Virome', 'Bacteriome', 'Covariates')) +
  scale_color_manual(values = col_source2, limits = c('Metabolome','Virome', 'Bacteriome', 'Covariates')) +
  scale_x_continuous(expand = c(0,0.0003), limits = c(0, 0.049))+
  labs(x = "Normalized importance") +
  theme_classic()+
  theme(
    axis.title.y = element_blank(), axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.title.x = element_text(size = 11, color = "black"),
    axis.text.x = element_text(size = 9, color = "black"),
    legend.position = 'none',
    plot.background = element_blank()
  )
ggsave('graph/fig6f_wk_to_delivery2_cv_ft_imp.pdf', width = 3.7, height = 8.9, device = cairo_pdf)

# figS10c Prediction performance of gestational week ----------------------------------------------
p1 = plot_prediction_file(filename = 'results/predict_test/wk_prediction_multiomics_cv_test.xlsx',
                          title = 'Internal', metric = NULL, free_y = T)
p2 = plot_prediction_file(filename = 'results/predict_test/wk_prediction_multiomics_validation.xlsx',
                          title = 'External', metric = NULL, free_y = T)
(p1 / p2) + plot_layout(guides = 'collect')
ggsave('graph/figS10c_wk_prediction.pdf', width = 8.2, height = 5)

