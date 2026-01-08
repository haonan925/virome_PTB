##############################################################################
# Visualization and statistical testing for Figure 6 and Figure S6
##############################################################################
library(dplyr)
library(stringr)
library(reshape2)
library(openxlsx)
library(ggplot2)
library(ggh4x)
library(patchwork)
source('help_func.R')

# figS6a Prediction performance of PTB ----------------------------------------------
p1 = plot_prediction_file_preterm(filename = 'results/predict_test/metab_0.05/preterm_prediction_multiomics_cv_test.xlsx',
                           title = NULL, metric = NULL)
p1 + theme(legend.position = 'none')
ggsave('graph/figS6a_preterm_prediction_cv_test.pdf', width = 5.2, height = 5)

# fig6a/b ROC curves and AUC for PTB prediction ------------------------------------
roc_data = read.xlsx('results/predict_test/metab_0.05/preterm_prediction_multiomics_cv_roc.xlsx')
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
rlt_tab = read.xlsx('results/predict_test/metab_0.05/preterm_prediction_multiomics_cv_test.xlsx')
best_auc = rlt_tab %>% 
  group_by(outcome, period, ft_type) %>% 
  mutate(best_k = find_best_auc(roc_auc, feature_count, eps=0.02)) %>% 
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
ggsave('graph/fig6a_preterm_cv_roc_auc.pdf', width = 12.3, height = 4, device = cairo_pdf())

# fig6c Feature importance for PTB prediction -----------------------------
rlt_tab = read.xlsx('results/predict_test/metab_0.05/preterm_prediction_multiomics_cv_test.xlsx')
best_auc = rlt_tab %>% 
  group_by(outcome, period, ft_type) %>% 
  mutate(best_k = find_best_auc(roc_auc, feature_count, eps=0.02)) %>% 
  filter(feature_count == best_k) %>% select(-best_k) %>% 
  filter(ft_type == 'Virome+Bacteriome+Metabolome')
imp_tab = read.xlsx('results/predict_test/metab_0.05/preterm_prediction_multiomics_feature_imp.xlsx')
imp_tab = imp_tab %>% filter(ft_type == 'Virome+Bacteriome+Metabolome') %>% 
  inner_join(best_auc %>% select(period, ft_type, feature_count))

# add standard name
name_std = read.xlsx('data/prediction_feature_standard_name.xlsx')
imp_tab = imp_tab %>% left_join(name_std, by = c('ft_name' = 'ID')) %>% 
  mutate(name = metab_std_name(genus_std_name(name)))

# sort by cumulative importance # top 20
imp_tab = imp_tab %>% 
  group_by(period) %>% 
  mutate(imp_value = MeanDecreaseGini / sum(MeanDecreaseGini)) %>% ungroup() %>% 
  group_by(ft_name) %>% 
  mutate(imp_sum = sum(imp_value)) %>% ungroup()
ft_order = imp_tab %>% arrange(desc(imp_sum)) %>% pull(name) %>% unique()
imp_tab$name = factor(imp_tab$name, levels = ft_order)
imp_tab$source = factor(imp_tab$source, levels = c('Metabolome','Virome', 'Bacteriome', 'Covariates'))

col_period = c('T1'='#f5d89a','T2'='#9bd7c7','T3'='#bce0f7')
col_source = c("#4A7B9D","#FF8882", "#839B97",'grey')
ggplot(imp_tab, aes(x = name, y = imp_value, fill = period))+
  facet_manual(~source, scales = "free_x", design = "ABCD", widths = c(28,14,11,5),
               strip = strip_themed(background_x = elem_list_rect(fill = col_source)))+
  geom_col(position = position_stack(), width = 0.79)+
  scale_fill_manual(values=col_period)+
  scale_y_continuous(expand = c(0,0), limits = c(0, 0.49))+
  labs(y = "Normalized importance", fill = 'Period') +
  theme_bw()+
  theme(
    axis.title.x = element_blank(),
    axis.title.y = element_text(size = 10.2, color = "black"),
    axis.text.x = element_text(size = 10, color = "black", angle = -40,
                               vjust = 1, hjust = 0), 
    axis.text.y = element_text(size = 9.8, color = "grey10", 
                               vjust = 0.5, hjust = 0.5, angle = 0),
    axis.ticks.length = unit(1.5, 'mm'), 
    panel.grid = element_blank(),
    strip.text = element_text(size = 12, color = 'white'),
    strip.placement = 'inside',
    panel.spacing = unit(2, "mm"),
    legend.position = 'right',
    legend.background = element_rect(fill = 'transparent'),
    legend.text = element_text(size=10),
    plot.margin = margin(1,8,1,1, 'mm')
  )
ggsave('graph/fig6b_preterm_cv_ft_imp.pdf', width = 12.5, height = 3.6, device = cairo_pdf)


# figS6b Prediction performance of time-to-delivery (< 2w) ----------------------------------------------
p1 = plot_prediction_file(filename = 'results/predict_test/metab_0.05/wk_to_delivery2_prediction_multiomics_cv_test.xlsx',
                     title = 'Internal', metric = 'roc_auc')
p2 = plot_prediction_file(filename = 'results/predict_test/metab_0.05/wk_to_delivery2_prediction_multiomics_validation.xlsx',
                     title = 'External', metric = 'roc_auc')
(p1 / p2) & theme(legend.position = 'none')
ggsave('graph/figS6b_wk_to_delivery2_prediction.pdf', width = 2.7, height = 5.6)

# fig6d/e ROC curves and AUC for time-to-delivery (< 2w) prediction ------------------------------------
cv_data = read.xlsx('results/predict_test/metab_0.05/wk_to_delivery2_prediction_multiomics_cv_roc.xlsx')
val_data = read.xlsx('results/predict_test/metab_0.05/wk_to_delivery2_prediction_multiomics_val_roc.xlsx')
roc_data = bind_rows(cv_data %>% mutate(data_source = 'Internal') %>% rename(sens=mean_sens),
                 val_data %>% mutate(data_source = 'External') %>% select(-spec))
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
  facet_wrap2(~data_source, strip = strip_themed(background_x= elem_list_rect(fill = col_source)))+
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
    strip.text = element_text(size = 12, color = 'white'),
    panel.spacing = unit(3, "mm")
  )
p1
# heatmap
rlt_tab = read.xlsx('results/predict_test/metab_0.05/wk_to_delivery2_prediction_multiomics_cv_test.xlsx')
val_tab = read.xlsx('results/predict_test/metab_0.05/wk_to_delivery2_prediction_multiomics_validation.xlsx')
val_tab = val_tab %>% mutate(roc_auc = as.numeric(roc_auc))
val_sd = read.xlsx('results/predict_test/metab_0.05/wk_to_delivery2_prediction_multiomics_val_auc_sd.xlsx')
val_sd = val_sd %>% rename(feature_count = ft_count) %>% 
  left_join(val_tab) %>% mutate(data_source = 'External')
val_tab = val_tab %>% select(1,2,4,5) %>% rename(roc_auc2 = roc_auc)
best_auc = rlt_tab %>% 
  left_join(val_tab) %>% 
  group_by(outcome, ft_type) %>% 
  mutate(best_k = find_best_auc2(roc_auc, roc_auc2, feature_count, eps=0.02)) %>% 
  filter(feature_count == best_k) %>% select(-best_k)
best_auc = bind_rows(best_auc %>% mutate(data_source = 'Internal'), val_sd)
best_auc$ft_type = factor(best_auc$ft_type, levels = omic_level, labels = omic_label)
best_auc$data_source = factor(best_auc$data_source, levels = c('Internal','External'))
best_auc = best_auc %>% mutate(auc_label = sprintf('%.3f\n(%.3f)', roc_auc, roc_auc_sd))
p2 = ggplot(best_auc, aes(x = data_source, y = ft_type))+
  geom_tile(aes(fill=roc_auc), color = 'white')+
  geom_text(aes(label = auc_label, color = ifelse(roc_auc>0.85, 'white', 'black')), 
            show.legend = F, size = 3)+
  scale_color_manual(values = c('black', 'white'))+
  scale_x_discrete(expand = c(0,0))+
  scale_y_discrete(limits = rev(omic_label),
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
  theme(axis.text.x = element_text(size = 12, color = 'black', angle = -40, vjust = 1, hjust = 0),
        axis.text.y = element_text(size = 12, color = rev(c('grey',type_col))),
        axis.title = element_blank())
(p1 | p2) + plot_layout(widths = c(3, 0.55))
ggsave('graph/fig6c_wk_to_delivery2_cv_roc_auc.pdf', width = 8.6, height = 4, device = cairo_pdf)

# fig6f Feature importance for time-to-delivery (< 2w) prediction ------------------------------------
rlt_tab = read.xlsx('results/predict_test/metab_0.05/wk_to_delivery2_prediction_multiomics_cv_test.xlsx')
val_tab = read.xlsx('results/predict_test/metab_0.05/wk_to_delivery2_prediction_multiomics_validation.xlsx')
val_tab = val_tab %>% select(1,2,4,5) %>% rename(roc_auc2 = roc_auc)
best_auc = rlt_tab %>% 
  left_join(val_tab) %>% 
  group_by(outcome, ft_type) %>% 
  mutate(best_k = find_best_auc2(roc_auc, as.numeric(roc_auc2), feature_count, eps=0.02)) %>% 
  filter(feature_count == best_k) %>% select(-best_k) %>% 
  filter(ft_type == 'Virome+Bacteriome+Metabolome')
imp_tab = read.xlsx('results/predict_test/metab_0.05/wk_to_delivery2_prediction_multiomics_feature_imp.xlsx')
imp_tab = imp_tab %>% filter(ft_type == 'Virome+Bacteriome+Metabolome') %>% 
  inner_join(best_auc %>% select(ft_type, feature_count))
# add standard name
name_std = read.xlsx('data/prediction_feature_standard_name.xlsx')
imp_tab = imp_tab %>% left_join(name_std, by = c('ft_name' = 'ID')) %>% 
  mutate(name = metab_std_name(genus_std_name(name)))
# sort by importance
imp_tab = imp_tab %>% 
  mutate(imp_value = MeanDecreaseGini / sum(MeanDecreaseGini))
ft_order = imp_tab %>% arrange(imp_value) %>% pull(name) %>% unique()
imp_tab$name = factor(imp_tab$name, levels = ft_order)
imp_tab$source = factor(imp_tab$source, levels = c('Metabolome','Virome', 'Bacteriome'))

col_source = c("#4A7B9D","#FF8882", "#839B97")
ggplot(imp_tab, aes(x = name, y = imp_value))+
  facet_grid2(source~., scales = 'free', space = 'free',
              strip = strip_themed(background_y = elem_list_rect(fill = col_source)))+
  geom_col(aes(fill = source), width = 0.79, alpha = 0.8, show.legend = F)+
  coord_flip()+
  scale_fill_manual(values = col_source)+
  scale_y_continuous(expand = c(0,0), limits = c(0, 0.049), breaks = seq(0,0.04,0.02))+
  labs(y = "Normalized importance") +
  theme_classic()+
  theme(
    panel.spacing = unit(0, "mm"),
    axis.title.y = element_blank(),
    axis.title.x = element_text(size = 12, color = "black"),
    axis.text.y = element_text(size = 10.8, color = "black"), 
    axis.text.x = element_text(size = 10, color = "grey10"),
    axis.ticks.length = unit(1.5, 'mm'), 
    panel.grid = element_blank(),
    strip.background = element_rect(color = 'transparent'),
    strip.text = element_text(size = 12, color = 'white')
  )
ggsave('graph/fig6d_wk_to_delivery2_cv_ft_imp.pdf', width = 4.8, height = 5.4, device = cairo_pdf)

# figS6c Prediction performance of gestational week ----------------------------------------------
p1 = plot_prediction_file(filename = 'results/predict_test/metab_0.05/wk_prediction_multiomics_cv_test.xlsx',
                          title = 'Internal', metric = NULL, free_y = T)
p2 = plot_prediction_file(filename = 'results/predict_test/metab_0.05/wk_prediction_multiomics_validation.xlsx',
                          title = 'External', metric = NULL, free_y = T)
(p1 / p2) + plot_layout(guides = 'collect')
ggsave('graph/figS6c_wk_prediction.pdf', width = 8.2, height = 5)
