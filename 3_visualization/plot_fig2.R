##############################################################################
# Visualization and statistical testing for Figure 2, Figure S2 and Figure S3
##############################################################################
library(dplyr)
library(data.table)
library(stringr)
library(reshape2)
library(openxlsx)
library(ggplot2)
library(ggsignif)
library(patchwork)
library(vegan)
library(ggh4x)
library(patchwork)
source('help_func.R')
select = dplyr::select

# fig2a VLP quantification ---------------------------------
library(lme4); library(lmerTest); library(pbkrtest)
df0 = fread('data/exp/VLP_number.txt')
df = df0 %>% mutate(number = log10(number))
wilcox.test(number~group, data = df %>% filter(time=='T1'))
wilcox.test(number~group, data = df %>% filter(time=='T2'))
wilcox.test(number~group, data = df %>% filter(time=='T3'))

fit0 = lmer(number~(1|sample)+group+time, data = df, REML = F)
fit1 = lmer(number~(1|sample)+group*time, data = df, REML = F)
anova(fit0, fit1, type=2, ddf="Kenward-Roger") # 0.1116

df_trend = df %>% mutate(period = as.numeric(str_remove(time, 'T')))
fit = lmer(number~(1|sample)+period, data = df_trend %>% filter(group=='Preterm'), REML = F)
summary(fit) # 0.723
fit = lmer(number~(1|sample)+period, data = df_trend %>% filter(group=='Term'), REML = F)
summary(fit) # 0.0211

col_group = colorspace::lighten(c('#7eabcb','#f591b6'), amount = 0.05)
ggplot(df, aes(x=time, y=number, fill = group))+
  geom_jitter(aes(color = group), size=0.6, alpha=1,
              position = position_jitterdodge(dodge.width = 0.7, jitter.width = 0.2))+
  geom_boxplot(size=0.35, alpha=0.6, outlier.shape = NA,
               position = position_dodge(0.7), width = 0.55)+
  scale_fill_manual(values = col_group)+
  scale_color_manual(values = col_group)+
  scale_y_continuous(breaks = seq(6.5, 8.5, 0.5), limits = c(6.4,8.8), expand = c(0,0))+
  geom_signif(xmin = c(0.825, 1.825, 2.825), xmax = c(1.175, 2.175, 3.175),
              y_position = rep(8.6, 3), annotations = c("*", "NS", "NS"),
              tip_length=0.015, size=0.35, textsize = 3.3)+
  labs(y=expression("Fecal VLP count ("*log[10]*", "*g^{-1}*")"),
       x="")+
  theme_classic(base_line_size = 0.5)+
  theme(axis.title.x = element_blank(),
        axis.title.y = element_text(size = 12, color = "black", vjust = 1.9),
        axis.text.x = element_text(size = 12, color = "black"), 
        axis.text.y = element_text(size = 10, color = "black", vjust = 0.5),
        axis.ticks.length = unit(1.5, 'mm'), 
        legend.title = element_blank(),
        legend.direction = 'horizontal',
        legend.position = 'top')
ggsave('graph/fig2a_VLP_boxplot.pdf', width = 3, height = 2.9)

# fig2b/S2a Alpha diversity ----------------------------------------
library(lme4); library(lmerTest); library(pbkrtest)
df = readRDS('data/id_cov_long.rds')
# Shannon index
df$shanno_virus = RNOmni::RankNorm(df$shanno_virus, k = 3/8)
fit0 = lmer(shanno_virus~(1|id)+group+period+age+BMI_prep+smk+drk+no_inflam_prep, 
            data = df, REML = F)
fit1 = lmer(shanno_virus~(1|id)+group*period+age+BMI_prep+smk+drk+no_inflam_prep, 
                    data = df, REML = F)
anova(fit0, fit1, type=2, ddf="Kenward-Roger") #INT 0.6012

df_trend = df %>% mutate(period = as.numeric(str_remove(period, 'T')))
fit = lmer(shanno_virus~(1|id)+period+age+BMI_prep+smk+drk+no_inflam_prep, 
           data = df_trend %>% filter(group=='Preterm'), REML = F)
summary(fit) # INT 0.668
fit = lmer(shanno_virus~(1|id)+period+age+BMI_prep+smk+drk+no_inflam_prep, 
           data = df_trend %>% filter(group=='Term'), REML = F)
summary(fit) #INT 0.517

df_T2 = df; df_T2$period = relevel(factor(df_T2$period), ref='T2')
fit = lmer(shanno_virus~(1|id)+period+age+BMI_prep+smk+drk+no_inflam_prep, 
           data = df_T2 %>% filter(group=='Preterm'), REML = F)
summary(fit) #INT T1T2 0.5874, T1T3 0.6681, T2T3 0.9092
fit = lmer(shanno_virus~(1|id)+period+age+BMI_prep+smk+drk+no_inflam_prep, 
           data = df_T2 %>% filter(group=='Term'), REML = F)
summary(fit) #INT T1T2 0.33075, T1T3 0.0865, T2T3 0.223

# *<0.05, **<0.01
col_group = colorspace::lighten(c('#7eabcb','#f591b6'), amount = 0.3)
col_period = shades::saturation(c('T1'='#f5d89a','T2'='#9bd7c7','T3'='#bce0f7'), 0.52)
ggplot(df, aes(x=group, y=shanno_virus, fill = period, color=period))+
  geom_boxplot(position = position_dodge(width=0.7), width=0.55, alpha=0.2, 
               outlier.shape = NA)+
  geom_signif(xmin = c(0.767, 1, 0.767, 1.767, 2, 1.767),
              xmax = c(1, 1.233, 1.233, 2, 2.233, 2.233),
              y_position = c(2.7, 2.9, 3.5, 2.7, 2.9, 3.4),
              annotations = c("NS", "NS", "NS", "NS", "NS", "NS"),
              tip_length=0.008, size=0.35, textsize = 2.65, color='black')+
  annotate('text', x = 1, y = 4.3, size = 3.35,
           label=expression(paste(italic('P'),'-trend=0.668')))+
  annotate('text', x = 2, y = 4.3, size = 3.35,
           label=expression(paste(italic('P'),'-trend=0.517')))+
  annotate('text', x = 1.5, y = 5, size = 3.35,
           label=expression(paste(italic('P'),'-interaction=0.601')))+
  scale_fill_manual(values=col_period)+
  scale_color_manual(values=col_period)+
  scale_y_continuous(breaks = seq(-2, 4, 2))+
  labs(y = 'Shanno index (rank normalized)')+
  theme_classic(base_line_size = 0.5)+
  theme(axis.title.x = element_blank(),
        axis.title.y = element_text(size = 11, color = "black", vjust = 1.9),
        axis.text.x = element_text(size = 11, color = "black"), 
        axis.text.y = element_text(size = 10, color = "black", vjust = 0.5),
        axis.ticks.length = unit(1.5, 'mm'), 
        legend.title = element_blank(),
        legend.direction = 'horizontal',
        legend.position = 'none')
ggsave('graph/figS2a_contig_shanno_boxplot.pdf', width = 3, height = 2.5)

# richness
df$richness_virus = RNOmni::RankNorm(df$richness_virus, k = 3/8)
fit0 = lmer(richness_virus~(1|id)+group+period+age+BMI_prep+smk+drk+no_inflam_prep, 
            data = df, REML = F)
fit1 = lmer(richness_virus~(1|id)+group*period+age+BMI_prep+smk+drk+no_inflam_prep, 
            data = df, REML = F)
anova(fit0, fit1, type=2, ddf="Kenward-Roger") #INT 0.05799

df_trend = df %>% mutate(period = as.numeric(str_remove(period, 'T')))
fit = lmer(richness_virus~(1|id)+period+age+BMI_prep+smk+drk+no_inflam_prep, 
            data = df_trend %>% filter(group=='Preterm'), REML = F)
summary(fit) # INT 0.0303
fit = lmer(richness_virus~(1|id)+period+age+BMI_prep+smk+drk+no_inflam_prep, 
           data = df_trend %>% filter(group=='Term'), REML = F)
summary(fit) # INT 0.0975

df_T2 = df; df_T2$period = relevel(factor(df_T2$period), ref='T2')
fit = lmer(richness_virus~(1|id)+period+age+BMI_prep+smk+drk+no_inflam_prep, 
           data = df %>% filter(group=='Preterm'), REML = F)
summary(fit) # INT T1T2 0.0327, T1T3 0.0292, T2T3 0.9626
fit = lmer(richness_virus~(1|id)+period+age+BMI_prep+smk+drk+no_inflam_prep, 
           data = df %>% filter(group=='Term'), REML = F)
summary(fit) # INT T1T2 0.3230, T1T3 0.0903, T2T3 0.00806

# *<0.05, **<0.01
col_group = colorspace::lighten(c('#7eabcb','#f591b6'), amount = 0.3)
col_period = shades::saturation(c('T1'='#f5d89a','T2'='#9bd7c7','T3'='#bce0f7'), 0.52)
ggplot(df, aes(x=group, y=richness_virus, fill = period, color=period))+
  geom_boxplot(position = position_dodge(width=0.7), width=0.55, alpha=0.2, 
               outlier.shape = NA)+
  geom_signif(xmin = c(0.767, 1, 0.767, 1.767, 2, 1.767),
              xmax = c(1, 1.233, 1.233, 2, 2.233, 2.233),
              y_position = c(2.7, 2.9, 3.5, 2.7, 2.9, 3.4),
              annotations = c("*", "NS", "*", "NS", "**", "NS"),
              tip_length=0.008, size=0.35, textsize = 2.65, color='black')+
  annotate('text', x = 1, y = 4.3, size = 3.35,
           label=expression(paste(italic('P'),'-trend=0.030')))+
  annotate('text', x = 2, y = 4.3, size = 3.35,
           label=expression(paste(italic('P'),'-trend=0.095')))+
  annotate('text', x = 1.5, y = 5, size = 3.35,
           label=expression(paste(italic('P'),'-interaction=0.058')))+
  scale_fill_manual(values=col_period)+
  scale_color_manual(values=col_period)+
  scale_y_continuous(breaks = seq(-2, 4, 2))+
  labs(y = 'Richness (rank normalized)')+
  theme_classic(base_line_size = 0.5)+
  theme(axis.title.x = element_blank(),
        axis.title.y = element_text(size = 11, color = "black", vjust = 1.9),
        axis.text.x = element_text(size = 11, color = "black"), 
        axis.text.y = element_text(size = 10, color = "black", vjust = 0.5),
        axis.ticks.length = unit(1.5, 'mm'), 
        legend.title = element_blank(),
        legend.direction = 'horizontal',
        legend.position = 'none')
ggsave('graph/fig2b_contig_richness_boxplot.pdf', width = 3, height = 2.5)

# fig2c Temporal Bray-Curtis dissimilarity -------------------------------------
vdata = readRDS('data/virome_relab.rds')
# distance distributions by group and period
df = c()
for (t in c('T1','T2','T3')){
  for (g in c('Preterm', 'Term')){
    vdata_tmp = vdata %>% filter(group==g & period==t)
    vdist = vegdist(vdata_tmp %>% select(contains('contig')), 'bray')
    vdist = as.matrix(vdist)
    df = rbind(df, data.frame(period=t, group=g, dist=vdist[lower.tri(vdist)]))
  }
}
# statistical testing # T1<0.01 T2/T3<0.001
df %>% group_by(period) %>% 
  do(test = wilcox.test(.$dist~.$group)) %>% 
  pull(test)

# get median and bootstrap 95% CI
library(boot)
set.seed(1111)
df_med = df %>% group_by(period, group) %>% 
  do(med_boot = boot.ci(boot(.$dist, median_func, R = 10000), type='perc')) %>% 
  mutate(med = med_boot$t0,
         med_lci = med_boot$percent[4],
         med_uci = med_boot$percent[5])

# plotting
col_group = colorspace::lighten(c('#7eabcb','#f591b6'), amount = 0.1)
ggplot(df_med, aes(x=period, fill=group, group=group))+
  geom_ribbon(aes(ymin=med_lci, ymax=med_uci), alpha=0.15)+
  geom_line(aes(y=med, color=group))+
  geom_point(aes(y=med, color=group, shape=group), size=1.2)+
  scale_x_discrete(expand = c(0,0.2))+
  scale_y_continuous(limits = c(0.885, 0.98))+
  scale_color_manual(values = col_group)+
  scale_fill_manual(values = col_group)+
  scale_shape_manual(values = c(16,15))+
  annotate('text', x='T1', y=0.98, label='**')+
  annotate('text', x='T2', y=0.98, label='***')+
  annotate('text', x='T3', y=0.98, label='***')+
  labs(y = 'Bray-Curtis dissimilarity')+
  theme_classic(base_line_size = 0.5)+
  theme(axis.title.x = element_blank(),
        axis.title.y = element_text(size = 10, color = "black", 
                                    vjust = 1.9, hjust = 0.5, angle = 90),
        axis.text.x = element_text(size = 10, color = "black"), 
        axis.text.y = element_text(size = 9, color = "grey10", 
                                   vjust = 0.5, hjust = 0.5, angle = 0),
        axis.ticks.length = unit(1.5, 'mm'),
        legend.title = element_blank(), legend.key.size = unit(4,'mm'),
        legend.position = 'top', legend.direction = 'horizontal')
ggsave('graph/fig2c_time_trend_braydist.pdf', width = 2.6, height = 2.9)

# fig2d UMAP of viral community composition -------------------------------------
library(umap)
vdata = readRDS('data/virome_relab.rds')
bray_dist = vegdist(vdata %>% select(contains('contig')), 'bray')
set.seed(9999)
obj = umap(d=as.matrix(bray_dist), input='dist', method='naive', min_dist=0.01, n_epochs=500)
# statistical testing
period_test = adonis2(bray_dist~period, data=vdata, permutations = 999, parallel = 8)
R2_time = period_test$R2[1]
pv_time = period_test$`Pr(>F)`[1]
group_test = adonis2(bray_dist~group, data=vdata, permutations = 999, parallel = 8)
R2_group = group_test$R2[1]
pv_group = group_test$`Pr(>F)`[1]
sprintf('Adonis R2 for period = %.3f, P = %.3f', R2_time, pv_time)
sprintf('Adonis R2 for preterm = %.3f, P = %.3f', R2_group, pv_group)

# plotting
col_group = colorspace::lighten(c('#7eabcb','#f591b6'), amount = 0.1)
col_period = shades::saturation(c('T1'='#f5d89a','T2'='#9bd7c7','T3'='#bce0f7'), 0.6)
colnames(obj$layout) = c('UMAP1', 'UMAP2')
df_umap = cbind(vdata %>% select(id, period, group), obj$layout[,1:2])
p1 = ggplot(df_umap, aes(x=UMAP1, y=UMAP2))+ 
  # stat_ellipse(aes(fill=group, color=group), geom = "polygon",level = 0.95,
  #              linetype = 2, linewidth=0.3, alpha = 0.1)+
  geom_point(aes(color = group), size=1.1, shape = 16)+
  annotate('text', x=-1.8, y=3.0, label=sprintf("R^2 == %.3f", R2_group), parse=TRUE, size=3.5)+
  annotate('text', x=-1.8, y=2.4, label=sprintf("italic(P) == %.3f", pv_group), parse=TRUE, size=3.5)+
  scale_color_manual(values=col_group)+
  scale_fill_manual(values=col_group)+
  theme_bw()+
  theme(panel.grid = element_blank(),
        panel.background = element_blank(),
        axis.title = element_text(size = 10, color = "black"),
        axis.text = element_text(size = 9, color = 'black'),
        legend.position = c(1,0), legend.justification = c(1, 0),
        legend.key.size = unit(12, "pt"),
        legend.key.spacing = unit(0,'mm'),
        legend.title = element_blank(), 
        legend.text = element_text(size=8), 
        legend.margin = margin(0.2,1,0.5,0.1,'mm'),
        legend.background = element_rect(fill='transparent'))
p2 = ggplot(df_umap, aes(x=UMAP1, y=UMAP2))+ 
  geom_point(aes(color = period), size=1.1, shape = 16)+
  annotate('text', x=-1.8, y=3.0, label=expression(paste(R^2=="0.010")),size=3.5)+
  annotate('text', x=-1.8, y=2.4, label=sprintf("italic(P) == %.3f", pv_time), size=3.5, parse=TRUE)+
  # stat_ellipse(aes(fill=period, color=period), geom = "polygon",level = 0.95,
  #              linetype = 2, linewidth=0.3, alpha = 0.1)+
  scale_color_manual(values=col_period)+
  scale_fill_manual(values=col_period)+
  theme_bw()+
  theme(panel.grid = element_blank(),
        panel.background = element_blank(),
        axis.title = element_text(size = 10, color = "black"),
        axis.text = element_text(size = 9, color = 'black'),
        legend.position = c(1,0), legend.justification = c(1, 0),
        legend.key.size = unit(12, "pt"),
        legend.key.spacing = unit(0,'mm'),
        legend.title = element_blank(), 
        legend.text = element_text(size=8), 
        legend.margin = margin(0.2,1,0.5,0.1,'mm'),
        legend.background = element_rect(fill='transparent'))
p1 + p2
ggsave('graph/fig2d_bray_umap_scatterplot.pdf', width = 5.7, height = 2.9)


# fig2e Data preprocessing for 'plot_fig2e.ipynb' -------------------------------------------
# core/common, Bacteriophage, family, 3 beta, 3 pv
df = read.xlsx('results/diff_contigs_preterm_mixed.xlsx')
abund_tab = read.xlsx('results/virome_abundance_table.xlsx')
contig_info = fread('data/hostinfo_virhostmatcher.txt') %>% select(1:3)
vname_sel = df %>% filter(pv_FDR<0.2) %>% pull(exposure) %>% unique()

df = df %>% filter(exposure %in% vname_sel) %>% 
  select(exposure, period, beta, pv_FDR) %>% 
  mutate(beta = pmax(pmin(beta, 2.9), -2.9)) %>% 
  tidyr::pivot_wider(id_cols = exposure, names_from = period, values_from = c(beta, pv_FDR)) %>% 
  rename(contig.id = exposure) %>% 
  left_join(abund_tab %>% select(contig.id, type)) %>% 
  left_join(contig_info) %>% 
  mutate(contig.family = ifelse(contig.family=='Other','Others',contig.family))
# check data
table(df %>% select(contig.taxon, contig.family)) # no eukaryotic virus
taxon_order = c("Bacteriophage", "Unassigned")
family_order = names(sort(table(df$contig.family), decreasing = T))
df$contig.taxon = factor(df$contig.taxon, levels = taxon_order)
df$contig.family = factor(df$contig.family, levels = family_order)
df = df %>% arrange(contig.family, contig.taxon, desc(beta_T2+beta_T3))
write.xlsx(df, 'results/diff_contigs_preterm_circos.xlsx')

# correlation matrix
df_cor = read.xlsx('results/diff_contigs_correlation.xlsx')
df_cor = df_cor %>% filter(pv_FDR<0.001 & abs(rho)>0.3)
# hist(abs(df_cor$rho), breaks = 100)
write.xlsx(df_cor, 'results/diff_contigs_correlation_circos.xlsx')


# fig2f Intersection of differential viral contigs -------------------------------------
library(ggplot2)
library(ComplexUpset)
rlt_pool = read.xlsx('results/diff_contigs_preterm_mixed.xlsx')
rlt_pool = rlt_pool %>% filter(pv_FDR < 0.20) %>% rename(contig.id=exposure)
table(rlt_pool$period)

# 数量upset图
df = rlt_pool %>% 
  reshape2::dcast(contig.id~period, value.var = 'pv') %>% 
  mutate(across(T1:T3, ~!is.na(.x)))
upset(df, c('T1','T2', 'T3'),
      base_annotations=list( # 交集大小bar
        'Intersection size'=intersection_size(
          fill = '#8BA8B7', bar_number_threshold = 1, size = 3.3
        )+
          scale_y_continuous(expand = c(0,0), limits = c(0,130))+
          theme_classic()+
          theme(axis.title.x = element_blank(),
                axis.text.x = element_blank(),
                axis.ticks.x = element_blank())
      ),
      set_sizes=(  # 集合大小bar
        upset_set_size(geom = geom_bar(fill='#8BA8B7'))+
          geom_text(aes(label=after_stat(count)), hjust=1, stat='count', size=3.3)+
          scale_y_reverse(expand = c(0,0), limits = c(145,0))+
          theme_classic()+
          theme(axis.title.y = element_blank(),
                axis.text.y = element_blank(),
                axis.ticks.y = element_blank(),
                axis.line.y = element_blank())
      ),
      matrix=(  # 交集矩阵
        intersection_matrix(
          geom=geom_point(size=3.5),
          segment=geom_segment(linewidth=0.9, color='#586C7F'),
          outline_color=list(active='transparent', inactive='transparent')
        )+
          scale_color_manual(values=c('TRUE'='#586C7F', 'FALSE'='#dddee0'),
                             guide = NULL)
      ),
      stripes=upset_stripes(  # 添加条纹
        geom=geom_segment(linewidth=12),
        colors=c('#586C7F26','transparent')
      ),
      themes = upset_default_themes(axis.title = element_blank(),
                                    axis.text.y = element_text(color='black'),
                                    panel.grid = element_blank(),
                                    plot.margin = margin(0,0,0,0,'mm')),
      height_ratio = 0.6,
      width_ratio=0.4
)
ggsave('graph/fig2f_diff_contigs_upsetplot.pdf', width = 4.2, height = 3.5)


# fig2g Gestational age-explained variance ------------------------------------------------------------------
load('results/random_virus_explained_R2.rdata')
pv = sum(R2_random>R2_original)/length(R2_random) # 0.00038

# plotting
df = data.frame(R2_random)
# range(R2_random)
ggplot(df, aes(x=R2_random))+
  geom_density(color="#006080", fill="#006080", alpha=0.1)+
  geom_vline(xintercept = R2_original, linetype=2, color='#8f2d56')+
  scale_x_continuous(expand = c(0,0), limits = c(0.0065, 0.028))+
  scale_y_continuous(expand = c(0,1.1))+
  annotate('text', x=R2_original-0.0045, y=120,
           label=sprintf("R^2 == %.4f", R2_original), parse=TRUE)+
  annotate('text', x=R2_original-0.0045, y=108,
           label=expression(paste(italic(P)=="0.0004")))+
  labs(x=expression(paste("Explained variation (", R^2, ")")), y='Probability density')+
  theme_classic()+
  theme(plot.margin = margin(2,1,1,1,'mm'))
ggsave('graph/fig2g_random_virus_explained_R2.pdf', width = 3.5, height = 2.5)

# figS2b Differential viral family analyses ------------------------------------------
library(ggforce)
df = read.xlsx('results/diff_virus_family_preterm_arcsinz_01.xlsx')
df = df %>% mutate(beta = ifelse(prevalence>0.8, beta, beta_01),
                   lci = ifelse(prevalence>0.8, lci, lci_01),
                   uci = ifelse(prevalence>0.8, uci, uci_01)) %>% 
  select(exposure, period, beta, lci, uci, contig.taxon) %>% 
  filter(exposure != 'Polyomaviridae') # low prevalence
df$contig.taxon = str_replace(df$contig.taxon, '_', ' ')

col_period = shades::saturation(c('T1'='#f5d89a','T2'='#9bd7c7','T3'='#bce0f7'), 0.5)
col_taxon = c('#f15b2c', '#6155a3')
ggplot(df, aes(x=exposure,y = beta, color = period))+
  facet_manual(~contig.taxon, scales = "free_x", design = "AB", widths = c(6,7),
              strip = strip_themed(background_x = elem_list_rect(fill = col_taxon)))+
  geom_hline(yintercept = 0, color = 'grey50', lty = 2)+
  geom_point(position = position_dodge(width = 0.75), size = 2, shape=15)+
  geom_errorbar(aes(ymax=uci,ymin=lci), position = position_dodge(width = 0.75), width=0.3, linewidth=0.4)+
  scale_color_manual(values = col_period)+
  labs(y='Coefficients')+
  theme_bw(base_line_size = 0.5)+
  theme(axis.title.x = element_blank(),
        axis.title.y = element_text(size = 11, color = "black", 
                                    vjust = 1.9, hjust = 0.5, angle = 90),
        axis.text.x = element_text(size = 10, color = "black", angle = 30, hjust=1), 
        axis.text.y = element_text(size = 9, color = "grey10", 
                                   vjust = 0.5, hjust = 0.5, angle = 0),
        axis.ticks.length = unit(1.5, 'mm'),
        panel.grid= element_line(linetype = 2), 
        legend.title = element_blank(), legend.position = c(0.17, 0.92),
        legend.direction = 'horizontal', legend.background = element_blank(),
        strip.text = element_text(size = 9, color = 'white', face = 'bold'))
ggsave('graph/figS2b_diff_virus_family.pdf', width = 5.5, height = 3)

# figS2c Alpha diversity by PTB subtype -----
library(lme4); library(lmerTest); library(pbkrtest)
# Shanno index
df$shanno_virus = RNOmni::RankNorm(df$shanno_virus, k = 3/8)
df_preterm = df %>% filter(group=='Preterm' & !is.na(reason_preterm))
fit0 = lmer(shanno_virus~(1|id)+reason_preterm+period+age+BMI_prep+smk+drk+no_inflam_prep, 
            data = df_preterm, REML = F)
summary(fit0)
fit1 = lmer(shanno_virus~(1|id)+reason_preterm*period+age+BMI_prep+smk+drk+no_inflam_prep, 
            data = df_preterm, REML = F)
anova(fit0, fit1, type=2, ddf="Kenward-Roger") #INT 0.6326

df_trend = df_preterm %>% mutate(period = as.numeric(str_remove(period, 'T')))
fit = lmer(shanno_virus~(1|id)+period+age+BMI_prep+smk+drk+no_inflam_prep, 
           data = df_trend %>% filter(reason_preterm=='Latrogenic'), REML = F)
summary(fit) # INT 0.4336
fit = lmer(shanno_virus~(1|id)+period+age+BMI_prep+smk+drk+no_inflam_prep, 
           data = df_trend %>% filter(reason_preterm=='Spontaneous'), REML = F)
summary(fit) #INT 0.590

df_T2 = df_preterm; df_T2$period = relevel(factor(df_T2$period), ref='T2')
fit = lmer(shanno_virus~(1|id)+period+age+BMI_prep+smk+drk+no_inflam_prep, 
           data = df_preterm %>% filter(reason_preterm=='Latrogenic'), REML = F)
summary(fit) #INT T1T2 0.4882, T1T3 0.4331, T2T3 0.9271
fit = lmer(shanno_virus~(1|id)+period+age+BMI_prep+smk+drk+no_inflam_prep, 
           data = df_preterm %>% filter(reason_preterm=='Spontaneous'), REML = F)
summary(fit) #INT T1T2 0.113328, T1T3 0.57917, T2T3 0.295620

# *<0.05, **<0.01
col_reason = c("#7570b3", "#e6ab02")
col_period = shades::saturation(c('T1'='#f5d89a','T2'='#9bd7c7','T3'='#bce0f7'), 0.52)
p1 = ggplot(df_preterm, aes(x=reason_preterm, y=shanno_virus, fill = period, color=period))+
  geom_boxplot(position = position_dodge(width=0.7), width=0.55, alpha=0.2, 
               outlier.shape = NA)+
  geom_signif(xmin = c(0.767, 1, 0.767, 1.767, 2, 1.767),
              xmax = c(1, 1.233, 1.233, 2, 2.233, 2.233),
              y_position = c(2.7, 2.9, 3.5, 2.7, 2.9, 3.4),
              annotations = c("NS", "NS", "NS", "NS", "NS", "NS"),
              tip_length=0.008, size=0.35, textsize = 2.65, color='black')+
  annotate('text', x = 1, y = 4.3, size = 3.35,
           label=expression(paste(italic('P'),'-trend=0.434')))+
  annotate('text', x = 2, y = 4.3, size = 3.35,
           label=expression(paste(italic('P'),'-trend=0.590')))+
  annotate('text', x = 1.5, y = 5, size = 3.35,
           label=expression(paste(italic('P'),'-interaction=0.633')))+
  scale_fill_manual(values=col_period)+
  scale_color_manual(values=col_period)+
  scale_y_continuous(breaks = seq(-2, 4, 2))+
  labs(y = 'Shanno index (rank normalized)')+
  theme_classic(base_line_size = 0.5)+
  theme(axis.title.x = element_blank(),
        axis.title.y = element_text(size = 11, color = "black", vjust = 1.9),
        axis.text.x = element_text(size = 11, color = "black"), 
        axis.text.y = element_text(size = 10, color = "black", vjust = 0.5),
        axis.ticks.length = unit(1.5, 'mm'), 
        legend.title = element_blank(),
        legend.direction = 'horizontal',
        legend.position = 'none')

# richness
df$richness_virus = RNOmni::RankNorm(df$richness_virus, k = 3/8)
df_preterm = df %>% filter(group=='Preterm' & !is.na(reason_preterm))
fit0 = lmer(richness_virus~(1|id)+reason_preterm+period+age+BMI_prep+smk+drk+no_inflam_prep, 
            data = df_preterm, REML = F)
summary(fit0)
fit1 = lmer(richness_virus~(1|id)+reason_preterm*period+age+BMI_prep+smk+drk+no_inflam_prep, 
            data = df_preterm, REML = F)
anova(fit0, fit1, type=2, ddf="Kenward-Roger") #INT 0.4145

df_trend = df_preterm %>% mutate(period = as.numeric(str_remove(period, 'T')))
fit = lmer(richness_virus~(1|id)+period+age+BMI_prep+smk+drk+no_inflam_prep, 
           data = df_trend %>% filter(reason_preterm=='Latrogenic'), REML = F)
summary(fit) # INT 0.0532
fit = lmer(richness_virus~(1|id)+period+age+BMI_prep+smk+drk+no_inflam_prep, 
           data = df_trend %>% filter(reason_preterm=='Spontaneous'), REML = F)
summary(fit) #INT 0.0853

df_T2 = df_preterm; df_T2$period = relevel(factor(df_T2$period), ref='T2')
fit = lmer(richness_virus~(1|id)+period+age+BMI_prep+smk+drk+no_inflam_prep, 
           data = df_T2 %>% filter(reason_preterm=='Latrogenic'), REML = F)
summary(fit) #INT T1T2 0.1852, T1T3 0.0528, T2T3 0.527
fit = lmer(richness_virus~(1|id)+period+age+BMI_prep+smk+drk+no_inflam_prep, 
           data = df_T2 %>% filter(reason_preterm=='Spontaneous'), REML = F)
summary(fit) #INT T1T2 0.0141, T1T3 0.0728, T2T3 0.4735

# *<0.05, **<0.01
col_reason = c("#7570b3", "#e6ab02")
col_period = shades::saturation(c('T1'='#f5d89a','T2'='#9bd7c7','T3'='#bce0f7'), 0.52)
p2 = ggplot(df_preterm, aes(x=reason_preterm, y=richness_virus, fill = period, color=period))+
  geom_boxplot(position = position_dodge(width=0.7), width=0.55, alpha=0.2, 
               outlier.shape = NA)+
  geom_signif(xmin = c(0.767, 1, 0.767, 1.767, 2, 1.767),
              xmax = c(1, 1.233, 1.233, 2, 2.233, 2.233),
              y_position = c(2.7, 2.9, 3.5, 2.7, 2.9, 3.4),
              annotations = c("NS", "NS", "NS", "*", "NS", "NS"),
              tip_length=0.008, size=0.35, textsize = 2.65, color='black')+
  annotate('text', x = 1, y = 4.3, size = 3.35,
           label=expression(paste(italic('P'),'-trend=0.053')))+
  annotate('text', x = 2, y = 4.3, size = 3.35,
           label=expression(paste(italic('P'),'-trend=0.085')))+
  annotate('text', x = 1.5, y = 5, size = 3.35,
           label=expression(paste(italic('P'),'-interaction=0.414')))+
  scale_fill_manual(values=col_period)+
  scale_color_manual(values=col_period)+
  scale_y_continuous(breaks = seq(-2, 4, 2))+
  labs(y = 'Richness (rank normalized)')+
  theme_classic(base_line_size = 0.5)+
  theme(axis.title.x = element_blank(),
        axis.title.y = element_text(size = 11, color = "black", vjust = 1.9),
        axis.text.x = element_text(size = 11, color = "black"), 
        axis.text.y = element_text(size = 10, color = "black", vjust = 0.5),
        axis.ticks.length = unit(1.5, 'mm'), 
        legend.title = element_blank(),
        legend.direction = 'horizontal',
        legend.position = 'none')
p1 + p2
ggsave('graph/figS2c_alphadiv_Latrogenic_vs_Spontaneous_boxplot.pdf', width = 6, height = 2.5)

# figS2d Beta diversity by PTB subtype -----
library(umap)
vdata = readRDS('data/virome_relab.rds')
vdata = vdata %>% left_join(add_info %>% select(id, reason_preterm)) %>% 
  relocate(reason_preterm, .after = group)
vdata_preterm = vdata %>% filter(group=='Preterm' & !is.na(reason_preterm))
bray_dist = vegdist(vdata_preterm %>% select(contains('contig')), 'bray')
set.seed(9999)
obj = umap(d=as.matrix(bray_dist), input='dist', method='naive', min_dist=0.01, n_epochs=500)
# 假设检验
period_test = adonis2(bray_dist~period, data=vdata_preterm, permutations = 999, parallel = 8)
R2_time = period_test$R2[1]
pv_time = period_test$`Pr(>F)`[1]
group_test = adonis2(bray_dist~reason_preterm, data=vdata_preterm, permutations = 999, parallel = 8)
R2_group = group_test$R2[1]
pv_group = group_test$`Pr(>F)`[1]
sprintf('Adonis R2 for period = %.3f, P = %.3f', R2_time, pv_time)
sprintf('Adonis R2 for preterm = %.3f, P = %.3f', R2_group, pv_group)

# plotting
col_reason = c("#7570b3", "#e6ab02")
col_period = shades::saturation(c('T1'='#f5d89a','T2'='#9bd7c7','T3'='#bce0f7'), 0.6)
colnames(obj$layout) = c('UMAP1', 'UMAP2')
df_umap = cbind(vdata_preterm %>% select(id, period, reason_preterm), obj$layout[,1:2])
p1 = ggplot(df_umap, aes(x=UMAP1, y=UMAP2))+ 
  # stat_ellipse(aes(fill=reason_preterm, color=reason_preterm), geom = "polygon",level = 0.95,
  #              linetype = 2, linewidth=0.3, alpha = 0.1)+
  geom_point(aes(color = reason_preterm), size=1.1, shape = 16)+
  annotate('text', x=-1.5, y=2.9, label=sprintf("R^2 == %.3f", R2_group), parse=TRUE, size=3.5)+
  annotate('text', x=-1.5, y=2.3, label=sprintf("italic(P) == %.3f", pv_group), parse=TRUE, size=3.5)+
  scale_color_manual(values=col_reason)+
  scale_fill_manual(values=col_reason)+
  theme_bw()+
  theme(panel.grid = element_blank(),
        panel.background = element_blank(),
        axis.title = element_text(size = 10, color = "black"),
        axis.text = element_text(size = 9, color = 'black'),
        legend.position = c(1,0), legend.justification = c(1, 0),
        legend.key.size = unit(11, "pt"),
        legend.key.spacing = unit(0,'mm'),
        legend.title = element_blank(), 
        legend.text = element_text(size=7.8),
        legend.margin = margin(0.2,1,0.5,0.1,'mm'),
        legend.background = element_rect(fill='transparent'))
p2 = ggplot(df_umap, aes(x=UMAP1, y=UMAP2))+ 
  geom_point(aes(color = period), size=1.1, shape = 16)+
  # stat_ellipse(aes(fill=period, color=period), geom = "polygon",level = 0.95,
  #              linetype = 2, linewidth=0.3, alpha = 0.1)+
  annotate('text', x=-1.5, y=2.9, label=expression(paste(R^2=="0.016")),size=3.5)+
  annotate('text', x=-1.5, y=2.3, label=sprintf("italic(P) == %.3f", pv_time), size=3.5, parse=TRUE)+
  scale_color_manual(values=col_period)+
  scale_fill_manual(values=col_period)+
  theme_bw()+
  theme(panel.grid = element_blank(),
        panel.background = element_blank(),
        axis.title = element_text(size = 10, color = "black"),
        axis.text = element_text(size = 9, color = 'black'),
        legend.position = c(1,0), legend.justification = c(1, 0),
        legend.key.size = unit(12, "pt"),
        legend.key.spacing = unit(0,'mm'),
        legend.title = element_blank(), 
        legend.text = element_text(size=8), 
        legend.margin = margin(0.2,1,0.5,0.1,'mm'),
        legend.background = element_rect(fill='transparent'))
p1 + p2
ggsave('graph/figS2d_bray_umap_Latrogenic_vs_Spontaneous_scatterplot.pdf', width = 5.8, height = 2.9)


# figS3 Longitudinal temporal trends -------------------------------------------
library(latrend)
vdata = readRDS('data/virome_asinsqrtz_relab.rds')
hostinfo = fread('data/hostinfo_iphop.txt')
id_info = readRDS('data/id_cov_long.rds')
# differential viral contigs and predicted bacterial hosts
rlt_pool = read.xlsx('results/diff_contigs_preterm_mixed.xlsx')
rlt_pool = rlt_pool %>% filter(pv_FDR < 0.2) %>% rename(contig.id=exposure)
vlist = unique(rlt_pool %>% pull(contig.id)) # 170 viral contigs

aggregate(wk~period+group, data=id_info, FUN=median)
time_data = id_info %>% select(sample, id, group, period, wk) %>% 
  mutate(period2 = period)
time_med = time_data %>% group_by(period2) %>% summarise(time=median(wk))

# viral contigs mean abundance
vdata_mean = vdata %>% left_join(time_data %>% select(sample, period2)) %>% 
  select(period2, all_of(vlist)) %>% 
  mutate_if(is.numeric, z_trans) %>%
  group_by(period2) %>% 
  summarise(across(where(is.numeric), ~mean(.x, na.rm=T)))
trend_data = vdata_mean %>% 
  left_join(time_med) %>%
  select(-period2) %>% 
  reshape2::melt(id.vars = 'time', variable.name = 'ft_name')
# rename variables
trend_data$ID = as.character(as.numeric(factor(trend_data$ft_name)))

options(latrend.id = "ID", latrend.time = "time")
# plotTrajectories(trend_data, response = "value")

# kml: choose the optimal number of clusters
set.seed(1234)
kmlMethod = lcMethodKML(response = "value", nClusters = 3, nbRedrawing = 20)
kmlMethods = lcMethods(kmlMethod, nClusters = 1:10)
model = latrendBatch(kmlMethods, data = trend_data)

plotMetric(model, c("ASW", "BIC", "WMAE","WRSS"))+
  ggplot2::facet_wrap(~Metric, scales = "free_y", nrow = 1)+
  geom_vline(xintercept = 4, linetype=2, color='darkblue')+
  theme_bw()+
  labs(x = 'The number of clusters')
# ggsave('graph/figS3a_kml_cluster_bestK.pdf', width = 9, height = 2.5)

best_fit = subset(model, nClusters == 4, drop = TRUE)
# plot(best_fit)
cluster_traj = clusterTrajectories(best_fit)
cluster = data.frame(ID = ids(best_fit), Cluster = trajectoryAssignments(best_fit)) %>% 
  left_join(unique(trend_data %>% select(ID, ft_name)))

# plotting
df = trend_data %>% left_join(cluster)
cluster_label = paste0(paste0('Cluster ',1:4), ' (n=',table(df$Cluster)/3,')')
names(cluster_label) = c('A','B','C','D')
class_col = c('#3F5D7D','#dd4f19','#1e996a','#90499c')
p1 = ggplot(df, aes(x = time, y = value))+
  facet_wrap(.~Cluster, labeller = labeller(Cluster=cluster_label), nrow = 2) +
  geom_line(aes(group = ID), color = 'grey80')+
  geom_line(aes(y = value, color = Cluster), data=cluster_traj, linewidth=0.8)+
  scale_color_manual(values = class_col)+
  labs(x = 'Gestational age (weeks)', y = 'Viral contig abundance (Z score)')+
  theme_bw() + 
  theme(panel.grid=element_blank(),
        strip.text = element_text(size = 10),
        strip.background = element_rect(fill = 'grey90'),
        legend.position = 'none')

host_prop = df %>% select(-time, -value) %>% unique() %>% 
  left_join(hostinfo %>% select(ft_name=contig.id, genus2)) %>% 
  group_by(Cluster, genus2) %>% 
  summarise(count=n())
glist = host_prop %>% group_by(genus2) %>% summarise(count=sum(count)) %>% 
  arrange(desc(count)) %>% head(14) %>% pull(genus2)
glist=glist[!is.na(glist)]
host_prop = host_prop %>% mutate(host=ifelse(!is.na(genus2)&(genus2 %in% glist), 
                                             str_remove(genus2, 'g__'), 'Others'))
glist = c(str_remove(glist, 'g__'), 'Others')
host_prop$host = factor(host_prop$host, levels = rev(glist))
host_col = c( "#F08A24", "#A02A7D", "#F5A9A9", "#F3E5AB", "#7ABD7E",
              "#B39EB5", "#FF6347", "#5F9EA0", "#D8BFD8", "#6495ED",
              "#DAA520", "#9ACD32", "#BA55D3", 'grey90')
host_prop$Cluster = case_match(host_prop$Cluster, 'A'~'Cluster 1',
                               'B'~'Cluster 2','C'~'Cluster 3','D'~'Cluster 4')
p2 = ggplot(host_prop, aes(x=Cluster, y = count, fill = host))+
  geom_bar(stat="identity", position='fill', width = 0.7)+
  scale_fill_manual(limits = glist, values = host_col)+
  labs(x='', y='Proportions', fill='Bacterial\nhosts')+
  guides(fill = guide_legend(nrow = 2))+
  theme_bw() +
  theme(panel.grid= element_blank(),
        legend.position = 'bottom',
        legend.text = element_text(face = "italic", size=8.3),
        legend.key.size = unit(2.1,'mm'),
        legend.title = element_text(hjust=0.5, size = 9),
        axis.title.y = element_text(size=12),
        axis.text.y = element_text(color='black'),
        axis.text.x = element_text(size = 10, color = 'black', hjust = 1, angle=30))
p1 + p2 + plot_layout(widths = c(2, 1), guides = 'collect')+
  plot_annotation(theme = theme(legend.position = "bottom"))
ggsave('graph/figS3b_kml_cluster_virus_contig_asinz.pdf', width = 7.8, height = 6)
