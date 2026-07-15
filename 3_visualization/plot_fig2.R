##############################################################################
# Visualization and statistical testing for Figure 2, Figure S3 and Figure S4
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
wilcox.test(number~group, data = df %>% filter(time=='T1')) # 0.038
wilcox.test(number~group, data = df %>% filter(time=='T2')) # 0.910
wilcox.test(number~group, data = df %>% filter(time=='T3')) # 0.684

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
              y_position = rep(8.6, 3), annotations = c("0.038", "0.910", "0.684"),
              tip_length=0.015, size=0.35, textsize = 3.3, vjust = -0.2)+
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
        legend.position = 'top',
        plot.background = element_blank())
ggsave('graph/fig2a_VLP_boxplot.pdf', width = 3, height = 2.9)

# fig2b/S3a Alpha diversity ----------------------------------------
library(lme4); library(lmerTest); library(pbkrtest)
df = readRDS('data/id_cov_long.rds')
# Shannon index
df$shanno_virus = RNOmni::RankNorm(df$shanno_virus, k = 3/8)
fit0 = lmer(shanno_virus~(1|id)+group+period+age+BMI_prep+parity+smk+drk+no_inflam_prep+cat_carbo+cat_meat+cat_egg+cat_dairy+cat_vege+cat_fruit+transit_grp2, 
            data = df, REML = F)
fit1 = lmer(shanno_virus~(1|id)+group*period+age+BMI_prep+parity+smk+drk+no_inflam_prep+cat_carbo+cat_meat+cat_egg+cat_dairy+cat_vege+cat_fruit+transit_grp2, 
            data = df, REML = F)
anova(fit0, fit1, type=2, ddf="Kenward-Roger") #INT 0.5236

df_trend = df %>% mutate(period = as.numeric(str_remove(period, 'T')))
fit = lmer(shanno_virus~(1|id)+period+age+BMI_prep+parity+smk+drk+no_inflam_prep+no_inflam_prep+cat_carbo+cat_meat+cat_egg+cat_dairy+cat_vege+cat_fruit+transit_grp2, 
           data = df_trend %>% filter(group=='Preterm'), REML = F)
summary(fit) # INT 0.807861
fit = lmer(shanno_virus~(1|id)+period+age+BMI_prep+parity+smk+drk+no_inflam_prep+no_inflam_prep+cat_carbo+cat_meat+cat_egg+cat_dairy+cat_vege+cat_fruit+transit_grp2, 
           data = df_trend %>% filter(group=='Term'), REML = F)
summary(fit) #INT 0.9727

df_T2 = df; df_T2$period = relevel(factor(df_T2$period), ref='T2')
fit = lmer(shanno_virus~(1|id)+period+age+BMI_prep+parity+smk+drk+no_inflam_prep+cat_carbo+cat_meat+cat_egg+cat_dairy+cat_vege+cat_fruit+transit_grp2, 
           data = df_T2 %>% filter(group=='Preterm'), REML = F)
summary(fit) #INT T1T2 0.24627, T1T3 0.70636, T2T3 0.37486
fit = lmer(shanno_virus~(1|id)+period+age+BMI_prep+parity+smk+drk+no_inflam_prep+cat_carbo+cat_meat+cat_egg+cat_dairy+cat_vege+cat_fruit+transit_grp2, 
           data = df_T2 %>% filter(group=='Term'), REML = F)
summary(fit) #INT T1T2 0.2225, T1T3 0.9853, T2T3 0.2132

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
           label=expression(paste(italic('P'),'-trend=0.808')))+
  annotate('text', x = 2, y = 4.3, size = 3.35,
           label=expression(paste(italic('P'),'-trend=0.973')))+
  annotate('text', x = 1.5, y = 5, size = 3.35,
           label=expression(paste(italic('P'),'-interaction=0.524')))+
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
ggsave('graph/figS3a_contig_shanno_boxplot.pdf', width = 3, height = 2.5)

# richness
df$richness_virus = RNOmni::RankNorm(df$richness_virus, k = 3/8)
fit0 = lmer(richness_virus~(1|id)+group+period+age+BMI_prep+parity+smk+drk+no_inflam_prep+cat_carbo+cat_meat+cat_egg+cat_dairy+cat_vege+cat_fruit+transit_grp2, 
            data = df, REML = F)
fit1 = lmer(richness_virus~(1|id)+group*period+age+BMI_prep+parity+smk+drk+no_inflam_prep+cat_carbo+cat_meat+cat_egg+cat_dairy+cat_vege+cat_fruit+transit_grp2, 
            data = df, REML = F)
anova(fit0, fit1, type=2, ddf="Kenward-Roger") #INT 0.05656

df_trend = df %>% mutate(period = as.numeric(str_remove(period, 'T')))
fit = lmer(richness_virus~(1|id)+period+age+BMI_prep+smk+drk+parity+no_inflam_prep+cat_carbo+cat_meat+cat_egg+cat_dairy+cat_vege+cat_fruit+transit_grp2, 
           data = df_trend %>% filter(group=='Preterm'), REML = F)
summary(fit) # INT 0.01646
fit = lmer(richness_virus~(1|id)+period+age+BMI_prep+smk+drk+parity+no_inflam_prep+cat_carbo+cat_meat+cat_egg+cat_dairy+cat_vege+cat_fruit+transit_grp2, 
           data = df_trend %>% filter(group=='Term'), REML = F)
summary(fit) # INT 0.0919

df_T2 = df; df_T2$period = relevel(factor(df_T2$period), ref='T2')
fit = lmer(richness_virus~(1|id)+period+age+BMI_prep+parity+smk+drk+no_inflam_prep+cat_carbo+cat_meat+cat_egg+cat_dairy+cat_vege+cat_fruit+transit_grp2, 
           data = df %>% filter(group=='Preterm'), REML = F)
summary(fit) # T1T2 0.00636, T1T3 0.00811, T2T3 0.79847
fit = lmer(richness_virus~(1|id)+period+age+BMI_prep+parity+smk+drk+no_inflam_prep+cat_carbo+cat_meat+cat_egg+cat_dairy+cat_vege+cat_fruit+transit_grp2, 
           data = df %>% filter(group=='Term'), REML = F)
summary(fit) # T1T2 0.31950, T1T3 0.0880, T2T3 0.00711

# *<0.05, **<0.01
col_group = colorspace::lighten(c('#7eabcb','#f591b6'), amount = 0.3)
col_period = shades::saturation(c('T1'='#f5d89a','T2'='#9bd7c7','T3'='#bce0f7'), 0.52)
ggplot(df, aes(x=group, y=richness_virus, fill = period, color=period))+
  geom_boxplot(position = position_dodge(width=0.7), width=0.55, alpha=0.2, 
               outlier.shape = NA)+
  geom_signif(xmin = c(0.767, 1, 0.767, 1.767, 2, 1.767),
              xmax = c(1, 1.233, 1.233, 2, 2.233, 2.233),
              y_position = c(2.7, 2.9, 3.5, 2.7, 2.9, 3.4),
              annotations = c("**", "NS", "**", "NS", "**", "NS"),
              tip_length=0.008, size=0.35, textsize = 2.65, color='black')+
  annotate('text', x = 1, y = 4.3, size = 3.35,
           label=expression(paste(italic('P'),'-trend=0.016')))+
  annotate('text', x = 2, y = 4.3, size = 3.35,
           label=expression(paste(italic('P'),'-trend=0.092')))+
  annotate('text', x = 1.5, y = 5, size = 3.35,
           label=expression(paste(italic('P'),'-interaction=0.057')))+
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
# statistical testing # T1=5.37e-03; T2=5.21e-32; T3=3.43e-17
df %>% group_by(period) %>% 
  do(test = wilcox.test(.$dist~.$group)) %>% 
  do(pv = format.pval(.data$test$p.value, digits = 3, eps = 1e-100)) %>% 
  pull(pv)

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


# fig2d/2e PCoA of viral community composition (robust.aitchison) -------------------------------------
vdata = readRDS('data/virome_relab.rds')
# Stage-specific cross-sectional analyses
df_pcoa = c(); contr = c()
for (t in c('T1','T2','T3')){
  set.seed(1234)
  vdata_t = vdata %>% filter(period==t)
  vdist_t = vegdist(vdata_t %>% select(contains('contig')), 'robust.aitchison')
  group_test = adonis2(vdist_t~group, data=vdata_t, permutations = 999, parallel = 8)
  R2_group = group_test$R2[1]
  pv_group = group_test$`Pr(>F)`[1]
  cat(sprintf('%s: adonis R2 for preterm = %.3f, P = %.3f\n', t, R2_group, pv_group))
  pcoa = cmdscale(vdist_t, k = 3, eig = TRUE)
  colnames(pcoa$points) = c('PCoA1', 'PCoA2', 'PCoA3')
  df_pcoa[[t]] = cbind(vdata_t %>% select(id, period, group), pcoa$points[,1:3])
  contr[[t]] = pcoa$eig / sum(pcoa$eig)
}
# T1: adonis R2 for preterm = 0.010, P = 0.341
# T2: adonis R2 for preterm = 0.013, P = 0.015
# T3: adonis R2 for preterm = 0.018, P = 0.001

# plotting
col_group = colorspace::lighten(c('#7eabcb','#f591b6'), amount = 0.1)
col_period = c('T1'='#f5d89aDD','T2'='#9bd7c7DD','T3'='#bce0f7DD')

p1 = ggplot(df_pcoa[[1]], aes(x=PCoA1, y=PCoA2))+
  facet_wrap(~period)+
  stat_ellipse(aes(fill=group, color=group), geom = "polygon",level = 0.95,
               linetype = 2, linewidth=0.3, alpha = 0.1)+
  geom_point(aes(color = group), size=1.1, shape = 16)+
  annotate('text', x=-49.5, y=47, parse=TRUE, size=3.5, hjust=0,
           label=sprintf("R^2 == '%.3f'* ','~~italic(P) == %.3f", 0.010, 0.341))+
  scale_color_manual(values=col_group)+
  scale_fill_manual(values=col_group)+
  scale_x_continuous(limits = c(-50, 50), expand = c(0,2))+
  scale_y_continuous(limits = c(-50, 50), expand = c(0,2))+
  labs(x = sprintf('PCoA1 (%.1f%%)', contr[[1]][1]*100), 
       y = sprintf('PCoA2 (%.1f%%)', contr[[1]][2]*100))+
  theme_bw()+
  theme(panel.grid = element_blank(),
        panel.background = element_blank(),
        strip.text = element_text(size = 10),
        strip.background = element_rect(fill = col_period[1]),
        axis.title = element_text(size = 10, color = "black"),
        axis.text = element_text(size = 9, color = 'black'),
        legend.position = c(0,0), legend.justification = c(0, 0),
        legend.key.size = unit(12, "pt"),
        legend.key.spacing = unit(1,'mm'),
        legend.title = element_blank(), 
        legend.text = element_text(size=8), 
        legend.margin = margin(0.8,0.8,0.8,0.8,'mm'),
        legend.background = element_rect(fill='transparent'))

p2 = ggplot(df_pcoa[[2]], aes(x=PCoA1, y=PCoA2))+
  facet_wrap(~period)+
  stat_ellipse(aes(fill=group, color=group), geom = "polygon",level = 0.95,
               linetype = 2, linewidth=0.3, alpha = 0.1)+
  geom_point(aes(color = group), size=1.1, shape = 16)+
  annotate('text', x=-49.5, y=47, parse=TRUE, size=3.5, hjust=0,
           label=sprintf("R^2 == '%.3f'* ','~~italic(P) == %.3f", 0.013, 0.015))+
  scale_color_manual(values=col_group)+
  scale_fill_manual(values=col_group)+
  scale_x_continuous(limits = c(-50, 50), expand = c(0,2))+
  scale_y_continuous(limits = c(-50, 50), expand = c(0,2))+
  labs(x = sprintf('PCoA1 (%.1f%%)', contr[[2]][1]*100), 
       y = sprintf('PCoA2 (%.1f%%)', contr[[2]][2]*100))+
  theme_bw()+
  theme(panel.grid = element_blank(),
        panel.background = element_blank(),
        strip.text = element_text(size = 10),
        strip.background = element_rect(fill = col_period[2]),
        axis.title = element_text(size = 10, color = "black"),
        axis.text = element_text(size = 9, color = 'black'),
        legend.position = 'none')

p3 = ggplot(df_pcoa[[3]], aes(x=PCoA1, y=PCoA2))+
  facet_wrap(~period)+
  stat_ellipse(aes(fill=group, color=group), geom = "polygon",level = 0.95,
               linetype = 2, linewidth=0.3, alpha = 0.1)+
  geom_point(aes(color = group), size=1.1, shape = 16)+
  annotate('text', x=-49.5, y=47, parse=TRUE, size=3.5, hjust=0,
           label=sprintf("R^2 == '%.3f'* ','~~italic(P) < %.3f", 0.018, 0.001))+
  scale_color_manual(values=col_group)+
  scale_fill_manual(values=col_group)+
  scale_x_continuous(limits = c(-50, 50), expand = c(0,2))+
  scale_y_continuous(limits = c(-50, 50), expand = c(0,2))+
  labs(x = sprintf('PCoA1 (%.1f%%)', contr[[3]][1]*100), 
       y = sprintf('PCoA2 (%.1f%%)', contr[[3]][2]*100))+
  theme_bw()+
  theme(panel.grid = element_blank(),
        panel.background = element_blank(),
        strip.text = element_text(size = 10),
        strip.background = element_rect(fill = col_period[3]),
        axis.title = element_text(size = 10, color = "black"),
        axis.text = element_text(size = 9, color = 'black'),
        legend.position = 'none')

# Temporal shifts across pregnancy
vdist = vegdist(vdata %>% select(contains('contig')), 'robust.aitchison')
pcoa = cmdscale(vdist, k = 3, eig = TRUE)
set.seed(1234)
# statistical testing # permutations within individuals
ctrl_all <- how(nperm = 999, plots = Plots(strata = as.factor(vdata$id), type = "none"), within = Within(type = "free"))
period_test = adonis2(vdist~period, data=vdata, permutations = ctrl_all, parallel = 8)
R2_time = period_test$R2[1]
pv_time = period_test$`Pr(>F)`[1]

# plotting
col_period = shades::saturation(c('T1'='#f5d89a','T2'='#9bd7c7','T3'='#bce0f7'), 0.6)
colnames(pcoa$points) = c('PCoA1', 'PCoA2', 'PCoA3')
df_pcoa = cbind(vdata %>% select(id, period, group), pcoa$points[,1:3])
contr = pcoa$eig / sum(pcoa$eig)
p4 = ggplot(df_pcoa, aes(x=PCoA1, y=PCoA2))+ 
  geom_point(aes(color = period), size=1.1, shape = 16)+
  stat_ellipse(aes(fill=period, color=period), geom = "polygon",level = 0.95,
               linetype = 2, linewidth=0.3, alpha = 0.1)+
  annotate('text', x=-49.5, y=47, parse=TRUE, size=3.5, hjust=0,
           label=sprintf("R^2 == %.3f* ','~~italic(P) < %.3f", R2_time, pv_time))+
  scale_color_manual(values=col_period)+
  scale_fill_manual(values=col_period)+
  scale_x_continuous(limits = c(-50, 50), expand = c(0,2))+
  scale_y_continuous(limits = c(-50, 50), expand = c(0,2))+
  labs(x = sprintf('PCoA1 (%.1f%%)', contr[1]*100), 
       y = sprintf('PCoA2 (%.1f%%)', contr[2]*100))+
  theme_bw()+
  theme(panel.grid = element_blank(),
        panel.background = element_blank(),
        axis.title = element_text(size = 10, color = "black"),
        axis.text = element_text(size = 9, color = 'black'),
        legend.position = c(0,0), legend.justification = c(0, 0),
        legend.key.size = unit(12, "pt"),
        legend.key.spacing = unit(1,'mm'),
        legend.title = element_blank(), 
        legend.text = element_text(size=8), 
        legend.margin = margin(1,1,1,1,'mm'),
        legend.background = element_rect(fill='transparent'))
(p1|p2|p3|p4) & theme(plot.background = element_blank())
ggsave('graph/fig2d_RACS_pcoa_scatterplot.pdf', width = 11.7, height = 3.2)

# figS3b PCoA of viral community composition (bray-curtis) ------------------------------------------------------------
vdata = readRDS('data/virome_relab.rds')
# Stage-specific cross-sectional analyses
df_pcoa = c(); contr = c()
for (t in c('T1','T2','T3')){
  set.seed(1234)
  vdata_t = vdata %>% filter(period==t)
  vdist_t = vegdist(vdata_t %>% select(contains('contig')), 'bray')
  group_test = adonis2(vdist_t~group, data=vdata_t, permutations = 999, parallel = 8)
  R2_group = group_test$R2[1]
  pv_group = group_test$`Pr(>F)`[1]
  cat(sprintf('%s: adonis R2 for preterm = %.3f, P = %.3f\n', t, R2_group, pv_group))
  pcoa = cmdscale(vdist_t, k = 3, eig = TRUE)
  colnames(pcoa$points) = c('PCoA1', 'PCoA2', 'PCoA3')
  df_pcoa[[t]] = cbind(vdata_t %>% select(id, period, group), pcoa$points[,1:3])
  contr[[t]] = pcoa$eig / sum(pcoa$eig)
}
# T1: adonis R2 for preterm = 0.011, P = 0.243
# T2: adonis R2 for preterm = 0.012, P = 0.112
# T3: adonis R2 for preterm = 0.010, P = 0.381

# plotting
col_group = colorspace::lighten(c('#7eabcb','#f591b6'), amount = 0.1)
col_period = c('T1'='#f5d89aDD','T2'='#9bd7c7DD','T3'='#bce0f7DD')

p1 = ggplot(df_pcoa[[1]], aes(x=PCoA1, y=PCoA2))+
  facet_wrap(~period)+
  stat_ellipse(aes(fill=group, color=group), geom = "polygon",level = 0.95,
               linetype = 2, linewidth=0.3, alpha = 0.1)+
  geom_point(aes(color = group), size=1.1, shape = 16)+
  annotate('text', x=-0.59, y=0.33, parse=TRUE, size=3.5, hjust=0,
           label=sprintf("R^2 == %.3f* ','~~italic(P) == %.3f", 0.011, 0.243))+
  scale_color_manual(values=col_group)+
  scale_fill_manual(values=col_group)+
  scale_x_continuous(limits = c(-0.6, 0.6), expand = c(0,0.02))+
  scale_y_continuous(limits = c(-0.38, 0.35), expand = c(0,0.02), breaks=seq(-0.3,0.3,0.3))+
  labs(x = sprintf('Bray-Curtis PCoA1 (%.1f%%)', contr[[1]][1]*100),
       y = sprintf('Bray-Curtis PCoA2 (%.1f%%)', contr[[1]][2]*100))+
  theme_bw()+
  theme(panel.grid = element_blank(),
        panel.background = element_blank(),
        strip.text = element_text(size = 10),
        strip.background = element_rect(fill = col_period[1]),
        axis.title = element_text(size = 10, color = "black"),
        axis.text = element_text(size = 9, color = 'black'),
        legend.position = c(0,0), legend.justification = c(0, 0),
        legend.key.size = unit(12, "pt"),
        legend.key.spacing = unit(1,'mm'),
        legend.title = element_blank(), 
        legend.text = element_text(size=8), 
        legend.margin = margin(0.8,0.8,0.8,0.8,'mm'),
        legend.background = element_rect(fill='transparent'))

p2 = ggplot(df_pcoa[[2]], aes(x=PCoA1, y=PCoA2))+
  facet_wrap(~period)+
  stat_ellipse(aes(fill=group, color=group), geom = "polygon",level = 0.95,
               linetype = 2, linewidth=0.3, alpha = 0.1)+
  geom_point(aes(color = group), size=1.1, shape = 16)+
  annotate('text',x=-0.59, y=0.33, parse=TRUE, size=3.5, hjust=0,
           label=sprintf("R^2 == %.3f* ','~~italic(P) == %.3f", 0.012, 0.112))+
  scale_color_manual(values=col_group)+
  scale_fill_manual(values=col_group)+
  scale_x_continuous(limits = c(-0.6, 0.6), expand = c(0,0.02))+
  scale_y_continuous(limits = c(-0.35, 0.35), expand = c(0,0.02), breaks=seq(-0.3,0.3,0.3))+
  labs(x = sprintf('Bray-Curtis PCoA1 (%.1f%%)', contr[[2]][1]*100), 
       y = sprintf('Bray-Curtis PCoA2 (%.1f%%)', contr[[2]][2]*100))+
  theme_bw()+
  theme(panel.grid = element_blank(),
        panel.background = element_blank(),
        strip.text = element_text(size = 10),
        strip.background = element_rect(fill = col_period[2]),
        axis.title = element_text(size = 10, color = "black"),
        axis.text = element_text(size = 9, color = 'black'),
        legend.position = 'none')

p3 = ggplot(df_pcoa[[3]], aes(x=PCoA1, y=PCoA2))+
  facet_wrap(~period)+
  stat_ellipse(aes(fill=group, color=group), geom = "polygon",level = 0.95,
               linetype = 2, linewidth=0.3, alpha = 0.1)+
  geom_point(aes(color = group), size=1.1, shape = 16)+
  annotate('text', x=-0.59, y=0.33, parse=TRUE, size=3.5, hjust=0,
           label=sprintf("R^2 == '%.3f'* ','~~italic(P) == %.3f", 0.010, 0.381))+
  scale_color_manual(values=col_group)+
  scale_fill_manual(values=col_group)+
  scale_x_continuous(limits = c(-0.6, 0.63), expand = c(0,0.02))+
  scale_y_continuous(limits = c(-0.35, 0.35), expand = c(0,0.02), breaks=seq(-0.3,0.3,0.3))+
  labs(x = sprintf('Bray-Curtis PCoA1 (%.1f%%)', contr[[3]][1]*100), 
       y = sprintf('Bray-Curtis PCoA2 (%.1f%%)', contr[[3]][2]*100))+
  theme_bw()+
  theme(panel.grid = element_blank(),
        panel.background = element_blank(),
        strip.text = element_text(size = 10),
        strip.background = element_rect(fill = col_period[3]),
        axis.title = element_text(size = 10, color = "black"),
        axis.text = element_text(size = 9, color = 'black'),
        legend.position = 'none')


# Temporal shifts across pregnancy
vdist = vegdist(vdata %>% select(contains('contig')), 'bray')
pcoa = cmdscale(vdist, k = 3, eig = TRUE)
# statistical testing # permutations within individuals
ctrl_all <- how(nperm = 999, plots = Plots(strata = as.factor(vdata$id), type = "none"), within = Within(type = "free"))
period_test = adonis2(vdist~period, data=vdata, permutations = ctrl_all, parallel = 8)
R2_time = period_test$R2[1]
pv_time = period_test$`Pr(>F)`[1]

# plotting
col_period = shades::saturation(c('T1'='#f5d89a','T2'='#9bd7c7','T3'='#bce0f7'), 0.6)
colnames(pcoa$points) = c('PCoA1', 'PCoA2', 'PCoA3')
df_pcoa = cbind(vdata %>% select(id, period, group), pcoa$points[,1:3])
contr = pcoa$eig / sum(pcoa$eig)
p4 = ggplot(df_pcoa, aes(x=PCoA1, y=PCoA2))+ 
  geom_point(aes(color = period), size=1.1, shape = 16)+
  stat_ellipse(aes(fill=period, color=period), geom = "polygon",level = 0.95,
               linetype = 2, linewidth=0.3, alpha = 0.1)+
  annotate('text', x=-0.59, y=0.33, parse=TRUE, size=3.5, hjust=0,
           label=sprintf("R^2 == '%.3f'* ','~~italic(P) < %.3f", R2_time, pv_time))+
  scale_color_manual(values=col_period)+
  scale_fill_manual(values=col_period)+
  scale_x_continuous(limits = c(-0.6, 0.63), expand = c(0,0.02))+
  scale_y_continuous(limits = c(-0.35, 0.35), expand = c(0,0.02), breaks=seq(-0.3,0.3,0.3))+
  labs(x = sprintf('Bray-Curtis PCoA1 (%.1f%%)', contr[1]*100), 
       y = sprintf('Bray-Curtis PCoA2 (%.1f%%)', contr[2]*100))+
  theme_bw()+
  theme(panel.grid = element_blank(),
        panel.background = element_blank(),
        axis.title = element_text(size = 10, color = "black"),
        axis.text = element_text(size = 9, color = 'black'),
        legend.position = c(0,0), legend.justification = c(0, 0),
        legend.key.size = unit(12, "pt"),
        legend.key.spacing = unit(1,'mm'),
        legend.title = element_blank(), 
        legend.text = element_text(size=8), 
        legend.margin = margin(1,1,1,1,'mm'),
        legend.background = element_rect(fill='transparent'))
p1|p2|p3|p4
ggsave('graph/figS3b_bray_pcoa_scatterplot.pdf', width = 11.7, height = 3.2)


# fig2f Data preprocessing for 'plot_fig2e.ipynb' -------------------------------------------
# core/common, Bacteriophage, family, 3 beta, 3 pv
df = read.xlsx('results/diff_contigs_preterm_mixed.xlsx')
abund_tab = read.xlsx('results_v1/virome_abundance_table.xlsx')
contig_info = fread('data/taxa_anno/final_assignments.csv') %>% 
  select(contig.id, TAXA, Family)
vname_sel = df %>% filter(pv_FDR<0.05) %>% pull(exposure) %>% unique()
df = df %>% filter(exposure %in% vname_sel) %>% 
  select(exposure, period, beta, pv_FDR) %>% 
  mutate(beta = pmax(pmin(beta, 3), -3)) %>% 
  tidyr::pivot_wider(id_cols = exposure, names_from = period, values_from = c(beta, pv_FDR)) %>% 
  rename(contig.id = exposure) %>% 
  left_join(abund_tab %>% select(contig.id, type)) %>% 
  left_join(contig_info) %>% 
  mutate(Family = clean_vcontact_name(Family)) %>% 
  mutate(Family = case_when(str_detect(Family, 'Caudoviricetes') ~ 'Caudoviricetes\nnovel families',
                            str_detect(Family, 'Duplodnaviria') ~ 'Duplodnaviria\nnovel families',
                            str_detect(Family, 'Unclassified') ~ 'Unclassified\nnovel families',
                            str_detect(Family, 'Unassigned') ~ 'Unassigned',
                            .default = Family)) %>% 
  rename(contig.taxon=TAXA, contig.family = Family)
# check data
table(df %>% select(contig.taxon, contig.family)) # no eukaryotic virus
taxon_order = c("Bacteriophage", "Unassigned")
family_order = names(sort(table(df$contig.family), decreasing = T))
df$contig.taxon = factor(df$contig.taxon, levels = taxon_order)
df$contig.family = factor(df$contig.family, levels = family_order)
df = df %>% arrange(contig.family, contig.taxon, desc(beta_T3))
write.xlsx(df, 'results/diff_contigs_preterm_circos.xlsx')

# correlation matrix
df_cor = read.xlsx('results/diff_contigs_correlation.xlsx')
df_cor = df_cor %>% filter(pv_FDR<0.001 & abs(rho)>0.3)
# hist(abs(df_cor$rho), breaks = 100)
write.xlsx(df_cor, 'results/diff_contigs_correlation_circos.xlsx')


# fig2g Intersection of differential viral contigs -------------------------------------
library(ggplot2)
library(ComplexUpset)
rlt_pool = read.xlsx('results/diff_contigs_preterm_mixed.xlsx')
rlt_pool = rlt_pool %>% filter(pv_FDR < 0.05) %>% rename(contig.id=exposure)
table(rlt_pool$period)

df = rlt_pool %>% 
  reshape2::dcast(contig.id~period, value.var = 'pv') %>% 
  mutate(T1 = NA, .before = T2) %>% 
  mutate(across(T1:T3, ~!is.na(.x)))
upset(df, c('T1','T2', 'T3'),
      base_annotations=list(
        'Intersection size'=intersection_size(
          fill = '#8BA8B7', bar_number_threshold = 1, size = 3.3, width = 0.5,
        )+
          scale_y_continuous(expand = c(0,0), limits = c(0,39))+
          theme_classic()+
          theme(axis.title.x = element_blank(),
                axis.text.x = element_blank(),
                axis.ticks.x = element_blank())
      ),
      set_sizes=(
        upset_set_size(geom = geom_bar(fill='#8BA8B7'))+
          geom_text(aes(label=after_stat(count)), hjust=1, stat='count', size=3.3)+
          scale_y_reverse(expand = c(0,0), limits = c(39,0))+
          theme_classic()+
          theme(axis.title.y = element_blank(),
                axis.text.y = element_blank(),
                axis.ticks.y = element_blank(),
                axis.line.y = element_blank())
      ),
      matrix=(
        intersection_matrix(
          geom=geom_point(size=3.5),
          segment=geom_segment(linewidth=0.9, color='#586C7F'),
          outline_color=list(active='transparent', inactive='transparent')
        )+
          scale_color_manual(values=c('TRUE'='#586C7F', 'FALSE'='#dddee0'),
                             guide = NULL)
      ),
      stripes=upset_stripes(
        geom=geom_segment(linewidth=12),
        colors=c('#586C7F26','transparent')
      ),
      themes = upset_default_themes(axis.title = element_blank(),
                                    axis.text.y = element_text(color='black'),
                                    panel.grid = element_blank(),
                                    plot.margin = margin(0,0,0,0,'mm')),
      height_ratio = 0.6,
      width_ratio=0.5
)
ggsave('graph/fig2f_diff_contigs_upsetplot.pdf', width = 4.2, height = 3.5)


# fig2h Gestational age-explained variance ------------------------------------------------------------------
load('results/random_virus_explained_R2.rdata')
pv = sum(R2_random>R2_original)/length(R2_random) # 0

# plotting
df = data.frame(R2_random)
ggplot(df, aes(x=R2_random))+
  geom_density(color="#006080", fill="#006080", alpha=0.1)+
  geom_vline(xintercept = R2_original, linetype=2, color='#8f2d56')+
  scale_x_continuous(expand = c(0,0), limits = c(0.003, 0.103))+
  scale_y_continuous(expand = c(0,1))+
  annotate('text', x=R2_original-0.015, y=68,
           label=sprintf("R^2 == %.4f", R2_original), parse=TRUE)+
  annotate('text', x=R2_original-0.015, y=60,
           label=expression(paste(italic(P)," < 0.0001")))+
  labs(x=expression(paste("Explained variation (", R^2, ")")), y='Probability density')+
  theme_classic()+
  theme(plot.margin = margin(1,2,1,1,'mm'),
        axis.title = element_text(size = 11, color = "black"),
        axis.text = element_text(size = 9, color = "black"))
ggsave('graph/fig2g_random_virus_explained_R2.pdf', width = 3.5, height = 2.5)

# figS3c Alpha diversity by PTB subtype -----
library(lme4); library(lmerTest); library(pbkrtest)
# Shanno index
df$shanno_virus = RNOmni::RankNorm(df$shanno_virus, k = 3/8)
df_preterm = df %>% filter(group=='Preterm' & !is.na(reason_preterm))
fit0 = lmer(shanno_virus~(1|id)+reason_preterm+period+age+BMI_prep+parity+smk+drk+no_inflam_prep+cat_carbo+cat_meat+cat_egg+cat_dairy+cat_vege+cat_fruit+transit_grp2, 
            data = df_preterm, REML = F)
summary(fit0)
fit1 = lmer(shanno_virus~(1|id)+reason_preterm*period+age+BMI_prep+parity+smk+drk+no_inflam_prep+cat_carbo+cat_meat+cat_egg+cat_dairy+cat_vege+cat_fruit+transit_grp2, 
            data = df_preterm, REML = F)
anova(fit0, fit1, type=2, ddf="Kenward-Roger") #INT 0.5888

df_trend = df_preterm %>% mutate(period = as.numeric(str_remove(period, 'T')))
fit = lmer(shanno_virus~(1|id)+period+age+BMI_prep+parity+smk+drk+no_inflam_prep+cat_carbo+cat_meat+cat_egg+cat_dairy+cat_vege+cat_fruit+transit_grp2, 
           data = df_trend %>% filter(reason_preterm=='Iatrogenic'), REML = F)
summary(fit) # INT 0.72440
fit = lmer(shanno_virus~(1|id)+period+age+BMI_prep+parity+smk+drk+no_inflam_prep+cat_carbo+cat_meat+cat_egg+cat_dairy+cat_vege+cat_fruit+transit_grp2, 
           data = df_trend %>% filter(reason_preterm=='Spontaneous'), REML = F)
summary(fit) #INT 0.88438

df_T2 = df_preterm; df_T2$period = relevel(factor(df_T2$period), ref='T2')
fit = lmer(shanno_virus~(1|id)+period+age+BMI_prep+parity+smk+drk+no_inflam_prep+cat_carbo+cat_meat+cat_egg+cat_dairy+cat_vege+cat_fruit+transit_grp2, 
           data = df_T2 %>% filter(reason_preterm=='Iatrogenic'), REML = F)
summary(fit) #INT T1T2 0.2649, T1T3 0.6727, T2T3 0.4541
fit = lmer(shanno_virus~(1|id)+period+age+BMI_prep+parity+smk+drk+no_inflam_prep+cat_carbo+cat_meat+cat_egg+cat_dairy+cat_vege+cat_fruit+transit_grp2, 
           data = df_T2 %>% filter(reason_preterm=='Spontaneous'), REML = F)
summary(fit) #INT T1T2 0.321995, T1T3 0.706651, T2T3 0.443678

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
           label=expression(paste(italic('P'),'-trend=0.724')))+
  annotate('text', x = 2, y = 4.3, size = 3.35,
           label=expression(paste(italic('P'),'-trend=0.884')))+
  annotate('text', x = 1.5, y = 5, size = 3.35,
           label=expression(paste(italic('P'),'-interaction=0.589')))+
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
fit0 = lmer(richness_virus~(1|id)+reason_preterm+period+age+BMI_prep+parity+smk+drk+no_inflam_prep+cat_carbo+cat_meat+cat_egg+cat_dairy+cat_vege+cat_fruit+transit_grp2, 
            data = df_preterm, REML = F)
summary(fit0)
fit1 = lmer(richness_virus~(1|id)+reason_preterm*period+age+BMI_prep+parity+smk+drk+no_inflam_prep+cat_carbo+cat_meat+cat_egg+cat_dairy+cat_vege+cat_fruit+transit_grp2, 
            data = df_preterm, REML = F)
anova(fit0, fit1, type=2, ddf="Kenward-Roger") #INT 0.2347

df_trend = df_preterm %>% mutate(period = as.numeric(str_remove(period, 'T')))
fit = lmer(richness_virus~(1|id)+period+age+BMI_prep+parity+smk+drk+no_inflam_prep+cat_carbo+cat_meat+cat_egg+cat_dairy+cat_vege+cat_fruit+transit_grp2, 
           data = df_trend %>% filter(reason_preterm=='Iatrogenic'), REML = F)
summary(fit) # INT 0.1207
fit = lmer(richness_virus~(1|id)+period+age+BMI_prep+parity+smk+drk+no_inflam_prep+cat_carbo+cat_meat+cat_egg+cat_dairy+cat_vege+cat_fruit+transit_grp2, 
           data = df_trend %>% filter(reason_preterm=='Spontaneous'), REML = F)
summary(fit) #INT 0.20174

df_T2 = df_preterm; df_T2$period = relevel(factor(df_T2$period), ref='T2')
fit = lmer(richness_virus~(1|id)+period+age+BMI_prep+parity+smk+drk+no_inflam_prep+cat_carbo+cat_meat+cat_egg+cat_dairy+cat_vege+cat_fruit+transit_grp2, 
           data = df_preterm %>% filter(reason_preterm=='Iatrogenic'), REML = F)
summary(fit) #INT T1T2 0.1405, T1T3 0.1056, T2T3 0.9098
fit = lmer(richness_virus~(1|id)+period+age+BMI_prep+parity+smk+drk+no_inflam_prep+cat_carbo+cat_meat+cat_egg+cat_dairy+cat_vege+cat_fruit+transit_grp2, 
           data = df_preterm %>% filter(reason_preterm=='Spontaneous'), REML = F)
summary(fit) #INT T1T2 0.00282, T1T3 0.05390, T2T3 0.12744

# *<0.05, **<0.01
col_reason = c("#7570b3", "#e6ab02")
col_period = shades::saturation(c('T1'='#f5d89a','T2'='#9bd7c7','T3'='#bce0f7'), 0.52)
p2 = ggplot(df_preterm, aes(x=reason_preterm, y=richness_virus, fill = period, color=period))+
  geom_boxplot(position = position_dodge(width=0.7), width=0.55, alpha=0.2, 
               outlier.shape = NA)+
  geom_signif(xmin = c(0.767, 1, 0.767, 1.767, 2, 1.767),
              xmax = c(1, 1.233, 1.233, 2, 2.233, 2.233),
              y_position = c(2.7, 2.9, 3.5, 2.7, 2.9, 3.4),
              annotations = c("NS", "NS", "NS", "**", "NS", "NS"),
              tip_length=0.008, size=0.35, textsize = 2.65, color='black')+
  annotate('text', x = 1, y = 4.3, size = 3.35,
           label=expression(paste(italic('P'),'-trend=0.121')))+
  annotate('text', x = 2, y = 4.3, size = 3.35,
           label=expression(paste(italic('P'),'-trend=0.202')))+
  annotate('text', x = 1.5, y = 5, size = 3.35,
           label=expression(paste(italic('P'),'-interaction=0.235')))+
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
ggsave('graph/figS3c_alphadiv_Iatrogenic_vs_Spontaneous_boxplot.pdf', width = 6, height = 2.5)

# figS3d Beta diversity by PTB subtype -----
vdata = readRDS('data/virome_relab.rds')
vdata = vdata %>% left_join(add_info %>% select(id, reason_preterm)) %>% 
  relocate(reason_preterm, .after = group)
vdata_preterm = vdata %>% filter(group=='Preterm' & !is.na(reason_preterm))

# Stage-specific cross-sectional analyses
df_pcoa = c(); contr = c()
for (t in c('T1','T2','T3')){
  set.seed(1234)
  vdata_t = vdata_preterm %>% filter(period==t)
  vdist_t = vegdist(vdata_t %>% select(contains('contig')), 'robust.aitchison')
  group_test = adonis2(vdist_t~reason_preterm, data=vdata_t, permutations = 999, parallel = 8)
  R2_group = group_test$R2[1]
  pv_group = group_test$`Pr(>F)`[1]
  cat(sprintf('%s: adonis R2 for preterm type = %.3f, P = %.3f\n', t, R2_group, pv_group))
  pcoa = cmdscale(vdist_t, k = 3, eig = TRUE)
  colnames(pcoa$points) = c('PCoA1', 'PCoA2', 'PCoA3')
  df_pcoa[[t]] = cbind(vdata_t %>% select(id, period, reason_preterm), pcoa$points[,1:3])
  contr[[t]] = pcoa$eig / sum(pcoa$eig)
}
# T1: adonis R2 for preterm type = 0.020, P = 0.660
# T2: adonis R2 for preterm type = 0.020, P = 0.678
# T3: adonis R2 for preterm type = 0.020, P = 0.633

# plotting
col_group = c("#7570b3", "#e6ab02")
col_period = c('T1'='#f5d89aDD','T2'='#9bd7c7DD','T3'='#bce0f7DD')

p1 = ggplot(df_pcoa[[1]], aes(x=PCoA1, y=PCoA2))+
  facet_wrap(~period)+
  stat_ellipse(aes(fill=reason_preterm, color=reason_preterm), geom = "polygon",level = 0.95,
               linetype = 2, linewidth=0.3, alpha = 0.1)+
  geom_point(aes(color = reason_preterm), size=1.1, shape = 16)+
  annotate('text', x=-49.5, y=47, parse=TRUE, size=3.5, hjust=0,
           label=sprintf("R^2 == '%.3f'* ','~~italic(P) == '%.3f'", 0.020, 0.660))+
  scale_color_manual(values=col_group)+
  scale_fill_manual(values=col_group)+
  scale_x_continuous(limits = c(-50, 50), expand = c(0,2))+
  scale_y_continuous(limits = c(-50, 50), expand = c(0,2))+
  labs(x = sprintf('PCoA1 (%.1f%%)', contr[[1]][1]*100), 
       y = sprintf('PCoA2 (%.1f%%)', contr[[1]][2]*100))+
  theme_bw()+
  theme(panel.grid = element_blank(),
        panel.background = element_blank(),
        strip.text = element_text(size = 10),
        strip.background = element_rect(fill = col_period[1]),
        axis.title = element_text(size = 10, color = "black"),
        axis.text = element_text(size = 9, color = 'black'),
        legend.position = c(0,0), legend.justification = c(0, 0),
        legend.key.size = unit(12, "pt"),
        legend.key.spacing = unit(1,'mm'),
        legend.title = element_blank(), 
        legend.text = element_text(size=8), 
        legend.margin = margin(0.8,0.8,0.8,0.8,'mm'),
        legend.background = element_rect(fill='transparent'))

p2 = ggplot(df_pcoa[[2]], aes(x=PCoA1, y=PCoA2))+
  facet_wrap(~period)+
  stat_ellipse(aes(fill=reason_preterm, color=reason_preterm), geom = "polygon",level = 0.95,
               linetype = 2, linewidth=0.3, alpha = 0.1)+
  geom_point(aes(color = reason_preterm), size=1.1, shape = 16)+
  annotate('text', x=-49.5, y=47, parse=TRUE, size=3.5, hjust=0,
           label=sprintf("R^2 == '%.3f'* ','~~italic(P) == '%.3f'", 0.020, 0.678))+
  scale_color_manual(values=col_group)+
  scale_fill_manual(values=col_group)+
  scale_x_continuous(limits = c(-50, 50), expand = c(0,2))+
  scale_y_continuous(limits = c(-51, 50), expand = c(0,2))+
  labs(x = sprintf('PCoA1 (%.1f%%)', contr[[2]][1]*100), 
       y = sprintf('PCoA2 (%.1f%%)', contr[[2]][2]*100))+
  theme_bw()+
  theme(panel.grid = element_blank(),
        panel.background = element_blank(),
        strip.text = element_text(size = 10),
        strip.background = element_rect(fill = col_period[2]),
        axis.title = element_text(size = 10, color = "black"),
        axis.text = element_text(size = 9, color = 'black'),
        legend.position = 'none')

p3 = ggplot(df_pcoa[[3]], aes(x=PCoA1, y=PCoA2))+
  facet_wrap(~period)+
  stat_ellipse(aes(fill=reason_preterm, color=reason_preterm), geom = "polygon",level = 0.95,
               linetype = 2, linewidth=0.3, alpha = 0.1)+
  geom_point(aes(color = reason_preterm), size=1.1, shape = 16)+
  annotate('text', x=-49.5, y=47, parse=TRUE, size=3.5, hjust=0,
           label=sprintf("R^2 == '%.3f'* ','~~italic(P) == '%.3f'", 0.020, 0.633))+
  scale_color_manual(values=col_group)+
  scale_fill_manual(values=col_group)+
  scale_x_continuous(limits = c(-50, 50), expand = c(0,2))+
  scale_y_continuous(limits = c(-50, 50), expand = c(0,2))+
  labs(x = sprintf('PCoA1 (%.1f%%)', contr[[3]][1]*100), 
       y = sprintf('PCoA2 (%.1f%%)', contr[[3]][2]*100))+
  theme_bw()+
  theme(panel.grid = element_blank(),
        panel.background = element_blank(),
        strip.text = element_text(size = 10),
        strip.background = element_rect(fill = col_period[3]),
        axis.title = element_text(size = 10, color = "black"),
        axis.text = element_text(size = 9, color = 'black'),
        legend.position = 'none')

# Temporal shifts across pregnancy
vdist = vegdist(vdata_preterm %>% select(contains('contig')), 'robust.aitchison')
pcoa = cmdscale(vdist, k = 3, eig = TRUE)
set.seed(1234)
# statistical testing # permutations within individuals
ctrl_all <- how(nperm = 999, plots = Plots(strata = as.factor(vdata_preterm$id), type = "none"), within = Within(type = "free"))
period_test = adonis2(vdist~period, data=vdata_preterm, permutations = ctrl_all, parallel = 8)
R2_time = period_test$R2[1]
pv_time = period_test$`Pr(>F)`[1]
# plotting
col_period = shades::saturation(c('T1'='#f5d89a','T2'='#9bd7c7','T3'='#bce0f7'), 0.6)
colnames(pcoa$points) = c('PCoA1', 'PCoA2', 'PCoA3')
df_pcoa = cbind(vdata_preterm %>% select(id, period, reason_preterm), pcoa$points[,1:3])
contr = pcoa$eig / sum(pcoa$eig)
p4 = ggplot(df_pcoa, aes(x=PCoA1, y=PCoA2))+ 
  geom_point(aes(color = period), size=1.1, shape = 16)+
  stat_ellipse(aes(fill=period, color=period), geom = "polygon",level = 0.95,
               linetype = 2, linewidth=0.3, alpha = 0.1)+
  annotate('text', x=-49.5, y=47, parse=TRUE, size=3.5, hjust=0,
           label=sprintf("R^2 == '%.3f'* ','~~italic(P) < %.3f", R2_time, pv_time))+
  scale_color_manual(values=col_period)+
  scale_fill_manual(values=col_period)+
  scale_x_continuous(limits = c(-50, 50), expand = c(0,2))+
  scale_y_continuous(limits = c(-50, 50), expand = c(0,2))+
  labs(x = sprintf('PCoA1 (%.1f%%)', contr[1]*100), 
       y = sprintf('PCoA2 (%.1f%%)', contr[2]*100))+
  theme_bw()+
  theme(panel.grid = element_blank(),
        panel.background = element_blank(),
        axis.title = element_text(size = 10, color = "black"),
        axis.text = element_text(size = 9, color = 'black'),
        legend.position = c(0,0), legend.justification = c(0, 0),
        legend.key.size = unit(12, "pt"),
        legend.key.spacing = unit(1,'mm'),
        legend.title = element_blank(), 
        legend.text = element_text(size=8), 
        legend.margin = margin(1,1,1,1,'mm'),
        legend.background = element_rect(fill='transparent'))
(p1|p2|p3|p4) & theme(plot.background = element_blank())
ggsave('graph/figS3d_RACS_pcoa_Iatrogenic_vs_Spontaneous_scatterplot.pdf', width = 11.7, height = 3.2)


# figS3e Differential viral family analyses ------------------------------------------
library(ggforce)
df = read.xlsx('results/diff_virus_family_preterm_arcsinz_01.xlsx')
df = df %>% 
  select(exposure, period, beta, lci, uci, pv, TAXA, prevalence, mean_abund) %>% 
  group_by(period) %>% 
  mutate(pv_FDR = p.adjust(pv, 'BH'), pv_FWER = p.adjust(pv, 'bonferroni'), .after = pv) %>% 
  ungroup()
# FDR<0.05 at at least one period
vlist = df %>% filter(pv_FDR < 0.05) %>% pull(exposure) %>% unique()
v_order = df %>% filter(pv_FDR < 0.05) %>% arrange(beta) %>% 
  pull(exposure) %>% unique() %>% clean_vcontact_name()
df = df %>% filter(exposure %in% vlist) %>% mutate(exposure = clean_vcontact_name(exposure))
df$exposure = factor(df$exposure, levels = v_order)
# background color
bg_data <- df %>% group_by(TAXA) %>% distinct(exposure) %>%
  arrange(exposure, .by_group = TRUE) %>%
  mutate( xmin = row_number() - 0.5, xmax = row_number() + 0.5 ) %>%
  filter(row_number() %% 2 == 0) %>%
  ungroup()

col_period = shades::saturation(c('T1'='#f5d89a','T2'='#9bd7c7','T3'='#bce0f7'), 0.5)
col_taxon = c('#E65C33', '#5C6B75')
ggplot(df, aes(x=exposure,y = beta, color = period))+
  facet_manual(~TAXA, scales = "free_x", design = "AB", widths = c(12,10),
               strip = strip_themed(background_x = elem_list_rect(fill = col_taxon)))+
  geom_rect(data = bg_data, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
            fill = "grey95", alpha = 0.6, inherit.aes = FALSE)+
  geom_hline(yintercept = 0, color = 'grey50', lty = 2)+
  geom_point(position = position_dodge(width = 0.75), size = 2, shape=15)+
  geom_errorbar(aes(ymax=uci,ymin=lci), position = position_dodge(width = 0.75), width=0.3, linewidth=0.4)+
  scale_color_manual(values = col_period)+
  geom_text(aes(label = ifelse(pv_FDR < 0.05, '*', NA), group = period, alpha = "FDR < 0.05"), 
            vjust = 0.75, position = position_dodge(width = 0.75), size = 3.5, color = 'black')+
  scale_alpha_manual(values = c("FDR < 0.05" = 1), name = NULL)+ 
  guides(
    color = guide_legend(order = 1),
    alpha = guide_legend(override.aes = list(label = "*", size = 4, color = "black", vjust = 0.4), 
                         order = 2, theme = theme(legend.text = element_text(margin = margin(0,0,0,0,'mm'))))
  )+
  labs(y='Coefficients (95% CIs)')+
  theme_bw(base_line_size = 0.5)+
  theme(axis.title.x = element_blank(),
        axis.title.y = element_text(size = 10, color = "black", 
                                    vjust = 1.9, hjust = 0.5, angle = 90),
        axis.text.x = element_text(size = 10, color = "black", angle = -40, hjust=0), 
        axis.text.y = element_text(size = 9, color = "grey10", 
                                   vjust = 0.5, hjust = 0.5, angle = 0),
        axis.ticks.length = unit(1.5, 'mm'),
        panel.grid= element_line(linetype = 2), 
        legend.title = element_blank(), legend.position = 'right',
        legend.spacing = unit(-3.9, 'mm'), legend.background = element_blank(),
        strip.text = element_text(size = 10, color = 'white', face = 'bold'),
        plot.margin = margin(1,10,1,1,'mm'))
ggsave('graph/figS3e_diff_virus_family.pdf', width = 9, height = 3.8)


# figS4a/S4b Longitudinal temporal trends -------------------------------------------
library(latrend)
vdata = readRDS('data/virome_asinsqrtz_relab.rds')
hostinfo = fread('data/hostinfo_iphop.txt')
id_info = readRDS('data/id_cov_long.rds')
# differential viral contigs and predicted bacterial hosts
rlt_pool = read.xlsx('results/diff_contigs_preterm_mixed.xlsx')
rlt_pool = rlt_pool %>% filter(pv_FDR < 0.05) %>% rename(contig.id=exposure)
vlist = unique(rlt_pool %>% pull(contig.id))  # 38 viral contigs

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
kmlMethod = lcMethodKML(response = "value", nClusters = 3, nbRedrawing = 25)
kmlMethods = lcMethods(kmlMethod, nClusters = 1:10)
model = latrendBatch(kmlMethods, data = trend_data)

plotMetric(model, c("ASW", "BIC", "WMAE","WRSS"))+
  ggplot2::facet_wrap(~Metric, scales = "free_y", nrow = 1)+
  geom_vline(xintercept = 3, linetype=2, color='darkblue')+
  theme_bw()+
  labs(x = 'The number of clusters')
# ggsave('graph/figS4a_kml_cluster_bestK.pdf', width = 9, height = 2.5)

best_fit = subset(model, nClusters == 3, drop = TRUE)
# plot(best_fit)
cluster_traj = clusterTrajectories(best_fit)
cluster = data.frame(ID = ids(best_fit), Cluster = trajectoryAssignments(best_fit)) %>% 
  left_join(unique(trend_data %>% select(ID, ft_name)))

# plotting
df = trend_data %>% left_join(cluster)
cluster_label = paste0(paste0('Cluster ',1:3), ' (n=',table(df$Cluster)/3,')')
names(cluster_label) = c('A','B','C')
class_col = c('#dd4f19','#3F5D7D','#1e996a')
p1 = ggplot(df, aes(x = time, y = value))+
  facet_wrap(.~Cluster, labeller = labeller(Cluster=cluster_label), nrow = 1) +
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
  left_join(hostinfo %>% select(ft_name=contig.id, genus)) %>% 
  group_by(Cluster, genus) %>% 
  summarise(count=n())
glist = host_prop %>% group_by(genus) %>% summarise(count=sum(count)) %>% 
  arrange(desc(count)) %>% pull(genus)
glist=glist[!is.na(glist)]
host_prop = host_prop %>% mutate(host=ifelse(!is.na(genus)&(genus %in% glist), 
                                             str_remove(genus, 'g__'), 'Unassigned'))
glist = c(str_remove(glist, 'g__'), 'Unassigned')
host_prop$host = factor(host_prop$host, levels = rev(glist))
host_col = c( "#F08A24", "#A02A7D", "#F5A9A9", "#F3E5AB", "#7ABD7E",
              "#B39EB5", "#FF6347", "#5F9EA0", "#D8BFD8", "#6495ED",'grey90')
host_prop$Cluster = case_match(host_prop$Cluster, 'A'~'Cluster 1',
                               'B'~'Cluster 2','C'~'Cluster 3')
p2 = ggplot(host_prop, aes(x=Cluster, y = count, fill = host))+
  geom_bar(stat="identity", position='fill', width = 0.7)+
  scale_fill_manual(limits = glist, values = host_col)+
  labs(x='', y='Proportions', fill='Bacterial hosts')+
  guides(fill = guide_legend(nrow = 2))+
  theme_bw() +
  theme(panel.grid= element_blank(),
        legend.position = 'bottom',
        legend.text = element_text(face = "italic", size=9),
        legend.key.size = unit(2.1,'mm'),
        legend.title = element_text(hjust=0.5, size = 10),
        axis.title.y = element_text(size=12),
        axis.text.y = element_text(color='black'),
        axis.text.x = element_text(size = 10, color = 'black', hjust = 1, angle=30))
p1 + p2 + plot_layout(widths = c(3.5, 1), guides = 'collect')+
  plot_annotation(theme = theme(legend.position = "bottom"))
ggsave('graph/figS4b_kml_cluster_virus_contig_asinz.pdf', width = 7.8, height = 3.5)
