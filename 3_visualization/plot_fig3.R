##############################################################################
# Visualization and statistical testing for Figure 3 and Figure S4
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
library(cowplot)
library(gridExtra)
library(patchwork)
source('help_func.R')
select = dplyr::select

# fig3a Predicted bacterial host distribution -------------------------------------------------------
hostinfo = fread('data/hostinfo_iphop.txt')
vname = readRDS('data/virome_mixed_relab.rds')
vname = names(vname %>% select(contains('contig')))
# Merging complex taxonomic groups
hostinfo = hostinfo %>% filter(contig.id %in% vname) %>% 
  select(contig.id, phylum:family, genus=genus2) %>% 
  mutate(phylum = case_when(str_detect(phylum, 'Bacillota')~'p__Bacillota/_A/_C', TRUE~phylum))
taxon_level = names(hostinfo)[-1]
# Count frequencies
df = c()
for (i in taxon_level){
  tmp = hostinfo %>% select_at(i)
  names(tmp) = 'name'
  tmp = tmp %>% group_by(name) %>% summarise(count=n()) %>% arrange(desc(count)) %>% ungroup()
  name_sel = head(tmp$name, 5)
  tmp = tmp %>% mutate(name = ifelse(name %in% name_sel, name, 'Other hosts')) %>% 
    group_by(name) %>% summarise(count = sum(count)) %>% ungroup()
  tmp = tmp %>% left_join(data.frame(name=c(name_sel, "Other hosts"), top=paste0('top',1:6)))
  df = rbind(df, cbind(taxon = str_to_sentence(i), tmp))
}
df$taxon = factor(df$taxon, levels = str_to_sentence(taxon_level))
df$top = factor(df$top, levels = paste0('top',6:1))
df = df %>% mutate(name = str_remove(name, '^.__')) %>% arrange(taxon, top)

col_top = c('#8ECAE6', '#219EBC', '#FFB703', '#FB8500', '#4D908E', 'grey88')
p1 = ggplot(df, aes(x=taxon, y=count, fill=top))+
  geom_col(position = "fill", width = 0.7)+
  scale_y_continuous(breaks = seq(0, 1, 0.25), labels = seq(0,100,25), expand = c(0,0))+
  labs(y='Predicted bacterial host (%)')+
  scale_fill_manual(values = rev(col_top))+
  theme_classic(base_line_size = 0.5)+
  theme(axis.title.x = element_blank(),
        axis.title.y = element_text(size = 14, color = "black", 
                                    vjust = 1.9, hjust = 0.5, angle = 90),
        axis.text.x = element_text(size = 12, color = "black", angle = 30, hjust=1), 
        axis.text.y = element_text(size = 10, color = "grey10", 
                                   vjust = 0.5, hjust = 0.5, angle = 0),
        axis.ticks.length = unit(1.5, 'mm'), 
        legend.position = 'none')
# Plotting legend separately
legend_list = c()
for (taxon_i in unique(df$taxon)){
  name_list = df %>% filter(taxon==taxon_i) %>% arrange(desc(top)) %>% head(5)
  legend_plot = ggplot(name_list, aes(x = 1, y = count, fill = name)) +
    geom_col()+
    scale_fill_manual(values = col_top, limits=name_list$name) +
    labs(fill=name_list$taxon[1])+
    theme_void() +
    theme(legend.position = "right",
          legend.justification = c(0, 0.75),
          legend.box.just = "left",
          legend.text = element_text(face = "italic"))
  legend_list[[taxon_i]] = get_legend(legend_plot)
}
name_list = df %>% filter(taxon==taxon_i) %>% arrange(desc(top))
legend_plot = ggplot(name_list, aes(x = 1, y = count, fill = name)) +
  geom_col()+
  scale_fill_manual(values = col_top[6], limits=name_list$name[6]) +
  theme_void() +
  theme(legend.position = "right", legend.title = element_blank(),
        legend.justification = c(0, 0.75),
        legend.box.just = "left")
legend_list[['Others']] = get_legend(legend_plot)

layout <- "
AAABE
AAACF
AAADG
"
p1 + legend_list$Phylum+legend_list$Class+legend_list$Order + 
  legend_list$Family+legend_list$Genus+legend_list$Others +
  plot_layout(design = layout)&
  theme(legend.text = element_text(size=8), 
        legend.key.size = unit(1,'mm'),
        legend.title = element_text(size=9))
ggsave('graph/fig3a_virus_host_summary.pdf', width = 7.8, height = 5)

# fig3b/S4ab Alpha diversity correlations --------------------------------------------------------
library(ggpubr)
library(lme4); library(lmerTest); library(pbkrtest)
df = readRDS('data/id_cov_long.rds') %>% filter(!is.na(shanno_bact))

# Shannon index
df$shanno_virus = RNOmni::RankNorm(df$shanno_virus, k = 3/8)
df$shanno_bact = RNOmni::RankNorm(df$shanno_bact, k = 3/8)
fit0 = lmer(shanno_virus~(1|id)+shanno_bact+group+period+age+BMI_prep+smk+drk+no_inflam_prep, 
            data = df, REML = F)
summary(fit0) # not significant
fit1 = lmer(shanno_virus~(1|id)+shanno_bact*group+period+age+BMI_prep+smk+drk+no_inflam_prep, 
            data = df, REML = F)
anova(fit0, fit1, type=2, ddf="Kenward-Roger") #group inter 0.1983
fit2 = lmer(shanno_virus~(1|id)+shanno_bact*period+group+age+BMI_prep+smk+drk+no_inflam_prep, 
            data = df, REML = F)
anova(fit0, fit2, type=2, ddf="Kenward-Roger") #period inter 0.4818

ggplot(df, aes(shanno_bact, shanno_virus))+
  geom_point(alpha = 0.8, color = '#4DA8A0')+
  geom_smooth(method='lm', alpha = 0.3, color='#494574')+
  facet_grid(group~period)+
  scale_y_continuous(limits = c(-3, 3.8))+
  stat_cor(method = "spearman", color='black',
           r.accuracy = 0.001, p.accuracy = 0.001, 
           label.x = -2.5, label.y = 3.4 , show.legend = F, 
           cor.coef.name = "r", output.type = 'expression')+
  labs(x='Rank normalized Shanno index (bacterial genera)', y='Rank normalized Shanno index (viral contigs)')+
  theme_bw()+
  theme(
    strip.text = element_text(size = 9, color = 'black'),
    strip.background = element_rect(fill='grey95'),
    panel.grid= element_line(linetype = 2)
  )
ggsave('graph/figS4a_shanno_bact_virus.pdf', width = 6, height = 4)

# 丰富度
df$richness_virus = RNOmni::RankNorm(df$richness_virus, k = 3/8)
df$richness_bact = RNOmni::RankNorm(df$richness_bact, k = 3/8)
fit0 = lmer(richness_virus~(1|id)+richness_bact+group+period+age+BMI_prep+smk+drk+no_inflam_prep, 
            data = df, REML = F)
summary(fit0) # richness_bact pv=4.01e-10
fit1 = lmer(richness_virus~(1|id)+richness_bact*group+period+age+BMI_prep+smk+drk+no_inflam_prep, 
            data = df, REML = F)
anova(fit0, fit1, type=2, ddf="Kenward-Roger") #group inter 0.4758
fit2 = lmer(richness_virus~(1|id)+richness_bact*period+group+age+BMI_prep+smk+drk+no_inflam_prep, 
            data = df, REML = F)
anova(fit0, fit2, type=2, ddf="Kenward-Roger") #period inter 0.001457*

ggplot(df, aes(richness_bact, richness_virus))+
  geom_point(alpha = 0.8, color = '#4DA8A0')+
  geom_smooth(method='lm', alpha = 0.3, color='#494574')+
  facet_grid(group~period)+
  scale_y_continuous(limits = c(-3, 3.8))+
  stat_cor(method = "spearman", color='black',
           r.accuracy = 0.001, p.accuracy = 0.001, 
           label.x = -2.4, label.y = 3.4 , show.legend = F, 
           cor.coef.name = "r", output.type = 'expression')+
  labs(x='Rank normalized richness (bacterial genera)', y='Rank normalized richness (viral contigs)')+
  theme_bw()+
  theme(
    strip.text = element_text(size = 9, color = 'black'),
    strip.background = element_rect(fill='grey95'),
    panel.grid= element_line(linetype = 2)
  )
ggsave('graph/figS4b_richness_bact_virus.pdf', width = 6, height = 4)

# richness plotting main figure
col_period = c('T1'='#f5d89a','T2'='#9bd7c7','T3'='#bce0f7')
col_group = colorspace::lighten(c('#7eabcb','#f591b6'), amount = 0.1)
ggplot(df, aes(richness_bact, richness_virus))+
  geom_point(aes(color=group), alpha = 0.9, size = 1)+
  geom_smooth(method='lm', alpha = 0.3, color='#494574', linewidth = 0.6)+
  facet_wrap2(~period, strip = strip_themed(background_x= elem_list_rect(fill = col_period)))+
  scale_color_manual(values = col_group)+
  scale_x_continuous(limits = c(-3,3), expand = c(0,0.1), breaks = seq(-2,2,2))+
  scale_y_continuous(limits = c(-3,3.8))+
  stat_cor(method = "spearman", color='black', size = 3.3,
           r.accuracy = 0.001, p.accuracy = 0.001, 
           label.x = -2.3, label.y = 3.4 , show.legend = F, 
           cor.coef.name = "r", output.type = 'expression')+
  labs(x='Rank normalized richness (bacterial genera)', 
       y='Rank normalized richness\n(viral contigs)')+
  theme_bw()+
  theme(legend.key.size = unit(12, "pt"),
        legend.key.spacing = unit(0,'mm'),
        legend.title = element_blank(), 
        legend.text = element_text(size=8), 
        legend.position = c(0.935, 0.12),
        legend.background = element_blank(),
        panel.grid= element_line(linetype = 2),
        axis.ticks.length = unit(1.5, 'mm'),
        axis.title = element_text(size = 11, color = "black", vjust = 1.9),
        axis.text = element_text(size = 9, color = "black"),
        strip.text = element_text(size = 12, color = 'black'))
ggsave('graph/fig3b_richness_bact_virus_3period.pdf', width = 5.5, height = 2.3)

# fig3c Procrustes analysis ---------------------------------------------------------
vdata = readRDS('data/virome_relab.rds')
abund_tab = read.xlsx('results/virome_abundance_table.xlsx')
not_rare = abund_tab %>% filter(type!='Rare virus') %>% pull(contig.id)
bdata = readRDS('data/16s_relab.rds')
hostinfo = fread('data/hostinfo_iphop.txt')
binfo = fread('data/g_genus_new.txt')
# Keeping only matched bacterial and viral features
hostinfo = hostinfo %>% filter(contig.id %in% not_rare)
bname = intersect(hostinfo$genus2, binfo$genus2) %>% 
  intersect(binfo %>% filter(ID %in% names(bdata)) %>% pull(genus2))
vlist = hostinfo %>% filter(genus2 %in% bname) %>% pull(contig.id) %>% 
  intersect(names(vdata)) # 1499
blist = unique(binfo %>% filter(genus2 %in% bname) %>% pull(ID)) # 44

datac = vdata %>% left_join(bdata)
datac = datac[complete.cases(datac),]

# Procrustes analysis / mantel r
set.seed(9999)
vdist = vegdist(datac %>% select(all_of(vlist)), 'bray')
vpcoa = cmdscale(vdist, k = 2, eig = TRUE) 
bdist = vegdist(datac %>% select(all_of(blist)), 'bray')
bpcoa = cmdscale(bdist, k = 2, eig = TRUE)
mantelr = mantel(vdist, bdist, method = 'pearson', permutations = 9999, parallel = 6)
mantelr
proc = protest(X = vpcoa, Y = bpcoa, permutations = 9999, parallel = 6)
summary(proc); proc

df = rbind(cbind(datac %>% select(id, period, group), type='Virome', vpcoa$points),
           cbind(datac %>% select(id, period, group), type='Bacteriome', bpcoa$points))
names(df)[5:6] = c('PCoA1', 'PCoA2')
ggplot(df, aes(PCoA1, PCoA2, color = type))+
  geom_point(shape = 16, alpha = 0.8, size = 1)+
  scale_color_manual(values = c('#283618','#dda15e'))+
  scale_x_continuous(breaks = seq(-0.4, 0.4, 0.2))+
  labs(title=expression(paste("Procrustes correlation=0.162, ", italic("P"), "=0.001")))+
  theme_classic(base_line_size = 0.5)+
  theme(axis.text = element_text(color='black', size=9),
        plot.title = element_text(size = 8.6),
        legend.title = element_blank(),
        legend.text = element_text(size=8.5),
        legend.key.spacing = unit(1.2,'mm'),
        legend.key.size = unit(3,'mm'),
        legend.position = c(0,0), legend.justification = c(0, 0),
        legend.background = element_rect(fill='transparent'),
        plot.margin = margin(1,3,1,1,'mm'))
ggsave('graph/fig3c_pcoa_bact_virus.pdf', width = 2.8, height = 2.8)


# fig3d Bacterial host distribution of differential viral contigs ---------------------------------------------------------------
rlt_pool = read.xlsx('results/diff_contigs_preterm_mixed.xlsx')
hostinfo = fread('data/hostinfo_iphop.txt')
df = rlt_pool %>% filter(pv_FDR < 0.20) %>%
  rename(contig.id=exposure) %>% 
  mutate(Group = ifelse(beta > 0, 'Preterm', 'Term'))
df = df %>% left_join(hostinfo %>% select(contig.id, genus=genus2)) %>% 
  group_by(Group, genus, period) %>% 
  summarise(count = n()) %>% 
  group_by(Group, genus) %>% 
  mutate(count_total = sum(count)) %>% 
  mutate(genus = str_remove(genus, 'g__')) %>% 
  ungroup()
# Excluding taxa without valid genus names
col_period = c('T1'='#f5d89a','T2'='#9bd7c7','T3'='#bce0f7')
col_group = c('#7eabcb','#f591b6')

df1 = df %>% filter(Group=='Preterm') %>% arrange(desc(count_total)) %>% 
  filter(count_total > 1)
df1$genus = factor(df1$genus, levels = rev(unique(df1$genus)))
df1 = df1 %>% filter(!is.na(genus))
plot1 = ggplot(df1, aes(x=genus, y = count, fill = period))+
  facet_wrap(~'Preterm')+
  geom_bar(stat="identity", position=position_stack(reverse = T), width = 0.7)+
  scale_fill_manual(values = col_period)+
  labs(x='', y='The number of contigs', fill='Period')+
  coord_flip()+
  theme_bw()+
  theme(panel.grid= element_blank(),
        axis.text.y = element_text(size = 10, color = 'black', face = "italic"),
        strip.text = element_text(size = 12, color = 'white', face = 'bold'),
        strip.background = element_rect(fill=col_group[1]))

df0 = df %>% filter(Group=='Term') %>% arrange(desc(count_total)) %>% 
  filter(count_total > 1)
df0$genus = factor(df0$genus, levels = rev(unique(df0$genus)))
df0 = df0 %>% filter(!is.na(genus))
plot0 = ggplot(df0, aes(x=genus, y = count, fill = period))+
  facet_wrap(~'Term')+
  geom_bar(stat="identity", position=position_stack(reverse = T), width = 0.7)+
  scale_fill_manual(values = col_period)+
  labs(x='', y='The number of contigs', fill='Period')+
  coord_flip()+
  theme_bw()+
  theme(panel.grid= element_blank(), legend.position = 'none',
        axis.text.y = element_text(size = 10, color = 'black', face = "italic"),
        strip.text = element_text(size = 12, color = 'white', face = 'bold'),
        strip.background = element_rect(fill=col_group[2]))
plot1 + plot0 + plot_layout(guides = 'collect')
ggsave('graph/fig3d_diff_contig_hostinfo_mixed_fdr20.pdf', width = 7.2, height = 3.8)


# fig3e Associations between bacterial genera and PTB ------------------------------------------------------------
df = read.xlsx('results/diff_16s_preterm_clr_iphop.xlsx')
df = df %>% rename(genus=genus2) %>%
  mutate(genus = str_remove(genus, 'g__')) %>% 
  mutate(genus = case_match(genus, 'Burkholderia-Caballeronia-Paraburkholderia'~'Burkholderia', 
                            'Escherichia-Shigella'~'Escherichia', .default = genus))
g_order = df %>% group_by(genus) %>% 
  summarise(mbeta = mean(beta)) %>% arrange(mbeta) %>% 
  pull(genus)
range(df$beta) # -1 ~ 1
df$genus = factor(df$genus, levels = g_order)
df_v3 = df %>% filter(period!='Pooled')
df_pool = df %>% filter(period=='Pooled')

col_group = colorspace::darken(c('#7eabcb','#f591b6'), amount = 0.3)
p1 = ggplot(df_v3, aes(y=genus,x=period, fill=beta))+
  geom_tile(color = 'grey95', size=0.5)+
  geom_text(data = df_v3 %>% filter(pv<0.05 & beta>0), label='+')+
  geom_text(data = df_v3 %>% filter(pv<0.05 & beta<0), label='+')+
  scale_fill_gradient2(low = col_group[2], mid = 'white',high = col_group[1], limits=c(-1.02,1.15))+
  scale_x_discrete(expand = c(0,0))+
  scale_y_discrete(expand = c(0,0))+
  labs(x='',y='',fill='Beta / log(OR)')+
  theme_bw()+
  theme(axis.ticks = element_line(color='black'),
        panel.grid = element_blank(),
        axis.text = element_text(color='black'),
        axis.text.y = element_text(face = 'italic', size = 9))

p2 = ggplot(df_pool, aes(y=genus,x=period, fill=beta))+
  geom_tile(color = 'grey95', size=0.5)+
  geom_text(data = df_pool %>% filter(pv<0.05 & beta>0), label='+')+
  geom_text(data = df_pool %>% filter(pv<0.05 & beta<0), label='+')+
  scale_fill_gradient2(low = col_group[2], mid = 'white',high = col_group[1],limits=c(-1.02,1.15))+
  scale_x_discrete(expand = c(0,0))+
  scale_y_discrete(expand = c(0,0))+
  labs(x='',y='',fill='Beta / log(OR)')+
  theme_bw()+
  theme(axis.ticks = element_line(color='black'),
        axis.title.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.y = element_blank(),
        axis.text = element_text(color='black'),
        panel.grid = element_blank())
p1 +p2 + plot_layout(width = c(3, 1), guides = 'collect') &
  theme(legend.title.position = 'left', 
        legend.title = element_text(angle = 90, hjust = 0.5),
        axis.text = element_text(size = 10, color='black'))
ggsave('graph/fig3e_heatmap_16s_diff_preterm_clr_iphop.pdf', width = 4.45, height = 5.1)

# figS4c Prevalence and abundance of viruses and their hosts -------------------------------------------------------
vdata = read.xlsx('results/virome_abundance_table.xlsx')
vdata = reshape2::melt(vdata %>% select(ID = contig.id, contains('mean_abund_T'))) %>% 
  mutate(period = str_extract(variable, 'T\\d+')) %>% 
  select(- variable, mean_abund = value) %>% 
  left_join(reshape2::melt(vdata %>% select(ID = contig.id, contains('prevalence_T'))) %>% 
              mutate(period = str_extract(variable, 'T\\d+')) %>% 
              select(- variable, prevalence = value))
bdata = read.xlsx('results/genus_abundance_table.xlsx')
bdata = reshape2::melt(bdata %>% select(ID = genus, contains('mean_abund_T'))) %>% 
  mutate(period = str_extract(variable, 'T\\d+')) %>% 
  select(- variable, mean_abund = value) %>% 
  left_join(reshape2::melt(bdata %>% select(ID = genus, contains('prevalence_T'))) %>% 
              mutate(period = str_extract(variable, 'T\\d+')) %>% 
              select(- variable, prevalence = value))
hostinfo = fread('data/hostinfo_iphop.txt')
binfo = fread('data/g_genus_new.txt')

# differential viral contigs
rlt_pool = read.xlsx('results/diff_contigs_preterm_mixed.xlsx')
rlt_pool = rlt_pool %>% filter(pv_FDR < 0.2) %>% rename(contig.id=exposure)
vlist = unique(rlt_pool %>% pull(contig.id)) # 170 contigs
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
hostlist = hostlist %>% select(-period) %>% unique()

abund_tab = bind_rows(vdata, bdata)
df = hostlist %>% select(genus, ID = contig.id) %>% 
  bind_rows(data.frame(genus = glist, ID = glist))
rownames(df) = NULL
df = bind_rows(df %>% mutate(period = 'T1'), 
               df %>% mutate(period = 'T2'),
               df %>% mutate(period = 'T3'))
df = df %>% left_join(abund_tab) %>% 
  mutate(genus = str_remove(genus, '^g__'),
         ID = str_remove(ID, '^g__'))
df = df %>% mutate(genus = case_match(genus, 'Burkholderia-Caballeronia-Paraburkholderia'~'Burkholderia', 
                                      'Escherichia-Shigella'~'Escherichia', .default = genus),
                   ID = case_match(ID, 'Burkholderia-Caballeronia-Paraburkholderia'~'Burkholderia', 
                                      'Escherichia-Shigella'~'Escherichia', .default = ID))

library(ggforce)
df$ID = factor(df$ID, levels = unique(df$ID))
design <- "
 ACDFH
 BCEGI
"
genus_col = c('#1b9e77', '#d95f02', '#7570b3', '#003C67', '#CD534C',
              '#e6ab02', '#a6761d', '#1F9AC6', '#8E0152')
ggplot(df, aes(x = period, y = ID))+
  facet_manual(~genus, scales = "free_y", design = design, 
               strip = strip_themed(background_x = elem_list_rect(fill = genus_col)))+
  geom_point(aes(color = log10(mean_abund), size = prevalence))+
  labs(color = expression("Mean abundance ("*log[10]*")"),
       size = 'Prevalence')+
  scale_color_distiller(palette = "Reds", direction = 1)+
  scale_size(range = c(0.5, 7))+
  guides(size = guide_legend(override.aes = list(color = "grey70")))+
  theme_bw(base_line_size = 0.5)+
  theme(axis.title = element_blank(),
        axis.text = element_text(size = 10, color = "grey10"),
        axis.ticks.length = unit(1.5, 'mm'), 
        legend.position = 'bottom', panel.grid = element_blank(),
        strip.text = element_text(size = 11, color = 'white', face = "italic"))
ggsave('graph/figS4c_virus_bact_matchinfo.pdf', width = 13.2, height = 5)

# fig3f Partial Pearson correlations -----------------------------------------------------------
glist = c('g__Bifidobacterium','g__Burkholderia-Caballeronia-Paraburkholderia',
          'g__Blautia','g__Streptococcus', 'g__Bacteroides',
          'g__Escherichia-Shigella', 'g__Agathobacter', 'g__Alistipes','g__Prevotella')
df = read.xlsx('results/diff_contig_16shost_correlation_eachperiod.xlsx')
df = df %>% filter(genus %in% glist)
df$period_virus = factor(df$period_virus, levels = c('T1','T2','T3','Pooled'))
df$period_bact = factor(df$period_bact, levels = c('T1','T2','T3','Pooled'))
df$genus = str_remove(df$genus, 'g__')
df = df %>% mutate(genus = case_match(genus, 'Burkholderia-Caballeronia-Paraburkholderia'~'Burkholderia', 
                                      'Escherichia-Shigella'~'Escherichia', .default = genus))
genus_col = c('#1b9e77', '#d95f02', '#7570b3', '#003C67', '#CD534C',
              '#e6ab02', '#a6761d', '#1F9AC6', '#8E0152')
ggplot(df, aes(x=period_bact, y=rho, color=genus))+
  facet_wrap2(genus~., nrow=4, strip = strip_themed(background_x = elem_list_rect(fill = genus_col)))+
  geom_hline(yintercept = 0, linetype=2, color = 'grey70')+
  geom_line(aes(group=contig.id), alpha=0.5, linewidth = 0.35)+
  geom_boxplot(outlier.shape = NA, fill = 'transparent', linewidth = 0.3)+
  geom_point(alpha = 0.5, shape=16, size=1)+
  scale_color_manual(values=genus_col)+
  theme_bw()+
  labs(y="Pearson's correlation")+
  theme(axis.title.x = element_blank(),
        axis.title.y = element_text(size = 11, color = "black", 
                                    vjust = 1.9, hjust = 0.5, angle = 90),
        axis.text.x = element_text(size = 10, color = "black", angle = 30, hjust=1), 
        axis.text.y = element_text(size = 9, color = "grey10", 
                                   vjust = 0.5, hjust = 0.5, angle = 0),
        axis.ticks.length = unit(1.5, 'mm'), 
        legend.position = 'none', panel.grid = element_blank(),
        strip.text = element_text(size = 10, color = 'white', face = "italic"))
ggsave('graph/fig3f_diff_contig_16shost_correlation_eachperiod.pdf', width = 4.5, height = 4.6)


# fig3g/3h Variance explained between viruses and bacteria ----------------------------------------------------------
glist = c('g__Bifidobacterium','g__Burkholderia-Caballeronia-Paraburkholderia',
          'g__Blautia','g__Streptococcus', 'g__Bacteroides',
          'g__Escherichia-Shigella', 'g__Agathobacter', 'g__Alistipes','g__Prevotella')
df1 = read.xlsx('results/16shost_to_contig_brayR2_anyperiod_iphop.xlsx')
df2 = read.xlsx('results/contig_to_16shost_ridgeR2_anyperiod_iphop.xlsx')
# Keeping prospective associations
df1 = df1 %>% filter(period_bact<=period_virus) %>% 
  rename(predictor_t = period_bact, target_t = period_virus) %>% 
  mutate(direction = 'B to V')
df2 = df2 %>% filter(period_virus<=period_bact) %>% 
  rename(predictor_t = period_virus, target_t = period_bact) %>% 
  mutate(direction = 'V to B')
df1$pv_FDR = p.adjust(df1$pv, 'fdr')
df2$pv_FDR = p.adjust(df2$pv, 'fdr')
df = bind_rows(df1, df2)
df = df %>% filter(genus %in% glist)
# Replacing negative values with zero
df = df %>% mutate(R2_unmatch = R2_unmatch_50); q_name = 'median'
df = df %>% mutate(R2_match = pmax(0, R2_match), R2_unmatch = pmax(0, R2_unmatch))
df = df %>% mutate(period = paste(predictor_t, 'to', target_t),
                   genus = str_remove(genus, 'g__'))

df_melt = melt(df, id.vars = c('genus','period','direction'), 
               measure.vars = c('R2_match', 'R2_unmatch'),
               variable.name = 'Contigs')
df_melt$Contigs = case_match(df_melt$Contigs, 'R2_match'~'Matched', 'R2_unmatch'~'Unmatched')

df_melt = df_melt %>% mutate(genus = case_match(genus, 'Burkholderia-Caballeronia-Paraburkholderia'~'Burkholderia', 
                                                'Escherichia-Shigella'~'Escherichia', .default = genus))
genus_col = c('#1b9e77', '#d95f02', '#7570b3', '#003C67', '#CD534C',
              '#e6ab02', '#a6761d','#1F9AC6', '#8E0152')
col_fill = c("#FF8E6C", "#266F81")
p1 = ggplot(df_melt %>% filter(direction=='B to V'), 
       aes(x = period, y = value*100, fill = Contigs)) +
  facet_wrap2(genus ~ ., nrow = 1, 
              strip = strip_themed(background_x = elem_list_rect(fill = genus_col))) +
  geom_col(position = position_stack(), width = 0.79)+
  scale_fill_manual(values=col_fill, breaks = c('Matched', 'Unmatched'),
                    labels = c('Matched viral contigs', paste0('Unmatched viral contigs (',q_name,')')))+
  scale_y_continuous(expand = c(0,0))+
  labs(y = "Variance in viral community explained by host bacteria (%)") +
  coord_flip()+
  theme_bw()+
  theme(
    axis.title.y = element_blank(),
    axis.title.x = element_text(size = 11, color = "black"),
    axis.text.x = element_text(size = 9, color = "black"), 
    axis.text.y = element_text(size = 10.5, color = "grey10", 
                               vjust = 0.5, hjust = 0.5, angle = 0),
    axis.ticks.length = unit(1.5, 'mm'), 
    panel.grid = element_blank(),
    strip.text = element_text(size = 10, color = 'white', face = "italic"),
    panel.spacing = unit(1.5, "mm"),
    legend.position = "top",
    legend.background = element_rect(fill = 'transparent'),
    legend.title = element_blank(),
    legend.text = element_text(size=10),
    legend.direction = 'horizontal',
    legend.key.size = unit(4, 'mm')
  )

p2 = ggplot(df_melt %>% filter(direction=='V to B'), 
       aes(x = period, y = value*100, fill = Contigs)) +
  facet_wrap2(genus ~ ., nrow = 1, 
              strip = strip_themed(background_x = elem_list_rect(fill = genus_col))) +
  geom_col(position = position_stack(), width = 0.79)+
  scale_fill_manual(values=col_fill, breaks = c('Matched', 'Unmatched'),
                    labels = c('Matched viral contigs', paste0('Unmatched viral contigs (',q_name,')')))+
  scale_y_continuous(expand = c(0,0))+
  labs(y = "Variance in host bacterial abundance explained by viruses (%)") +
  coord_flip()+
  theme_bw()+
  theme(
    axis.title.y = element_blank(),
    axis.title.x = element_text(size = 11, color = "black"),
    axis.text.x = element_text(size = 9, color = "black"), 
    axis.text.y = element_text(size = 10.5, color = "grey10", 
                               vjust = 0.5, hjust = 0.5, angle = 0),
    axis.ticks.length = unit(1.5, 'mm'), 
    panel.grid = element_blank(),
    strip.text = element_text(size = 9.5, color = 'white', face = "italic"),
    panel.spacing = unit(1.5, "mm"),
    legend.position = "top",
    legend.background = element_rect(fill = 'transparent'),
    legend.title = element_blank(),
    legend.text = element_text(size=10),
    legend.direction = 'horizontal',
    legend.key.size = unit(4, 'mm')
  )
p1/plot_spacer()/p2 + plot_layout(guides = 'collect', heights = c(5,0,5))&
  theme(legend.position = "top", plot.background = element_blank())
ggsave('graph/fig3gh_diff_contig_16shost_R2_eachperiod.pdf', width = 10.5, height = 4.7)

# fig3i Mediation analysis --------------------------------------------------------------
df = read.xlsx('results/mediation_16shost_to_contigsPC1_binary_iphop_fdr20.xlsx')
df = df %>% filter(prop.pv<0.05 & prop>0) %>% 
  mutate(X = str_remove(X, '^.__')) %>% 
  mutate(X = case_match(X, 'Burkholderia-Caballeronia-Paraburkholderia'~'Burkholderia', 
                        'Escherichia-Shigella'~'Escherichia', .default = X))
df = df %>% filter(X %in% c('Burkholderia', 'Bacteroides'))

# barplot for mediation effects
df_effect = df %>% select(X, ADE, ACME) %>% melt(id.vars = 'X')
p1 = ggplot(df_effect, aes(x=X, y=value, fill=variable))+
  geom_col(width = 0.5)+
  geom_hline(yintercept = 0, linetype=2, color='grey30')+
  scale_x_discrete(limits=c('Bacteroides','Burkholderia'), position = 'top', expand=c(0,0.7))+
  scale_fill_manual(values = c('#5e7470','#fdd14c'), breaks = c('ADE','ACME'), labels=c('Direct effect','Indirect effect'))+
  coord_flip()+
  labs(y = 'Standardized effects')+
  theme_classic(base_line_size = 0.5)+
  theme(
    legend.position = 'top', legend.title = element_blank(),
    axis.title.y = element_blank(),
    axis.text.y = element_text(size = 11, color = "black",face = "italic"), 
    axis.title.x = element_text(size = 12, color = "black"), 
    axis.text.x = element_text(size = 9, color = "grey10"),
    axis.ticks.length = unit(1.5, 'mm')
  )
# network plot for mediation proportions
nodes = data.frame(
  name = c('S', 'A','Sv', 'Av', 'p2', 'p3'),
  x = c(1, 1, 2, 2, 4.2, 4.2),
  y = c(2, 3, 2, 3, 2, 3),
  type = c('host','host','virus','virus',NA,NA)
)
edges = data.frame(
  from = c('S', 'Sv', 'A', 'Av'),
  to = c('Sv', 'p2', 'Av', 'p3'),
  prop = c(df[df$X=='Bacteroides','prop'], df[df$X=='Bacteroides','prop'],
           df[df$X=='Burkholderia','prop'], df[df$X=='Burkholderia','prop']),
  pv = c(df[df$X=='Bacteroides','prop.pv'], df[df$X=='Bacteroides','prop.pv'],
         df[df$X=='Burkholderia','prop.pv'], df[df$X=='Burkholderia','prop.pv'])
)
edges = edges %>% mutate(
  x = (nodes$x[match(from, nodes$name)] + nodes$x[match(to, nodes$name)]) / 2,
  y = (nodes$y[match(from, nodes$name)] + nodes$y[match(to, nodes$name)]) / 2,
  angle = atan2(nodes$y[match(to, nodes$name)] - nodes$y[match(from, nodes$name)],
                nodes$x[match(to, nodes$name)] - nodes$x[match(from, nodes$name)]) * 180 / pi
) %>% select(-x, -y) %>% 
  mutate(prop100 = round(prop*100, 1), pv = round(pv, 3)) %>% 
  mutate(x = nodes$x[match(from, nodes$name)], 
         y = nodes$y[match(from, nodes$name)], 
         xend = nodes$x[match(to, nodes$name)], 
         yend = nodes$y[match(to, nodes$name)])

col_period = colorspace::lighten(c('T1'='#f5d89a','T2'='#9bd7c7','T3'='#bce0f7'),0.5)
col_type = c('#5e7470','#fdd14c')
p2 = ggplot() +
  annotate("rect", xmin = 0.5, xmax = 1.5, ymin = 2.5, ymax = 3.5, alpha = 0.5, fill = col_period[1]) +
  annotate("rect", xmin = 1.5, xmax = 2.5, ymin = 2.5, ymax = 3.5, alpha = 0.5, fill = col_period[3]) +
  annotate("rect", xmin = 0.5, xmax = 2.5, ymin = 1.5, ymax = 2.5, alpha = 0.5, fill = col_period[3]) +
  annotate("text", x = 0.74, y = 3.31, label = "T1", fontface='bold') +
  # annotate("text", x = 1.74, y = 3.31, label = "T2", fontface='bold') +
  annotate("text", x = 0.74, y = 2.31, label = "T3", fontface='bold')+
  geom_segment(data = edges, aes(x = x, y = y, xend = xend, yend = yend, size = prop), 
               color = "grey10", linetype=2)+
  geom_text(data = edges %>% filter(to %in% c('p1','p2','p3')), 
            aes(x = (x+xend)/2-0.1, y = (y+yend)/2, angle = angle,
                label = paste(prop100, "*'%'*','~italic(P)==", pv)),
            parse = TRUE, color = '#E66101', vjust = -0.5, hjust = 0.5, size=3.2)+
  geom_point(data = nodes %>% filter(!is.na(type)), aes(x = x, y = y, fill=type), 
             size = 10.5, stroke=0.7, shape=21, color = "black", show.legend = F)+
  annotate("rect", xmin = 3.8, xmax = 4.2, ymin = 1.7, ymax = 3.3, fill = '#87B4D4')+
  annotate("text", x = 4, y = 2.5, label='Preterm', color='white', angle=-90, size=5.5)+
  annotate("text", x = 1, y = 1.2, label='Bacterial\nhosts', color='#5e7470', size=4)+
  annotate("text", x = 2, y = 1.2, label='Viral\ncontigs', color='#fdbc03', size=4)+
  scale_fill_manual(values = col_type)+
  scale_size_continuous(range = c(0.52,1), breaks = 0.25, labels = 'Mediation Proportion')+
  scale_x_continuous(expand = c(0,0))+
  coord_cartesian(clip = "off") +
  scale_y_continuous(expand = c(0,0), limits = c(1.2, 3.7))+
  theme_void()+
  theme(legend.position = 'top', legend.title = element_blank())
p1 + p2 + plot_layout(guides = 'collect', widths = c(4, 10)) +
  plot_annotation(theme = theme(legend.position = "top",
                                plot.margin = margin(0,1,0,4,'mm'),
                                plot.background = element_blank()))
ggsave('graph/fig3i_mediation_host_virus_preterm.pdf', width=5, height = 3, device = cairo_pdf)

