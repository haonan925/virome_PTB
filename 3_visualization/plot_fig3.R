##############################################################################
# Visualization and statistical testing for Figure 3 and Figure S5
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
          legend.justification = c(0, 1),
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

leg_col1 <- wrap_elements(legend_list$Phylum) / 
  wrap_elements(legend_list$Class) / 
  wrap_elements(legend_list$Order)
leg_col2 <- wrap_elements(legend_list$Family) / 
  wrap_elements(legend_list$Genus) / 
  wrap_elements(legend_list$Others)

(wrap_elements(p1) | leg_col1 | leg_col2)+
  plot_layout(widths = c(2.5,1,1))&
  theme(legend.text = element_text(size=10), 
        legend.key.size = unit(0.8,'mm'),
        legend.title = element_text(size=10.5),
        plot.background = element_blank())
ggsave('graph/fig3a_virus_host_summary.pdf', width = 6.7, height = 4.5)

# fig3b/S5a/S5b Alpha diversity correlations --------------------------------------------------------
std_label <- function(label){
  label = str_replace(label, 'p', 'P')
  label = sub("(\\b[+-]?(?:\\d*\\.\\d+|\\d+\\.\\d*|\\d+)\\b)", "'\\1'", label, perl = TRUE)
  return(label)
}
format_cor_label <- function(r, p) {
  r_str <- paste0("italic(r) == ", sprintf("'%.3f'", r))
  p_str <- sapply(p, function(x) {
    if (is.na(x)) return("NA")
    if (x < 0.001) {
      sci_val <- sprintf("%.2e", x)
      parts <- strsplit(sci_val, "e")[[1]]
      coef_part <- parts[1]
      exp_part <- as.integer(parts[2]) 
      return(paste0("italic(P) == '", coef_part, "' %*% 10^{", exp_part, "}"))
    } else {
      return(paste0("italic(P) == ", sprintf("'%.3f'", x)))
    }
  })
  return(paste(r_str, p_str, sep = " ~ `,` ~ "))
}
library(ggpubr)
library(lme4); library(lmerTest); library(pbkrtest)
df = readRDS('data/id_cov_long.rds')

# Shannon index
df$shanno_virus = RNOmni::RankNorm(df$shanno_virus, k = 3/8)
df$shanno_bact = RNOmni::RankNorm(df$shanno_bact, k = 3/8)
fit0 = lmer(shanno_virus~(1|id)+shanno_bact+group+period+age+BMI_prep+parity+smk+drk+no_inflam_prep+cat_carbo+cat_meat+cat_egg+cat_dairy+cat_vege+cat_fruit+transit_grp2, 
            data = df, REML = F)
summary(fit0) # not significant
fit1 = lmer(shanno_virus~(1|id)+shanno_bact*group+period+age+BMI_prep+parity+smk+drk+no_inflam_prep+cat_carbo+cat_meat+cat_egg+cat_dairy+cat_vege+cat_fruit+transit_grp2, 
            data = df, REML = F)
anova(fit0, fit1, type=2, ddf="Kenward-Roger") # group inter 0.2273
fit2 = lmer(shanno_virus~(1|id)+shanno_bact*period+group+age+BMI_prep+parity+smk+drk+no_inflam_prep+cat_carbo+cat_meat+cat_egg+cat_dairy+cat_vege+cat_fruit+transit_grp2, 
            data = df, REML = F)
anova(fit0, fit2, type=2, ddf="Kenward-Roger") # period inter 0.482

ggplot(df, aes(shanno_bact, shanno_virus))+
  geom_point(alpha = 0.8, color = '#4DA8A0')+
  geom_smooth(method='lm', alpha = 0.3, color='#494574')+
  facet_grid(group~period)+
  scale_y_continuous(limits = c(-3, 3.8))+
  stat_cor(aes(label = paste(std_label(..r.label..), std_label(..p.label..), sep = "~`,`~")),
           method = "spearman", color='black', r.accuracy = 0.001, p.accuracy = 0.001, 
           label.x = -2.5, label.y = 3.4 , show.legend = F, 
           cor.coef.name = "r", output.type = 'expression')+
  labs(x='Rank normalized Shanno index (bacterial genera)', y='Rank normalized Shanno index (viral contigs)')+
  theme_bw()+
  theme(
    strip.text = element_text(size = 9, color = 'black'),
    strip.background = element_rect(fill='grey95'),
    panel.grid= element_line(linetype = 2)
  )
# ggsave('graph/figS5a_shanno_bact_virus.pdf', width = 6, height = 4)

# richness
df$richness_virus = RNOmni::RankNorm(df$richness_virus, k = 3/8)
df$richness_bact = RNOmni::RankNorm(df$richness_bact, k = 3/8)
fit0 = lmer(richness_virus~(1|id)+richness_bact+group+period+age+BMI_prep+parity+smk+drk+no_inflam_prep+cat_carbo+cat_meat+cat_egg+cat_dairy+cat_vege+cat_fruit+transit_grp2, 
            data = df, REML = F)
summary(fit0) # richness_bact pv=6.7e-10
fit1 = lmer(richness_virus~(1|id)+richness_bact*group+period+age+BMI_prep+parity+smk+drk+no_inflam_prep+cat_carbo+cat_meat+cat_egg+cat_dairy+cat_vege+cat_fruit+transit_grp2, 
            data = df, REML = F)
anova(fit0, fit1, type=2, ddf="Kenward-Roger") # group inter 0.8937
fit2 = lmer(richness_virus~(1|id)+richness_bact*period+group+age+BMI_prep+parity+smk+drk+no_inflam_prep+cat_carbo+cat_meat+cat_egg+cat_dairy+cat_vege+cat_fruit+transit_grp2, 
            data = df, REML = F)
anova(fit0, fit2, type=2, ddf="Kenward-Roger") # period inter 0.001128**

ggplot(df, aes(richness_bact, richness_virus))+
  geom_point(alpha = 0.8, color = '#4DA8A0')+
  geom_smooth(method='lm', alpha = 0.3, color='#494574')+
  facet_grid(group~period)+
  scale_y_continuous(limits = c(-3, 3.8))+
  # stat_cor(aes(label = paste(std_label(..r.label..), std_label(..p.label..), sep = "~`,`~")),
  #          method = "spearman", color='black',
  #          r.accuracy = 0.001, p.accuracy = 0.001, 
  #          label.x = -2.4, label.y = 3.4 , show.legend = F, 
  #          cor.coef.name = "r", output.type = 'expression')+
  stat_cor(aes(label = format_cor_label(..r.., ..p..)), 
           r.digits = 5, p.digits = 5,
           method = "spearman", color = 'black', size = 3.4, 
           label.x = -2.6, label.y = 3.4, show.legend = FALSE, 
           output.type = 'expression')+
  labs(x='Rank normalized richness (bacterial genera)', y='Rank normalized richness (viral contigs)')+
  theme_bw()+
  theme(
    strip.text = element_text(size = 9, color = 'black'),
    strip.background = element_rect(fill='grey95'),
    panel.grid= element_line(linetype = 2)
  )
# ggsave('graph/figS5b_richness_bact_virus.pdf', width = 6, height = 4)

# richness plotting figure 3b
col_period = c('T1'='#f5d89a','T2'='#9bd7c7','T3'='#bce0f7')
col_group = colorspace::lighten(c('#7eabcb','#f591b6'), amount = 0.1)
ggplot(df, aes(richness_bact, richness_virus))+
  geom_point(aes(color=group), alpha = 0.9, size = 1)+
  geom_smooth(method='lm', alpha = 0.3, color='#494574', linewidth = 0.6)+
  facet_wrap2(~period, strip = strip_themed(background_x= elem_list_rect(fill = col_period)))+
  scale_color_manual(values = col_group)+
  scale_x_continuous(limits = c(-3,3), expand = c(0,0.1), breaks = seq(-2,2,2))+
  scale_y_continuous(limits = c(-3,3.8))+
  # stat_cor(aes(label = paste(std_label(..r.label..), std_label(..p.label..), sep = "~`,`~")),
  #          method = "spearman", color='black', size = 3.3,
  #          r.accuracy = 0.001, p.accuracy = 0.001, 
  #          label.x = -2.3, label.y = 3.4 , show.legend = F, 
  #          cor.coef.name = "r", output.type = 'expression')+
  stat_cor(aes(label = format_cor_label(..r.., ..p..)),
           r.digits = 5, p.digits = 5,
           method = "spearman", color = 'black', size = 3.08,
           label.x = -2.8, label.y = 3.4, show.legend = FALSE, 
           output.type = 'expression')+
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
        strip.text = element_text(size = 12, color = 'black'),
        plot.background = element_blank())
ggsave('graph/fig3b_richness_bact_virus_3period.pdf', width = 5.5, height = 2.3)

# fig3c Procrustes analysis ---------------------------------------------------------
vdata = readRDS('data/virome_relab.rds')
abund_tab = read.xlsx('results_v1/virome_abundance_table.xlsx')
not_rare = abund_tab %>% filter(type!='Rare virus') %>% pull(contig.id)
bdata = readRDS('data/16s_relab.rds')
hostinfo = fread('data/hostinfo_iphop.txt')
binfo = fread('data/g_genus.txt')
# Keeping only matched bacterial and viral features
hostinfo = hostinfo %>% filter(contig.id %in% not_rare)
bname = intersect(hostinfo$SILVA_lineage, binfo$OTU) %>%
  intersect(binfo %>% filter(ID %in% names(bdata)) %>% pull(OTU))
vlist = hostinfo %>% filter(SILVA_lineage %in% bname) %>% pull(contig.id) %>%
  intersect(names(vdata)) # 1863
blist = unique(binfo %>% filter(OTU %in% bname) %>% pull(ID)) # 73

datac = vdata %>% left_join(bdata)
datac = datac[complete.cases(datac),]

# Procrustes analysis
set.seed(9999)
vdist = vegdist(datac %>% select(all_of(vlist)), 'robust.aitchison')
vpcoa = cmdscale(vdist, k = 3, eig = TRUE)
# (vpcoa$eig / sum(vpcoa$eig) )[1:10]
bdist = vegdist(datac %>% select(all_of(blist)), 'robust.aitchison')
bpcoa = cmdscale(bdist, k = 3, eig = TRUE)
# (bpcoa$eig / sum(bpcoa$eig) )[1:10]
# Block permutations at the individual level
ctrl_all <- how(nperm = 999, plots = Plots(strata = as.factor(datac$id), type = "free"), within = Within(type = "none"))
proc = protest(X = vpcoa, Y = bpcoa, permutations = ctrl_all, parallel = 8)
summary(proc); proc

# plotting
colnames(proc$X) = c('Dim1', 'Dim2','Dim3')
colnames(proc$Yrot) = c('Dim1', 'Dim2','Dim3')
df = rbind(data.frame(datac %>% select(id, period, group), type='Virome', proc$X),
           data.frame(datac %>% select(id, period, group), type='Bacteriome', proc$Yrot))
ggplot(df, aes(Dim1, Dim2, color = type))+
  geom_line(aes(group=paste0(id, period)), color = 'grey90', alpha = 0.5, linewidth=0.4)+
  geom_point(shape = 16, alpha = 0.8, size = 0.6)+
  scale_color_manual(values = c('#283618','#dda15e'))+
  scale_x_continuous(breaks = seq(-0.05, 0.1, 0.05), limits = c(-0.082,0.095))+
  scale_y_continuous(breaks = seq(-0.05, 0.1, 0.05))+
  labs(title=expression(paste("Procrustes correlation=0.258, ", italic("P"), "<0.001")),
       x = 'Dimension 1', y = 'Dimension 2')+
  theme_classic(base_line_size = 0.5)+
  theme(axis.text = element_text(color='black', size=9),
        axis.title = element_text(size = 10),
        plot.title = element_text(size = 10),
        legend.title = element_blank(),
        legend.text = element_text(size=9, margin = margin(0,0,0,2,'pt')),
        legend.key.size = unit(3,'mm'),
        legend.position = c(0,1), legend.justification = c(0, 1),
        legend.background = element_rect(fill='transparent'),
        legend.margin = margin(0,0,0,1,'mm'),
        plot.margin = margin(1,3,1,1,'mm'),
        plot.background = element_blank())
ggsave('graph/fig3c_pcoa_bact_virus.pdf', width = 3.1, height = 3.1)


# fig3d HSEA of viral contigs ---------------------------------------------------------------
gsea_rlt = readRDS('results/gsea_nosign_contig_host.rds')
df = gsea_rlt %>% 
  mutate(pathway = str_c(str_to_upper(str_sub(pathway, 1, 1)), str_sub(pathway, 2))) %>% 
  group_by(pathway) %>% 
  mutate(total_NES = sum(abs(NES)),
         sum_NES = sum(NES),
         pos_NES = sum(pmax(NES, 0)),
         neg_NES = sum(pmin(NES, 0))) %>% 
  arrange(desc(sum_NES), pathway, period)
df = df %>% group_by(pathway) %>% 
  filter(sum(padj < 0.1) > 0) %>% 
  ungroup() %>% 
  mutate(text = ifelse(padj < 0.1, '*', NA))
df$period = factor(df$period, levels=c('T3','T2','T1'))

col_period = c('T1'='#f5d89a','T2'='#9bd7c7','T3'='#bce0f7')
df$pathway = factor(df$pathway, levels = rev(unique(df$pathway)))
p1 = ggplot(df, aes(x=pathway, y = NES, fill = period))+
  geom_col(position = position_stack(), width = 0.7)+
  geom_text(aes(label = text), position = position_stack(vjust = 0.5), vjust=0.65)+
  geom_hline(yintercept = 0, linetype = 2, color = 'black')+
  scale_fill_manual(values = col_period, breaks = c('T1','T2','T3'))+
  labs(x='Predicted bacterial hosts', y='Normalized enrichment scores', fill='Period')+
  coord_flip()+
  theme_bw()+
  theme(panel.grid= element_blank(),
        axis.title.y = element_text(size = 12),
        axis.title.x = element_text(size = 12),
        axis.text.x = element_text(size = 10, color = 'black'),
        axis.text.y = element_text(size = 12, color = 'black', face = "italic"),
        legend.title = element_blank(),
        legend.position = c(1,0), legend.justification = c(1, 0),
        legend.key.size = unit(5,'mm'),
        legend.background = element_rect(fill='transparent'),
        plot.margin = margin(0,0,0,0))

# positive prop
vdiff = read.xlsx('results/diff_contigs_preterm_mixed.xlsx')
df2 <- df %>% select(period, pathway, leadingEdge) %>%
  tidyr::unnest(cols = c(leadingEdge)) %>% 
  rename(exposure = leadingEdge) %>%
  left_join(
    vdiff %>% select(period, exposure, beta), 
    by = c("period", "exposure")
  ) %>% 
  group_by(period, pathway) %>% 
  summarise(
    total_edge = n(),
    pos_count  = sum(beta > 0, na.rm = TRUE),
    neg_count  = sum(beta < 0, na.rm = TRUE), 
    pos_prop   = pos_count / total_edge,
    .groups    = "drop"
  ) %>% left_join(df %>% select(period, pathway, padj))

col_group = colorspace::darken(c('#7eabcb','#f591b6'), amount = 0)
p2 = ggplot(df2, aes(y=pathway, x=period, fill=pos_prop))+
  geom_tile(color = 'white', linewidth=0.4)+
  geom_text(data = df2 %>% filter(padj < 0.1), lineheight = 0.91, size = 3,
            aes(label = sprintf('%d Pos\n%d Neg',pos_count, neg_count)))+
  scale_fill_gradient2(low = col_group[2], mid = 'white', midpoint = 0.5,
                       high = col_group[1], limits=c(0,1))+
  scale_x_discrete(expand = c(0,0))+
  scale_y_discrete(expand = c(0,0))+
  labs(x='',y='',fill='Positive proportions')+
  theme_bw()+
  guides(fill = guide_colorbar(
    direction = "horizontal",
    title.position = "top",
    title.hjust = 1,
    barwidth = unit(4, "cm"),
    barheight = unit(0.3, "cm"),
    ticks.linewidth = 0.5
  ))+
  theme(axis.ticks.x = element_line(color='black'),
        axis.title = element_blank(),
        axis.ticks.y = element_blank(),
        panel.grid = element_blank(),
        axis.text.x = element_text(size = 12, color = 'black'),
        axis.text.y = element_blank(),
        legend.position = "top",
        legend.margin = margin(t = 0, b = 0),
        plot.margin = margin(0,0,0,0.5,'mm'))

p1 + p2 + plot_layout(widths = c(1, 0.8))&
  theme(plot.background = element_blank())
ggsave('graph/fig3d_gsea_contig_hostinfo.pdf', width = 7, height = 5.2)


# fig3e Associations between bacterial genera and PTB ------------------------------------------------------------
df = read.xlsx('results/diff_16s_preterm_clr_iphop_nosign.xlsx')
df = df %>% mutate(genus = str_remove(genus, 'g__'))
g_order = df %>% filter(period=='Pooled') %>% 
  arrange(desc(beta)) %>% pull(genus)
range(df$beta)
df$genus = factor(df$genus, levels = g_order)
df_v3 = df %>% filter(period!='Pooled')
df_pool = df %>% filter(period=='Pooled')

col_group = colorspace::darken(c('#7eabcb','#f591b6'), amount = 0.3)
p1 = ggplot(df_v3, aes(x=genus,y=period, fill=beta))+
  geom_tile(color = 'white', linewidth=0.4)+
  geom_text(data = df_v3 %>% filter(pv<0.05), label='+', vjust=0.5)+
  scale_fill_gradient2(low = col_group[2], mid = 'white',
                       high = col_group[1], limits=c(-1.06,1.06))+
  scale_x_discrete(expand = c(0,0))+
  scale_y_discrete(expand = c(0,0))+
  labs(x='',y='',fill='Beta / log(OR)')+
  theme_bw()+
  theme(axis.ticks = element_line(color='black'),
        panel.grid = element_blank(),
        axis.text = element_text(color='black', size = 10),
        axis.text.x = element_text(face = 'italic', size = 10, angle = 40, hjust = 1))

p2 = ggplot(df_pool, aes(x=genus,y=period, fill=beta))+
  geom_tile(color = 'white', linewidth=0.4)+
  geom_text(data = df_pool %>% filter(pv<0.05), label='+', vjust=0.5)+
  scale_fill_gradient2(low = col_group[2], mid = 'white',
                       high = col_group[1],limits=c(-1.06,1.06))+
  scale_x_discrete(expand = c(0,0))+
  scale_y_discrete(expand = c(0,0))+
  labs(x='',y='',fill='Beta / log(OR)')+
  theme_bw()+
  theme(axis.ticks = element_line(color='black'),
        axis.title.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.text.x = element_blank(),
        axis.text = element_text(color='black', size = 10),
        panel.grid = element_blank())

p2 / p1 + plot_layout(heights = c(1, 3), guides = 'collect')&
  theme(legend.title.position = 'left', 
        legend.title = element_text(angle = 90, hjust = 0.5),
        axis.text = element_text(size = 10, color='black'))
ggsave('graph/fig3e_heatmap_16s_diff_preterm_clr_iphop.pdf', width = 4.7, height = 3)

# figS5c Prevalence and abundance of viruses and their hosts -------------------------------------------------------
hostinfo = fread('data/hostinfo_iphop.txt')
binfo = fread('data/g_genus.txt')
# HSEA-enriched & significant bacteria genera
glist = read.xlsx('results/diff_16s_preterm_clr_iphop_nosign.xlsx')
glist = glist %>% filter(pv < 0.05) %>% pull(genus) %>% unique()
# HSEA leading edge viral contigs
gsea_rlt = readRDS('results/gsea_nosign_contig_host.rds')
gsea_rlt = gsea_rlt %>% filter(padj < 0.1)
vlist = unique(unlist(gsea_rlt$leadingEdge))
vlist = list(T1 = vlist, T2 = vlist, T3 = vlist)

hostlist = do.call(rbind, lapply(vlist, function(x){
  hostinfo %>% filter(SILVA_genus %in% glist) %>% 
    filter(contig.id %in% x) %>%
    select(genus=SILVA_genus, contig.id) %>% 
    arrange(genus) %>% 
    left_join(binfo %>% select(genus, gid=ID)) %>% 
    relocate(gid, .before = 1) %>% 
    data.frame()
}))
hostlist$period = str_remove(rownames(hostlist), '\\..*$')
hostlist = hostlist %>% select(-period) %>% unique()

# abundance of bacteria
bdata = read.xlsx('results/genus_abundance_table.xlsx')
bdata = reshape2::melt(bdata %>% select(ID = genus, contains('mean_abund_T'))) %>% 
  mutate(period = str_extract(variable, 'T\\d+')) %>% 
  select(- variable, mean_abund = value) %>% 
  left_join(reshape2::melt(bdata %>% select(ID = genus, contains('prevalence_T'))) %>% 
              mutate(period = str_extract(variable, 'T\\d+')) %>% 
              select(- variable, prevalence = value))
# abundance of viral contigs
vdata_relab = readRDS('data/virome_relab.rds')
vdata = vdata_relab %>% select(1:4)
vdata_relab = vdata_relab %>% select(all_of(hostlist$contig.id))
abund_tab = data.frame(contig.id = names(vdata_relab),
                       prevalence=colMeans(vdata_relab > 0, na.rm = T),
                       mean_abund=colMeans(vdata_relab, na.rm = T),
                       prevalence_T1=colMeans(vdata_relab[vdata$period=='T1',] > 0, na.rm = T),
                       mean_abund_T1=colMeans(vdata_relab[vdata$period=='T1',], na.rm = T),
                       prevalence_T2=colMeans(vdata_relab[vdata$period=='T2',] > 0, na.rm = T),
                       mean_abund_T2=colMeans(vdata_relab[vdata$period=='T2',], na.rm = T),
                       prevalence_T3=colMeans(vdata_relab[vdata$period=='T3',] > 0, na.rm = T),
                       mean_abund_T3=colMeans(vdata_relab[vdata$period=='T3',], na.rm = T))

vdata = reshape2::melt(abund_tab %>% select(ID = contig.id, contains('mean_abund_T'))) %>% 
  mutate(period = str_extract(variable, 'T\\d+')) %>% 
  select(- variable, mean_abund = value) %>% 
  left_join(reshape2::melt(abund_tab %>% select(ID = contig.id, contains('prevalence_T'))) %>% 
              mutate(period = str_extract(variable, 'T\\d+')) %>% 
              select(- variable, prevalence = value))

abund_tab = bind_rows(vdata, bdata)
df = hostlist %>% select(genus, ID = contig.id) %>% 
  bind_rows(data.frame(genus = glist, ID = glist))
rownames(df) = NULL
df = bind_rows(df %>% mutate(period = 'T1'), 
               df %>% mutate(period = 'T2'),
               df %>% mutate(period = 'T3'))
df = df %>% left_join(abund_tab) %>% 
  mutate(type = case_when(str_detect(ID, '^g__')~'Bacterial hosts', .default = 'Viral contigs')) %>% 
  mutate(genus = str_remove(genus, '^g__'), ID = str_remove(ID, '^g__'))
# median+IQR of each viral set
df_bact = df %>% filter(type=='Bacterial hosts')
df_virus = df %>% filter(type=='Viral contigs') %>% 
  group_by(type, genus, period) %>% 
  summarise(ID = unique(paste0(genus, '_phages')),
            prev_25 = quantile(prevalence, 0.25),
            prev_75 = quantile(prevalence, 0.75),
            abund_25 = quantile(mean_abund, 0.25),
            abund_75 = quantile(mean_abund, 0.75),
            prevalence = median(prevalence),
            mean_abund = median(mean_abund)) %>% 
  ungroup()
df = bind_rows(df_bact, df_virus)

# plotting
genus_col = c('#1b9e77', '#d95f02', '#7570b3', '#003C67', '#CD534C')
type_col = c('#5e7470','#fdd14c')
p1 = ggplot(df, aes(x = period, y = log10(mean_abund), 
                    group = interaction(type, ID), color = type)) +
  facet_wrap2(~genus, nrow = 1, strip = strip_themed(background_x = elem_list_rect(fill = genus_col))) +
  geom_line(linewidth = 0.5, alpha = 0.9)+
  geom_point(aes(shape = type), size = 2, alpha = 0.9)+
  geom_errorbar(data = df %>% filter(type == 'Viral contigs'),
                aes(ymin = log10(abund_25), ymax = log10(abund_75)),
                width = 0.15, linewidth = 0.5, alpha = 0.9) +
  scale_color_manual(values = type_col)+
  scale_shape_manual(values = c(16, 15))+
  scale_y_continuous(limits = c(-5.7,-1))+
  labs(y = expression("Mean abundance ("*log[10]*")")) +
  theme_bw(base_line_size = 0.5) +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.x = element_blank(),
        axis.title = element_text(size = 10, color = "black"),
        axis.text.y = element_text(size = 9, color = "black"),
        legend.position = 'right', legend.text = element_text(size = 9),
        legend.title = element_blank(),
        panel.grid = element_line(linetype = 2),
        strip.text = element_text(size = 11, color = 'white', face = "italic"))

p2 = ggplot(df, aes(x = period, y = prevalence*100, 
                    group = interaction(type, ID), color = type)) +
  facet_wrap2(~genus, nrow = 1) +
  geom_line(linewidth = 0.5, alpha = 0.9) +
  geom_point(aes(shape = type), size = 2, alpha = 0.9)+
  geom_errorbar(data = df %>% filter(type == 'Viral contigs'),
                aes(ymin = prev_25*100, ymax = prev_75*100), 
                width = 0.15, linewidth = 0.5, alpha = 0.9) +
  scale_color_manual(values = type_col) +
  scale_shape_manual(values = c(16, 15))+
  labs(y = "Prevalence (%)") +
  theme_bw(base_line_size = 0.5) +
  theme(axis.title = element_text(size = 10, color = "black"),
        axis.title.x = element_blank(),
        axis.text = element_text(size = 9, color = "black"),
        strip.background = element_blank(),
        strip.text = element_blank(),
        legend.position = 'none',
        panel.grid = element_line(linetype = 2))

p1 / p2 + plot_layout(heights = c(1,1.1), guides = 'collect') & 
  theme(plot.background = element_blank())
ggsave('graph/figS5c_virus_bact_matchinfo.pdf', width = 9, height = 3.5)

# fig3f Partial Pearson correlations -----------------------------------------------------------
df = read.xlsx('results/diff_contig_16shost_correlation_eachperiod.xlsx')
df$period_virus = factor(df$period_virus, levels = c('T1','T2','T3','Pooled'))
df$period_bact = factor(df$period_bact, levels = c('T1','T2','T3','Pooled'))
df$genus = str_remove(df$genus, 'g__')
genus_col = c('#1b9e77', '#d95f02', '#7570b3', '#003C67', '#CD534C',
              '#e6ab02', '#a6761d', '#1F9AC6', '#8E0152')
p0 = ggplot(df, aes(x=period_bact, y=rho, color=genus))+
  facet_wrap2(genus~., nrow=1, strip = strip_themed(background_x = elem_list_rect(fill = genus_col)))+
  geom_hline(yintercept = 0, linetype=2, color = 'grey70')+
  geom_line(aes(group=contig.id), alpha=0.4, linewidth = 0.35)+
  geom_point(alpha = 0.4, shape=16, size=1)+
  geom_boxplot(outlier.shape = NA, fill = 'transparent', linewidth = 0.3)+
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
# ggsave('graph/fig3f_diff_contig_16shost_correlation_eachperiod.pdf', width = 4.5, height = 4.6)


# fig3g/3h Variance explained between viruses and bacteria ----------------------------------------------------------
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
# Replacing negative values with zero
df = df %>% mutate(R2_unmatch = R2_unmatch_50); q_name = 'median'
df = df %>% mutate(R2_match = pmax(0, R2_match), R2_unmatch = pmax(0, R2_unmatch))
df = df %>% mutate(period = paste(predictor_t, 'to', target_t),
                   genus = str_remove(genus, 'g__'))

df_melt = melt(df, id.vars = c('genus','period','direction'), 
               measure.vars = c('R2_match', 'R2_unmatch'),
               variable.name = 'Contigs')
df_melt$Contigs = case_match(df_melt$Contigs, 'R2_match'~'Matched', 'R2_unmatch'~'Unmatched')

genus_col = c('#1b9e77', '#d95f02', '#7570b3', '#003C67', '#CD534C','#e6ab02', '#a6761d','#1F9AC6', '#8E0152')
col_fill = c("#FF8E6C", "#266F81")
p1 = ggplot(df_melt %>% filter(direction=='B to V'), 
            aes(x = period, y = value*100, fill = Contigs)) +
  facet_wrap2(genus ~ ., nrow = 1, 
              strip = strip_themed(background_x = elem_list_rect(fill = genus_col))) +
  geom_col(position = position_stack(), width = 0.79)+
  scale_fill_manual(values=col_fill, breaks = c('Matched', 'Unmatched'),
                    labels = c('Matched viral contigs', paste0('Unmatched viral contigs (',q_name,')')))+
  scale_y_continuous(expand = c(0,0), limits = c(0,11), breaks = c(0,5,10))+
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
    legend.position = "none",
    legend.background = element_rect(fill = 'transparent'),
    legend.title = element_blank(),
    legend.text = element_text(size=10),
    legend.direction = 'horizontal',
    legend.key.size = unit(4, 'mm')
  )


p0/p1/p2 + plot_layout(heights = c(5,5,5))&
  theme(plot.background = element_blank())
ggsave('graph/fig3fgh_diff_contig_16shost_R2_eachperiod.pdf', width = 7.6, height = 5.9)

# fig3i Mediation analysis (Prevotella) ----------------------------------------------------
df = read.xlsx('results/mediation_contigsPC1_to_16shost_binary_iphop_gsea.xlsx')
df = df %>% filter(prop.pv<0.05) %>% mutate(M = str_remove(M, '^.__')) %>% 
  mutate(M = paste0(M, '_', period_bact))

# barplot for mediation effects
df_effect = df %>% select(M, ADE, ACME) %>% melt(id.vars = 'M')
p1 = ggplot(df_effect, aes(x=M, y=value, fill=variable))+
  geom_col(width = 0.5)+
  geom_hline(yintercept = 0, linetype=2, color='grey30')+
  scale_x_discrete(limits = c('Prevotella_T3','Prevotella_T2','Prevotella_T1'), 
                   position = 'top', expand=c(0,0.7))+
  scale_fill_manual(values = c('#3D5A80','#CA7E8D'), breaks = c('ADE','ACME'), labels=c('Direct effect','Indirect effect'))+
  coord_flip()+
  labs(y = 'Standardized effects')+
  theme_classic(base_line_size = 0.5)+
  theme(
    legend.position = 'top', legend.title = element_blank(),
    axis.title.y = element_blank(),
    axis.text.y = element_blank(),
    axis.title.x = element_text(size = 12, color = "black"), 
    axis.text.x = element_text(size = 9, color = "grey10"),
    axis.ticks.length = unit(1.5, 'mm')
  )
# network plot for mediation proportions
nodes = data.frame(
  name = c('B', 'S', 'A', 'Bv', 'Sv', 'Av', 'p1', 'p2', 'p3'),
  x = c(1, 1, 1, 2, 2, 2, 4.2, 4.2, 4.2),
  y = c(1, 2, 3, 1, 2, 3, 1.5, 2, 2.5),
  type = c('virus','virus','virus','host','host','host',NA,NA,NA)
)
edges = data.frame(
  from = c('B', 'Bv', 'S', 'Sv', 'A', 'Av'),
  to = c('Bv', 'p1', 'Sv', 'p2', 'Av', 'p3'),
  prop = c(df[df$M=='Prevotella_T3','prop'], df[df$M=='Prevotella_T3','prop'],
           df[df$M=='Prevotella_T2','prop'], df[df$M=='Prevotella_T2','prop'],
           df[df$M=='Prevotella_T1','prop'], df[df$M=='Prevotella_T1','prop']),
  pv = c(df[df$M=='Prevotella_T3','prop.pv'], df[df$M=='Prevotella_T3','prop.pv'],
         df[df$M=='Prevotella_T2','prop.pv'], df[df$M=='Prevotella_T2','prop.pv'],
         df[df$M=='Prevotella_T1','prop.pv'], df[df$M=='Prevotella_T1','prop.pv'])
)
edges = edges %>% mutate(
  x = (nodes$x[match(from, nodes$name)] + nodes$x[match(to, nodes$name)]) / 2,
  y = (nodes$y[match(from, nodes$name)] + nodes$y[match(to, nodes$name)]) / 2,
  angle = atan2(nodes$y[match(to, nodes$name)] - nodes$y[match(from, nodes$name)],
                nodes$x[match(to, nodes$name)] - nodes$x[match(from, nodes$name)]) * 180 / pi
) %>% select(-x, -y) %>% 
  mutate(
    prop100_str = sprintf("'%.1f'", prop * 100), 
    pv_str = sprintf("'%.3f'", pv),
    plotmath_label = paste0(prop100_str, "*'%'*','~italic(P)==", pv_str)
  ) %>% 
  mutate(x = nodes$x[match(from, nodes$name)], 
         y = nodes$y[match(from, nodes$name)], 
         xend = nodes$x[match(to, nodes$name)], 
         yend = nodes$y[match(to, nodes$name)])

col_period = colorspace::lighten(c('T1'='#f5d89a','T2'='#9bd7c7','T3'='#bce0f7'),0.5)
col_type = c('#5e7470','#fdd14c')
p2 = ggplot() +
  annotate("rect", xmin = 0.5, xmax = 1.5, ymin = 0.5, ymax = 3.5, alpha = 0.5, fill = col_period[1]) +
  annotate("rect", xmin = 1.5, xmax = 2.5, ymin = 2.5, ymax = 3.5, alpha = 0.5, fill = col_period[1]) +
  annotate("rect", xmin = 1.5, xmax = 2.5, ymin = 1.5, ymax = 2.5, alpha = 0.5, fill = col_period[2]) +
  annotate("rect", xmin = 1.5, xmax = 2.5, ymin = 0.5, ymax = 1.5, alpha = 0.5, fill = col_period[3]) +
  annotate("text", x = 0.74, y = 3.31, label = "T1", fontface='bold') +
  annotate("text", x = 1.74, y = 2.31, label = "T2", fontface='bold') +
  annotate("text", x = 1.74, y = 1.31, label = "T3", fontface='bold') +
  geom_segment(data = edges, aes(x = x, y = y, xend = xend, yend = yend, size = abs(prop)), 
               color = "grey10", linetype=2)+
  geom_text(data = edges %>% filter(to %in% c('p1','p2','p3')), 
            aes(x = (x+xend)/2-0.1, y = (y+yend)/2, angle = angle, label = plotmath_label),
            parse = TRUE, color = '#E66101', vjust = -0.5, hjust = 0.5, size=3.5)+
  geom_point(data = nodes %>% filter(!is.na(type)), aes(x = x, y = y, fill=type), 
             size = 10.5, stroke=0.7, shape=21, color = "black", show.legend = F)+
  annotate("rect", xmin = 3.8, xmax = 4.2, ymin = 1.1, ymax = 2.9, fill = '#87B4D4')+
  annotate("text", x = 4, y = 2, label='Preterm', color='white', angle=-90, size=5.5)+
  annotate("text", x = 2, y = 0.4, label='Prevotella', color='#5e7470', size=4, vjust = 1)+
  annotate("text", x = 1, y = 0.4, label='Prevotella\nphages', color='#fdbc03', size=4, vjust = 1)+
  scale_fill_manual(values = col_type)+
  scale_size_continuous(range = c(0.52,1), breaks = 0.4, limits = c(0.25, 0.55),
                        labels = 'Mediation proportion')+
  scale_x_continuous(expand = c(0,0))+
  scale_y_continuous(expand = c(0,0), limits = c(0.4, 3.6))+
  coord_cartesian(clip = "off") + # 显示面板外文字
  theme_void()+
  theme(legend.position = 'top', legend.title = element_blank())
p1 + p2 + plot_layout(guides = 'collect', widths = c(4.4, 10)) +
  plot_annotation(theme = theme(legend.position = "none", plot.margin = margin(0,1,0,4,'mm'),
                                plot.background = element_blank()))
ggsave('graph/fig3i_mediation_Prevotella.pdf', width=5.3, height = 3.5, device = cairo_pdf)

# fig3j Mediation analysis (Klebsiella) -----------------------------------------
df = read.xlsx('results/mediation_16shost_to_contigsPC1_binary_iphop_gsea.xlsx')
df = df %>% filter(prop.pv<0.05) %>% mutate(X = str_remove(X, '^g__'))

# barplot for mediation effects
df_effect = df %>% select(X, ADE, ACME) %>% melt(id.vars = 'X')
p1 = ggplot(df_effect, aes(x=X, y=value, fill=variable))+
  geom_col(width = 0.5)+
  geom_hline(yintercept = 0, linetype=2, color='grey30')+
  scale_x_discrete(limits=c('Klebsiella'), position = 'top', expand=c(0,0.7))+
  scale_y_continuous(breaks = c(0,0.05,0.1))+
  scale_fill_manual(values = c('#3D5A80','#CA7E8D'), breaks = c('ADE','ACME'), labels=c('Direct effect','Indirect effect'))+
  coord_flip()+
  labs(y = 'Standardized effects')+
  theme_classic(base_line_size = 0.5)+
  theme(
    legend.position = 'top', legend.title = element_blank(),
    axis.title.y = element_blank(),
    axis.text.y =  element_blank(),
    axis.title.x = element_text(size = 12, color = "black"), 
    axis.text.x = element_text(size = 9, color = "grey10"),
    axis.ticks.length = unit(1.5, 'mm')
  )
# network plot for mediation proportions
nodes = data.frame(
  name = c('S','Sv','p2'),
  x = c(1, 2, 4),
  y = c(2, 2, 2),
  type = c('host','virus',NA)
)
edges = data.frame(
  from = c('S', 'Sv'),
  to = c('Sv', 'p2'),
  prop = c(df[df$X=='Klebsiella','prop'], df[df$X=='Klebsiella','prop']),
  pv = c(df[df$X=='Klebsiella','prop.pv'], df[df$X=='Klebsiella','prop.pv'])
)
edges = edges %>% mutate(
  x = (nodes$x[match(from, nodes$name)] + nodes$x[match(to, nodes$name)]) / 2,
  y = (nodes$y[match(from, nodes$name)] + nodes$y[match(to, nodes$name)]) / 2,
  angle = atan2(nodes$y[match(to, nodes$name)] - nodes$y[match(from, nodes$name)],
                nodes$x[match(to, nodes$name)] - nodes$x[match(from, nodes$name)]) * 180 / pi
) %>% select(-x, -y) %>% 
  mutate(
    prop100_str = sprintf("'%.1f'", prop * 100), 
    pv_str = sprintf("'%.3f'", pv),
    plotmath_label = paste0(prop100_str, "*'%'*','~italic(P)==", pv_str)
  ) %>% 
  mutate(x = nodes$x[match(from, nodes$name)], 
         y = nodes$y[match(from, nodes$name)], 
         xend = nodes$x[match(to, nodes$name)], 
         yend = nodes$y[match(to, nodes$name)])

col_period = colorspace::lighten(c('T1'='#f5d89a','T2'='#9bd7c7','T3'='#bce0f7'),0.5)
col_type = c('#5e7470','#fdd14c')
p2 = ggplot() +
  annotate("rect", xmin = 0.5, xmax = 2.5, ymin = 1.5, ymax = 2.5, alpha = 0.5, fill = col_period[1]) +
  annotate("text", x = 0.74, y = 2.31, label = "T1", fontface='bold')+
  geom_segment(data = edges, aes(x = x, y = y, xend = xend, yend = yend, size = prop), 
               color = "grey10", linetype=2)+
  geom_text(data = edges %>% filter(to %in% c('p2')), 
            aes(x = (x+xend)/2-0.1, y = (y+yend)/2, angle = angle, label = plotmath_label),
            parse = TRUE, color = '#E66101', vjust = -0.5, hjust = 0.5, size=3.5)+
  geom_point(data = nodes %>% filter(!is.na(type)), aes(x = x, y = y, fill=type), 
             size = 10.5, stroke=0.7, shape=21, color = "black", show.legend = F)+
  annotate("rect", xmin = 3.6, xmax = 4.0, ymin = 1.4, ymax = 2.6, fill = '#87B4D4')+
  annotate("text", x = 3.8, y = 2, label='Preterm', color='white', angle=-90, size=5.5)+
  annotate("text", x = 1, y = 1.2, label='Klebsiella', color='#5e7470', size=4, vjust=1)+
  annotate("text", x = 2, y = 1.2, label='Klebsiella\nphages', color='#fdbc03', size=4, vjust=1)+
  scale_fill_manual(values = col_type)+
  scale_size_continuous(range = c(0.52,1), breaks = 0.3, limits = c(0.25, 0.55),
                        labels = 'Mediation proportion')+
  scale_x_continuous(expand = c(0,0))+
  coord_cartesian(clip = "off") +
  scale_y_continuous(expand = c(0,0), limits = c(1.2, 2.8))+
  theme_void()+
  theme(legend.position = 'top', legend.title = element_blank())

p1 + p2 + plot_layout(guides = 'collect', widths = c(4, 10))&
  theme(legend.position = "top",
        legend.direction = 'vertical',
        legend.key.size = unit(7, 'mm'),
        legend.text = element_text(size = 10),
        plot.margin = margin(0,1,0,4,'mm'),
        plot.background = element_blank())
ggsave('graph/fig3i_mediation_Klebsiella.pdf', width=4.8, height = 2.7, device = cairo_pdf)
