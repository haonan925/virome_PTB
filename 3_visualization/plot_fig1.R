###############################################################################
# Visualization and statistical testing for Figure 1, Figure S1, and Figure S2
###############################################################################
library(dplyr)
library(data.table)
library(stringr)
library(reshape2)
library(openxlsx)
library(ggplot2)
library(patchwork)
library(vegan)
library(ggh4x)
library(patchwork)
source('help_func.R')
select = dplyr::select

# figS1a Sample collection timing ------------------------------
data = readRDS('data/id_cov_long.rds')
data = data %>% select(id, group, period, wk, wk_delivery)
data = rbind(data %>% select(id, group, period, wk), 
             unique(data %>% select(id, group, wk = wk_delivery)) %>% 
               mutate(period='Delivery', .after=id))
id_order = data %>% filter(period=='Delivery') %>% arrange(desc(wk)) %>% pull(id)
data$id = factor(data$id, levels = id_order)

col_group = c('#7eabcb','#f591b6')
ggplot(data, aes(wk, id))+
  geom_segment(data=data %>% filter(period=='Delivery'),
               aes(x=6,xend=wk, y=id, yend=id), linewidth=0.1, color='grey30')+
  geom_point(aes(color=period, shape=period), size = 2.2)+
  scale_x_continuous(expand = c(0,0), limits = c(6, 44))+
  scale_shape_manual(values = c(3,15,15,15))+
  scale_color_manual(values = c('darkred','#e6b94d','#45b5a0','#5ea7db'))+
  facet_grid2(group~., scales = 'free_y', switch = 'y',
              strip = strip_themed(background_y= elem_list_rect(fill = col_group, size=c(0.5,0.5))))+
  labs(x='Gestational weeks', y='Sample ID', color='Period', shape='Period')+
  theme_classic()+
  theme(legend.position = c(0.92, 0.92), strip.placement = 'outside',
        axis.ticks.length.y = unit(0,'mm'),
        axis.text.x = element_text(color='black'),
        axis.text.y = element_text(size=7.5),
        axis.title = element_text(size = 12),
        strip.text = element_text(size = 12, color = 'white', face = 'bold'))
ggsave('graph/figS1a_sample_wk_300.pdf', width = 6.3, height = 9.2, device = cairo_pdf)

# fig1b Sequence length and GC content distribution ------------------------
library(ggpubr)
df = fread('data/all_GC_length_quality.txt')
df2 = fread('data/GC_length_taxa.txt')
df = df %>% filter(contig.id %in% df2$contig.id) %>% 
  mutate(log_len = log10(length))

qc_col = c("#ff7d00","#f9c74f","#15616d")
p1 = ggplot(df, aes(x = log_len, fill = checkv_quality))+
  geom_histogram(alpha = 0.8, bins = 50)+
  labs(x=expression("Viral sequence length ("*log[10]*", bp)"),
       y = 'Frequence')+
  scale_x_continuous(limits = c(2.98,6.02), expand = c(0,0))+
  scale_y_continuous(expand = c(0,10))+
  scale_fill_manual(values = qc_col)+
  theme_classic(base_line_size = 0.4)+
  theme(axis.title = element_text(size = 12, color = "black"),
        axis.text = element_text(size = 10, color = 'black'),
        legend.title = element_blank(),
        legend.direction = 'vertical',
        legend.position = c(0, 1), legend.justification = c(0,1),
        legend.background = element_blank(),
        legend.key.size = unit(3.5, 'mm'),
        plot.background = element_blank())
p2 = ggplot(df, aes(x = GC, fill = checkv_quality))+
  geom_histogram(alpha = 0.8, bins = 50)+
  labs(x='GC content (%)', y='Frequence')+
  scale_y_continuous(expand = c(0,5))+
  scale_fill_manual(values = qc_col)+
  theme_classic(base_line_size = 0.4)+
  theme(axis.title = element_text(size = 12, color = "black"),
        axis.text = element_text(size = 10, color = 'black'),
        legend.position = 'none',
        plot.background = element_blank())
p1 / p2
ggsave('graph/fig1b_viral_contig_quality.pdf', width = 3.6, height =3.6)

# fig1c Characterization of viral contigs --------------------------------
df1 = data.frame(type=c("dsDNA","ssDNA","Unassigned"), prop=c(0.817,0.157,0.026))
df2 = data.frame(type=c("Circularity","Non-circularity"), prop=c(0.350,0.650))
df3 = data.frame(type=c("Bacteriophage","Eukaryotic virus","Unassigned"), prop=c(0.757, 0.022,0.221))
col1 = c("#9189a2","#d87c4c")
col2 = c("#e5c494","#245294")
col3 = c("#deb1a6","#347887", "#b3b3b3")

p1 = ggplot(df1, aes(x = 3, y = prop, fill = type)) + 
  geom_col(width = 1.5, color = 'white') + 
  coord_polar(theta = "y")+ 
  xlim(c(0.2,3.8))+ 
  scale_fill_manual(values = col1, limits=c("dsDNA","ssDNA"),na.value = '#b3b3b3')+
  theme_void()+  
  geom_text(aes(label = paste0(prop*100,'%')),
            position = position_stack(vjust = 0.5),size = 2.65)+
  labs(fill="") 
p2 = ggplot(df2, aes(x = 3, y = prop, fill = type)) + 
  geom_col(width = 1.5, color = 'white') + 
  coord_polar(theta = "y")+ 
  xlim(c(0.2,3.8))+ 
  scale_fill_manual(values = col2)+
  theme_void()+  
  geom_text(aes(label = sprintf('%.1f%%',100*prop), color=type), show.legend = F,
            position = position_stack(vjust = 0.5),size = 2.65)+
  scale_color_manual(values=c('black','black'))+
  labs(fill="")+
  theme(plot.margin = margin(r=4, l=4, unit='mm'))
p3 = ggplot(df3, aes(x = 3, y = prop, fill = type)) + 
  geom_col(width = 1.5, color = 'white') + 
  coord_polar(theta = "y")+ 
  xlim(c(0.2,3.8))+ 
  scale_fill_manual(values = col3)+
  theme_void()+  
  geom_text(aes(label = paste0(prop*100,'%')), 
            position = position_stack(vjust = 0.5), size = 2.65)+
  labs(fill="")
(p1 + p2 + p3) + plot_layout(guides = 'collect')&
  guides(fill = guide_legend(nrow=2))&
  theme(legend.position = 'bottom',
        legend.title = element_blank(),
        legend.key.size = unit(4,'mm'),
        legend.text = element_text(size=6.5, margin = margin(l = 0.5, r = 0, unit = 'mm')),
        plot.background = element_blank())
ggsave('graph/fig1c_virus_type.pdf', width = 3.8, height = 2)

# fig1d Rarefaction curve --------------------------------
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

load('results/virus_rarecurve.rdata')
df = bind_rows(rarecurve_data)
df = df %>% left_join(vdata %>% select(1:4))
# Group-wise plotting
col_group = colorspace::lighten(c('#7eabcb','#f591b6'), amount = 0.05)
col_period = c('T1'='#f5d89a','T2'='#9bd7c7','T3'='#bce0f7')
ggplot(df, aes(x = x, y = y, color = group, group = sample))+
  facet_wrap2(~period, nrow = 1, 
              strip = strip_themed(background_x = elem_list_rect(fill = col_period)))+
  geom_line(alpha = 0.8, linewidth = 0.4)+
  scale_x_continuous(limits = c(0, 3e+7), breaks = seq(0,3e+7,1e+7), 
                     labels = seq(0,3,1))+
  scale_color_manual(values = col_group) +
  labs(x = expression("Number of viral sequences (" %*% 10^7 * ")"), 
       y = "Number of viral contigs") +
  theme_bw(base_rect_size = 0.4)+
  theme(
    axis.title = element_text(size = 11),
    axis.text = element_text(color = 'black', size = 10),
    strip.text = element_text(size = 11, color = 'black'),
    legend.position = c(1, 0), legend.justification = c(1,0),
    legend.title = element_blank(), legend.background = element_blank(),
    legend.text = element_text(size=9.5),
    legend.key.size = unit(4.5,'mm'),
    panel.grid= element_line(linetype = 2, linewidth = 0.2),
    plot.background = element_blank()
  )
ggsave('graph/fig1d_virus_rarecurve_each_sample.pdf', width=5.32, height = 2.3)

# fig1e Distribution of rare, common, and core viruses --------------------------------
df = read.xlsx('results/virome_abundance_table.xlsx')
df = df %>% mutate(type = case_when(mean_abund>1e-5 & prevalence>0.8 ~ 'Core virus',
                                    mean_abund>1e-5 & prevalence>0.2 ~'Common virus',
                                    .default = 'Rare virus'))
table(df$type)
# write.xlsx(df, 'results/virome_abundance_table.xlsx')
p1 = ggplot(df, aes(x=prevalence))+
  annotate("rect", xmin=0, xmax=0.2, ymin=0, ymax=1, fill="#bc4749", alpha=0.05) +
  annotate("rect", xmin=0.2, xmax=0.8, ymin=0, ymax=1, fill="#0077b6", alpha=0.05) +
  annotate("rect", xmin=0.8, xmax=1.0, ymin=0, ymax=1, fill="#386641", alpha=0.05) +
  geom_vline(xintercept=c(0.2, 0.8), linetype="dashed", color="gray70")+
  stat_ecdf(linewidth=0.4, color="#003049") +
  annotate("text", x=0.02, y=0.97, label="Rare", fontface="bold", color="#bc4749", size=3, hjust=0) +
  annotate("text", x=0.22, y=0.97, label="Common", fontface="bold", color="#0077b6", size=3, hjust=0) +
  annotate("text", x=0.82, y=0.97, label="Core", fontface="bold", color="#386641", size=3, hjust=0) +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0), 
                     breaks = seq(0, 1, 0.2), labels = seq(0, 100, 20)) +
  scale_y_continuous(limits = c(0, 1), expand = c(0, 0), 
                     breaks = seq(0, 1, 0.2), labels = seq(0, 100, 20)) +
  labs(x='Prevalence (%)', y='Cumulative proportion (%)')+
  theme_bw()+
  theme(
    panel.grid = element_blank(),
    panel.background = element_blank(),
    axis.title = element_text(size = 12, color = "black"),
    axis.text = element_text(size = 10, color = 'black'),
    plot.margin = margin(2,3,1,1,'mm')
  )

p2 = ggplot(df, aes(x=mean_abund))+
  geom_vline(xintercept=1e-5, linetype="dashed", color="gray70")+
  stat_ecdf(linewidth=0.3, color="#ff9e22") +
  scale_x_log10(limits=c(1e-8, 1e-2), expand=c(0,0.1),
                breaks = c(1e-7, 1e-5, 1e-3),
                labels = do.call(expression, lapply(paste(c(-7,-5,-3)), function(x) bquote("10"^.(x)))))+
  scale_y_continuous(limits = c(0, 1), expand = c(0, 0), 
                     breaks = seq(0, 1, 0.25), labels = seq(0, 100, 25))+
  annotate("text", x=1.02e-8, y=0.95, label="Rare", fontface="bold", color="#bc4749", size=2.5, hjust=0) +
  annotate("text", x=1.27e-5, y=0.85, label="Common", fontface="bold", color="#0077b6", size=2.5, hjust=0) +
  annotate("text", x=1.27e-5, y=0.95, label="Core", fontface="bold", color="#386641", size=2.5, hjust=0) +
  labs(x='Mean abundance', y='')+
  theme_bw()+
  theme(
    panel.background = element_rect(fill='white'),
    panel.grid = element_blank(),
    axis.title = element_text(size = 9, color = "black"),
    axis.text = element_text(size = 8, color = 'black')
  )

layout = c(area(1, 1, 20, 20),
           area(8, 8, 19, 19))
p1 + p2 + plot_layout(design = layout)
ggsave('graph/fig1e_core_virus_definition.pdf', width = 4, height = 3.8)


# figS1b Venn diagram of rare, common, and core viruses ------------------------------
library(eulerr)
library(cowplot)
df = read.xlsx('results/virome_abundance_table.xlsx')
# core
core_T1 = df %>% filter(prevalence_T1>0.8 & mean_abund_T1>1e-5) %>% pull(contig.id)
core_T2 = df %>% filter(prevalence_T2>0.8 & mean_abund_T2>1e-5) %>% pull(contig.id)
core_T3 = df %>% filter(prevalence_T3>0.8 & mean_abund_T3>1e-5) %>% pull(contig.id)

venn_list = list('T1'=core_T1, 'T2'=core_T2, 'T3'=core_T3)
p1 = plot(euler(venn_list, shape = "circle"),
     quantities = list(cex=1), labels = T, 
     main = 'Core virus', 
     edges = list(col = "white", lex = 1.5),
     fills = list(fill = c('#f5d89a','#9bd7c7','#bce0f7'), alpha=0.8))
plot_grid(p1)+
  theme(plot.margin = margin(2,1,1,1,'mm'),
        plot.background = element_rect(fill='white', color='transparent'))
ggsave('graph/figS1b_core_virus_vennplot.pdf', width = 4, height = 4)

# common
common_T1 = df %>% filter(prevalence_T1>0.2 & mean_abund_T1>1e-5) %>% pull(contig.id)
common_T2 = df %>% filter(prevalence_T2>0.2 & mean_abund_T2>1e-5) %>% pull(contig.id)
common_T3 = df %>% filter(prevalence_T3>0.2 & mean_abund_T3>1e-5) %>% pull(contig.id)

venn_list = list('T1'=common_T1, 'T2'=common_T2, 'T3'=common_T3)
p1 = plot(euler(venn_list, shape = "circle"),
          quantities = list(cex=1), labels = T, 
          main = 'Common virus', 
          edges = list(col = "white", lex = 1.5),
          fills = list(fill = c('#f5d89a','#9bd7c7','#bce0f7'), alpha=0.8))
plot_grid(p1)+
  theme(plot.margin = margin(2,1,1,1,'mm'),
        plot.background = element_rect(fill='white', color='transparent'))
ggsave('graph/figS1b_common_virus_vennplot.pdf', width = 4, height = 4)

# rare
rare_T1 = df %>% filter(prevalence_T1<0.2 | mean_abund_T1<1e-5) %>% pull(contig.id)
rare_T2 = df %>% filter(prevalence_T2<0.2 | mean_abund_T2<1e-5) %>% pull(contig.id)
rare_T3 = df %>% filter(prevalence_T3<0.2 | mean_abund_T3<1e-5) %>% pull(contig.id)

venn_list = list('T1'=rare_T1, 'T2'=rare_T2, 'T3'=rare_T3)
p1 = plot(euler(venn_list, shape = "circle"),
          quantities = list(cex=1), labels = T, 
          main = 'Rare virus', 
          edges = list(col = "white", lex = 1.5),
          fills = list(fill = c('#f5d89a','#9bd7c7','#bce0f7'), alpha=0.8))
plot_grid(p1)+
  theme(plot.margin = margin(2,1,1,1,'mm'),
        plot.background = element_rect(fill='white', color='transparent'))
ggsave('graph/figS1b_rare_virus_vennplot.pdf', width = 4, height = 4)

# fig1f Variance partitioning of viral community ----------------------------------
df = read.xlsx('results/margin_variance_explain_virus_relab_bray_grouped.xlsx')
df = rbind(df %>% select(period, var_name, R2=R2_preterm, pv=pv_preterm) %>% mutate(group='Preterm'),
           df %>% select(period, var_name, R2=R2_term, pv=pv_term) %>% mutate(group='Term'))
df = df %>% mutate(var_name = case_match(var_name, 'wk' ~ "Gestational age",
                                         'age' ~ "Maternal age",
                                         'BMI_prep' ~ "Pre-pregnancy BMI",
                                         'parity'~'Parity',
                                         'smk' ~ "Smoking status",
                                         'drk' ~ "Alcohol consumption",
                                         'no_inflam_prep' ~ "Pre-pregnancy inflammation",
                                         "cat_vege"~"Vegetables",
                                         "cat_fruit"~"Fruits",
                                         "cat_meat"~'Meat',
                                         "cat_egg"~'Eggs',
                                         "cat_dairy"~'Dairy',
                                         "cat_carbo"~'Total fast carbohydrates',
                                         'transit_grp2' ~ 'Gut transit time'),
                   text = case_when(pv <= 0.001 ~ '***',
                                    pv <= 0.01 ~ '**',
                                    pv <= 0.05 ~ '*', 
                                    pv <= 0.1 ~ '+', .default = ''))
df$group = factor(df$group, levels = c('Preterm','Term'))
var_order = c("Gestational age", "Maternal age", "Pre-pregnancy BMI", 'Parity',
              "Smoking status", "Alcohol consumption", "Pre-pregnancy inflammation", 
              "Vegetables", "Fruits", 'Meat', 'Eggs', 'Dairy', 
              'Total fast carbohydrates', 'Gut transit time')
df$var_name = factor(df$var_name, levels=rev(var_order))

# period-specific
df$R2 = pmin(df$R2, 0.067)
col_group = colorspace::lighten(c('#7eabcb','#f591b6'), amount = 0.3)
ggplot(df, aes(x=period, y=var_name))+
  facet_wrap2(~group, nrow = 1, 
              strip = strip_themed(background_x = elem_list_rect(fill = col_group, size=rep(0.5,2))))+
  geom_point(aes(color=R2*100, size=R2*100))+
  scale_size_continuous(range = c(0.1,6.5))+
  scale_color_gradient(low = "#f7f7f7", high = "#bf3e3e", breaks=c(2,4,6))+
  geom_text(data=df %>% filter(text!='+'), aes(label=text), vjust = 0.7, hjust = 0.5)+
  geom_text(data=df %>% filter(text=='+'), aes(label=text), hjust = 0.5, size = 2.9)+
  labs(color = 'Variance explained (%)')+
  guides(size = 'none', color = guide_colorbar(
    barheight = unit(2, "mm"),
    barwidth = unit(23, "mm"),
    ticks.linewidth = 0.2
  ))+
  theme_bw(base_line_size = 0.3)+
  theme(axis.text = element_text(color='black', size=9),
        panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(linetype = 2),
        legend.direction = 'horizontal',
        legend.title.position = 'top',
        legend.position = c(-0.3,1.04), 
        legend.background = element_rect(fill='transparent'),
        legend.text = element_text(size=6.5, vjust = 3),
        legend.title = element_text(size=7.5),
        legend.key.size = unit(3,'mm'),
        axis.title = element_blank(),
        plot.background = element_blank(),
        strip.text = element_text(size = 9, color = 'white',face = 'bold'))
ggsave('graph/fig1f_variance_explained_virus.pdf', width = 4, height = 3.2)

# fig1g Viral family composition profiling (top5) ------------------------------------------------
family_info = read.xlsx('data/virome_family_info.xlsx')
family_sel = family_info$Family
df_raw = readRDS('data/virome_family_relab.rds')
df_rel = cbind(df_raw %>% select(1:4), decostand(df_raw %>% select(all_of(family_sel)), 'total', 1))
df_long = df_rel %>% reshape2::melt(id.vars = 1:4, variable.name = "Family", value.name = "value")
# individual top5 abundance
rank_df = df_long %>%
  filter(Family != 'Unassigned') %>%
  group_by(id, Family) %>%
  summarise(mean_val = mean(value), .groups = 'drop') %>%
  group_by(id) %>%
  arrange(id, desc(mean_val)) %>%
  mutate(
    rank = row_number(),
    rank_label = ifelse(rank <= 5, sprintf("Top%d", rank), "Others")
  ) %>%
  ungroup() %>%
  select(id, Family, rank_label)
df_merged = df_long %>%
  left_join(rank_df, by = c("id", "Family")) %>%
  mutate(rank_label = ifelse(Family == 'Unassigned', 'Unassigned', rank_label)) %>%
  group_by(sample, id, period, group, rank_label) %>%
  summarise(value = sum(value), .groups = 'drop')
# sort labels
rank_levels = c(sprintf("Top%d", 1:5), "Others", "Unassigned")
df_merged$rank_label = factor(df_merged$rank_label, levels = rank_levels)
# sort individuals
id_order = df_merged %>% 
  filter(rank_label == 'Top1') %>% 
  group_by(id) %>% 
  summarise(mean_top1 = mean(value), .groups = 'drop') %>% 
  arrange(desc(mean_top1)) %>% 
  pull(id)

df_merged$id = factor(df_merged$id, levels = id_order)

col_family = c("#7e75a6", "#FFB65D", "#B44A8D", "#C0E56B", "#FF8066",
               "#F3E5AB", "grey90")
p1 = ggplot(df_merged %>% filter(group == 'Preterm'), 
            aes(x = period, y = value, fill = rank_label)) +
  facet_wrap(~id, nrow = 5) +
  scale_fill_manual(values = col_family) +
  scale_y_continuous(expand = c(0, 0)) +
  geom_col(position = position_stack()) +
  labs(fill = 'Viral family rank (per individual)', y = 'Preterm') +
  theme_bw() +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE)) +
  theme(strip.background = element_blank(),
        strip.text = element_blank(),
        legend.position = 'bottom',
        axis.title.y = element_text(color = 'black', size = 12, face = 'bold'),
        axis.title.x = element_blank(),
        axis.text.x = element_text(color = 'black'),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        panel.grid = element_blank(),
        plot.background = element_rect(fill = 'white'),
        plot.margin = margin(2, 2, 2, 2, 'mm'))
p2 = ggplot(df_merged %>% filter(group == 'Term'), 
            aes(x = period, y = value, fill = rank_label)) +
  facet_wrap(~id, nrow = 5) +
  scale_fill_manual(values = col_family) +
  scale_y_continuous(expand = c(0, 0)) +
  geom_col(position = position_stack()) +
  labs(fill = 'Viral family rank (per individual)', y = 'Term') +
  theme_bw() +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE)) +
  theme(strip.background = element_blank(),
        strip.text = element_blank(),
        legend.position = 'bottom',
        axis.title.y = element_text(color = 'black', size = 12, face = 'bold'),
        axis.title.x = element_blank(),
        axis.text.x = element_text(color = 'black'),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        panel.grid = element_blank(),
        plot.background = element_rect(fill = 'white'),
        plot.margin = margin(2, 2, 2, 2, 'mm'))

# distance distributions for the preterm group
library(ggsignif)
vdata = readRDS('data/virome_family_relab.rds')
vdata = vdata %>% filter(group=='Preterm')
vdist = vegdist(vdata %>% select(Siphoviridae:Anelloviridae), 'bray')
vdist = as.matrix(vdist)
# Subsetting specific pairwise distances
within_id = get_dist_pair(vdata$id)
dist_id = sapply(1:nrow(within_id), function(k) vdist[within_id[k,1],within_id[k,2]])
within_period = get_dist_pair(vdata$period)
dist_period = sapply(1:nrow(within_period), function(k) vdist[within_period[k,1],within_period[k,2]])

df = rbind(data.frame(type='Within individual', dist=dist_id),
           data.frame(type='Within period', dist=dist_period))
format.pval(wilcox.test(df$dist~df$type)$p.value, digits = 3, eps = 1e-100) # 5.82e-62
p3 = ggplot(df, aes(x=type, y=dist, color=type))+
  geom_boxplot()+
  scale_color_manual(values = c('#1d2d44','#8daa9d'))+
  geom_signif(comparisons = list(c("Within individual", "Within period")), 
              annotations = "5.82 %*% 10^{-62}", vjust = 0, parse = T)+
  labs(y = 'Bray-Curtis dissimilarity')+
  coord_cartesian(clip = 'off')+
  theme_classic(base_line_size = 0.5)+
  theme(axis.title.x = element_blank(),
        axis.title.y = element_text(size = 10, color = "black", 
                                    vjust = 1.9, hjust = 0.5, angle = 90),
        axis.text.x = element_text(size = 10, color = "black", angle = 30, hjust=1), 
        axis.text.y = element_text(size = 9, color = "grey10", 
                                   vjust = 0.5, hjust = 0.5, angle = 0),
        axis.ticks.length = unit(1.5, 'mm'), 
        legend.position = 'none')

# distance distributions for the term group
vdata = readRDS('data/virome_family_relab.rds')
vdata = vdata %>% filter(group=='Term')
vdist = vegdist(vdata %>% select(Siphoviridae:Anelloviridae), 'bray')
vdist = as.matrix(vdist)
# Subsetting specific pairwise distances
within_id = get_dist_pair(vdata$id)
dist_id = sapply(1:nrow(within_id), function(k) vdist[within_id[k,1],within_id[k,2]])
within_period = get_dist_pair(vdata$period)
dist_period = sapply(1:nrow(within_period), function(k) vdist[within_period[k,1],within_period[k,2]])

df = rbind(data.frame(type='Within individual', dist=dist_id),
           data.frame(type='Within period', dist=dist_period))
format.pval(wilcox.test(df$dist~df$type)$p.value, digits = 3, eps = 1e-100) # 7.27e-54
p4 = ggplot(df, aes(x=type, y=dist, color=type))+
  geom_boxplot()+
  scale_color_manual(values = c('#1d2d44','#8daa9d'))+
  geom_signif(comparisons = list(c("Within individual", "Within period")), 
              annotations = "7.27 %*% 10^{-54}", vjust = 0, parse = T)+
  labs(y = 'Bray-Curtis dissimilarity')+
  coord_cartesian(clip = 'off')+
  theme_classic(base_line_size = 0.5)+
  theme(axis.title.x = element_blank(),
        axis.title.y = element_text(size = 10, color = "black", 
                                    vjust = 1.9, hjust = 0.5, angle = 90),
        axis.text.x = element_text(size = 10, color = "black", angle = 30, hjust=1), 
        axis.text.y = element_text(size = 9, color = "grey10", 
                                   vjust = 0.5, hjust = 0.5, angle = 0),
        axis.ticks.length = unit(1.5, 'mm'), 
        legend.position = 'none')
p12 = p1/p2
p34 = p3/p4
(p12 | p34) +plot_layout(widths = c(4.5, 1), guides = 'collect')+
  plot_annotation(theme = theme(legend.position = "top"))&
  theme(legend.text = element_text(face = "italic"),
        plot.background = element_blank())
ggsave('graph/fig1g_virus_family_similarity_4.pdf', width = 9, height = 8, device = cairo_pdf)

# figS2 Viral family composition profiling -------------------------------------
family_info = read.xlsx('data/virome_family_info.xlsx')
# Rename viral family
family_info = family_info %>% mutate(Family_short = clean_vcontact_name(Family), .after = Family)
family_sel = family_info %>% pull(Family)
df = readRDS('data/virome_family_relab.rds')
df = cbind(df %>% select(1:4), decostand(df %>% select(all_of(family_sel)), 'total', 1))
# Top 30 most abundant taxa; remaining classified as "Others".
f_order = sort(colMeans(df %>% select(all_of(family_sel))), decreasing = T)
top_n = 30
df$Others = rowSums(df %>% select(all_of(names(f_order)[top_n:450])))
f_order = c(setdiff(names(f_order)[1:(top_n - 1)], 'Unassigned'), 'Others', 'Unassigned')
f_short = family_info$Family_short[match(f_order, family_info$Family)]
names(f_short) = NULL; f_short[is.na(f_short)] = 'Others'
df = df %>% select(sample, id, period, group, all_of(f_order)) %>% 
  reshape2::melt(id.vars = 1:4)
# Individual sorting based on dominant viral abundance
id_order = df %>% group_by(id, variable) %>% 
  summarise(value = mean(value)) %>% group_by(id) %>% 
  filter(variable != 'Others') %>%
  filter(value == max(value)) %>% ungroup() %>% 
  mutate(variable = factor(variable, levels = f_order)) %>% 
  arrange(variable, desc(value)) %>% 
  pull(id)

df$id = factor(df$id, levels = id_order)
df$variable = factor(df$variable, levels = f_order)

col_family = c(
  "#7e75a6", "#FFB65D", "#B44A8D", "#C0E56B", "#FF8066",
  "#7EAAF0", "#48B5A3", "#D4A373", "#E098B0", "#A3B18A",
  "#88C5CC", "#DEAB5E", "#8D93C8", "#D08C86", "#8ECCA6",
  "#7998B5", "#FFAEA5", "#B58A7E", "#B89CBA", "#D1B26F",
  "#85B59C", "#D37B85", "#6CA2B7", "#C9C17F", "#E8B5CE",
  "#A9BCA3", "#E39B7D", "#9FA5D4", "#F3E5AB", "grey90"
)
p1 = ggplot(df %>% filter(group=='Preterm'), 
            aes(x=period, y=value, fill=variable))+
  facet_wrap(~id, nrow = 5)+
  scale_fill_manual(values = col_family, breaks = f_order, labels = f_short)+
  scale_y_continuous(expand = c(0,0))+
  geom_col(position = position_stack())+
  labs(fill='Virus families', y = 'Preterm')+
  theme_bw()+
  guides(fill=guide_legend(ncol=3))+
  theme(strip.background = element_blank(),
        strip.text = element_blank(),
        legend.position = 'bottom',
        axis.title.y = element_text(color = 'black', size = 12, face = 'bold'),
        axis.title.x = element_blank(),
        axis.text.x = element_text(color = 'black'),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        panel.grid = element_blank(),
        plot.background = element_rect(fill='white'),
        plot.margin = margin(2,2,2,2,'mm'))

p2 = ggplot(df %>% filter(group=='Term'), 
            aes(x=period, y=value, fill=variable))+
  facet_wrap(~id, nrow = 5)+
  scale_fill_manual(values = col_family, , breaks = f_order, labels = f_short)+
  scale_y_continuous(expand = c(0,0))+
  geom_col(position = position_stack())+
  labs(fill='Virus families', y = 'Term')+
  theme_bw()+
  guides(fill=guide_legend(ncol=3))+
  theme(strip.background = element_blank(),
        strip.text = element_blank(),
        legend.position = 'bottom',
        axis.title.y = element_text(color = 'black', size = 12, face = 'bold'),
        axis.title.x = element_blank(),
        axis.text.x = element_text(color = 'black'),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        panel.grid = element_blank(),
        plot.background = element_rect(fill='white'),
        plot.margin = margin(2,2,2,2,'mm'))

p1/p2 + plot_layout(guides = 'collect')&
  theme(legend.position = 'bottom',
        legend.text = element_text(margin = margin(l = 1.5, r = 10, unit = 'mm')))
ggsave('graph/figS2_virus_family_similarity.pdf', width = 9, height = 12, device = cairo_pdf)