########################################################################
# Visualization and statistical testing for Figure 1 and Figure S1
########################################################################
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
ggplot(df, aes(x = log_len, y = GC))+
  geom_point(aes(color = checkv_quality), shape=16, alpha = 0.6, size = 0.8)+
  labs(x=expression("Viral sequence length ("*log[10]*", bp)"),
       y='GC content (%)')+
  scale_x_continuous(limits = c(2.98,6.02), expand = c(0,0))+
  scale_color_manual(values = qc_col)+
  theme_classic(base_line_size = 0.4)+
  theme(axis.title = element_text(size = 12, color = "black"),
       axis.text = element_text(size = 10, color = 'black'),
       legend.title = element_blank(),
       legend.direction = 'vertical',
       legend.position = c(0, 1), legend.justification = c(0,1),
       legend.background = element_blank(),
       legend.key.size = unit(3.5, 'mm'),
       plot.background = element_blank())
ggsave('graph/fig1b_viral_contig_quality.pdf', width = 3.5, height =3.5)

# fig1c Characterization of viral contigs --------------------------------
df1 = data.frame(type=c("dsDNA","ssDNA"),
                 prop=c(0.84,0.16))
df2 = data.frame(type=c("Circularity","Non-circularity"),
                 prop=c(0.35,0.65))
df3 = data.frame(type=c("Bacteriophage","Eukaryotic virus","Unassigned"),
                 prop=c(0.95,0.02,0.02),
                 pos = c(0.52,0.005,0.062))
col1 = c("#9189a2","#d87c4c")
col2 = c("#e5c494","#1a3b6b")
col3 = c("#e5c1b9","#347887","#b3b3b3")

p1 = ggplot(df1, aes(x = 3, y = prop, fill = type)) + 
  geom_col(width = 1.5, color = 'white') + 
  coord_polar(theta = "y")+ 
  xlim(c(0.2,3.8))+ 
  scale_fill_manual(values = col1)+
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
  geom_text(aes(label = paste0(prop*100,'%'), color=type), show.legend = F,
            position = position_stack(vjust = 0.5),size = 2.65)+
  scale_color_manual(values=c('black','white'))+
  labs(fill="")+
  theme(plot.margin = margin(r=4, l=4, unit='mm'))
p3 = ggplot(df3, aes(x = 3, y = prop, fill = type)) + 
  geom_col(width = 1.5, color = 'white') + 
  coord_polar(theta = "y")+ 
  xlim(c(0.2,3.8))+ 
  scale_fill_manual(values = col3)+
  theme_void()+  
  geom_text(aes(label = paste0(prop*100,'%'), y=pos), size = 2.65)+
  labs(fill="")
p1 + p2 + p3 +plot_layout(guides = 'collect')&
  guides(fill = guide_legend(nrow=2))&
  theme(legend.position = 'bottom',
        legend.title = element_blank(),
        legend.text = element_text(size=8),
        legend.key.size = unit(4,'mm'))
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
df = c()
for (i in 1:length(rarecurve_data)) {
  sample = vdata$sample[i]
  x = as.numeric(str_remove(names(rarecurve_data[[i]]), 'N'))
  y = rarecurve_data[[i]]
  tmp = data.frame(sample, x, y)
  df = rbind(df, tmp)
}
rownames(df) = NULL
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
    axis.title = element_text(size = 12),
    axis.text = element_text(color = 'black', size = 10),
    strip.text = element_text(size = 12, color = 'black'),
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

# fig1f/S1c Variance partitioning of viral community ----------------------------------
df = read.xlsx('results/variance_explain_virus_relab_bray_grouped.xlsx')
df = rbind(df %>% select(period, var_name, R2=R2_preterm, pv=pv_preterm) %>% mutate(group='Preterm'),
           df %>% select(period, var_name, R2=R2_term, pv=pv_term) %>% mutate(group='Term'))
df = df %>% mutate(var_name = case_match(var_name, 'wk' ~ "Gestational age",
                                         'age' ~ "Maternal age",
                                         'BMI_prep' ~ "Pre-pregnancy BMI",
                                         'smk' ~ "Smoking status",
                                         'drk' ~ "Drinking status",
                                         'no_inflam_prep' ~ "Pre-pregnancy inflammation"),
                   text = case_when(pv <= 0.001 ~ '***',
                                    pv <= 0.01 ~ '**',
                                    pv <= 0.05 ~ '*', .default = ''))
df$group = factor(df$group, levels = c('Term','Preterm'))

# pooled
col_group = colorspace::lighten(c('#7eabcb','#f591b6'), amount = 0.1)
ggplot(df %>% filter(period=='All'), aes(x=var_name, y=R2*100, group=group))+
  geom_col(aes(fill=group), width = 0.12, alpha=0.6, show.legend = F,
           position=position_dodge(width = 0.6))+
  geom_point(aes(color=group), size=2.8, position=position_dodge(width=0.6)) +
  geom_text(aes(label=text, y=R2*100+0.13), show.legend=FALSE,
            position=position_dodge(width = 0.6), vjust = 0.65, hjust = 0)+
  scale_color_manual(values = col_group, limits=c('Preterm','Term'))+
  scale_fill_manual(values = col_group, limits=c('Preterm','Term'))+
  scale_x_discrete(limits=rev(unique(df$var_name)))+
  scale_y_continuous(breaks = seq(0,3,1), limits = c(0,2.6))+
  coord_flip()+
  labs(x='', y = 'Variance explained (%)')+
  theme_classic(base_line_size = 0.3)+
  theme(axis.text.y = element_text(color='black', size=10),
        axis.title = element_text(size = 12),
        axis.text.x = element_text(color='black'),
        legend.title = element_blank(),
        legend.text = element_text(size=9),
        legend.key.spacing = unit(1,'mm'),
        legend.key.size = unit(0.5,'mm'),
        legend.position = c(-0.6,-0.05), legend.direction = 'horizontal',
        legend.background = element_rect(fill='transparent'),
        plot.margin = margin(0, 1, 0, 0, 'mm'))
ggsave('graph/fig1f_variance_explained_virus_grouped.pdf', width = 4, height = 3, device = cairo_pdf)

# period-specific
col_group = colorspace::lighten(c('#7eabcb','#f591b6'), amount = 0.2)
col_period = c('T1'='#f5d89a','T2'='#9bd7c7','T3'='#bce0f7')
df_period = df %>% filter(period!='All') %>% 
  mutate(var_name = stringr::str_remove(var_name, '/period'))
ggplot(df_period, aes(x=var_name, y=R2*100, group=group))+
  facet_wrap2(~period, nrow = 1, 
              strip = strip_themed(background_x = elem_list_rect(fill = col_period, size=rep(0.5,3))))+
  geom_col(aes(fill=group), width = 0.12, alpha=0.6, show.legend = F,
           position=position_dodge(width = 0.6))+
  geom_point(aes(color=group), size=2.8, position=position_dodge(width=0.6)) +
  geom_text(aes(label=text, y=R2*100+0.28), show.legend=FALSE,
            position=position_dodge(width = 0.6), vjust = 0.7, hjust = 0)+
  scale_color_manual(values = col_group, limits=c('Preterm','Term'))+
  scale_fill_manual(values = col_group, limits=c('Preterm','Term'))+
  scale_x_discrete(limits=rev(unique(df_period$var_name)))+
  scale_y_continuous(breaks = seq(0,3,1))+
  coord_flip()+
  labs(x='', y = 'Variance explained (%)')+
  theme_classic(base_line_size = 0.3)+
  theme(axis.text.y = element_text(color='black', size=9),
        legend.position = c(-0.15,1.02), legend.direction = 'horizontal',
        legend.title = element_blank(),
        legend.text = element_text(size=7),
        legend.key.spacing = unit(1,'mm'),
        legend.key.size = unit(1,'mm'),
        strip.text = element_text(size = 9, color = 'black'))
ggsave('graph/figS1c_variance_explained_virus_grouped_period.pdf', width = 5.8, height = 3.3)

# fig1g Viral family composition profiling ------------------------------------------------
df = readRDS('data/virome_family_relab.rds')
# Top 7 most abundant taxa; remaining classified as "Others".
f_order = sort(colMeans(df %>% select(Siphoviridae:Anelloviridae)), decreasing = T)
df$Others = rowSums(df %>% select(all_of(names(f_order)[8:16])))
f_order = c(setdiff(names(f_order)[1:7], 'Unassigned'), 'Others', 'Unassigned')
df = df %>% select(sample, id, period, group, all_of(f_order)) %>% 
  reshape2::melt(id.vars = 1:4)
# Individual sorting based on dominant viral abundance
id_order = df %>% group_by(id, variable) %>% 
  summarise(value = mean(value)) %>% group_by(id) %>% 
  filter(variable != 'Unassigned') %>% 
  filter(value == max(value)) %>% ungroup() %>% 
  mutate(variable = factor(variable, levels = f_order)) %>% 
  arrange(variable, desc(value)) %>% 
  pull(id)

df$id = factor(df$id, levels = id_order)  
df$variable = factor(df$variable, levels = f_order)
col_family = c("#7e75a6", "#FFB65D","#B44A8D", "#C0E56B",
               "#FF8066", "#7EAAF0", "#F3E5AB", 'grey90')

p1 = ggplot(df %>% filter(group=='Preterm'), 
            aes(x=period, y=value, fill=variable))+
  facet_wrap(~id, nrow = 5)+
  scale_fill_manual(values = col_family)+
  scale_y_continuous(expand = c(0,0))+
  geom_col(position = position_stack())+
  labs(fill='Virus family', y = 'Preterm')+
  theme_bw()+
  guides(fill=guide_legend(nrow=1))+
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
  scale_fill_manual(values = col_family)+
  scale_y_continuous(expand = c(0,0))+
  geom_col(position = position_stack())+
  labs(fill='Virus family', y = 'Term')+
  theme_bw()+
  guides(fill=guide_legend(nrow=1))+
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

# p1/p2 + plot_layout(guides = 'collect')&
#   theme(legend.position = 'bottom', 
#         legend.text = element_text(face = "italic"))
# ggsave('graph/fig2f_virus_family_similarity.png', width = 9, height = 9)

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
wilcox.test(df$dist~df$type)
p3 = ggplot(df, aes(x=type, y=dist, color=type))+
  geom_boxplot()+
  scale_color_manual(values = c('#1d2d44','#8daa9d'))+
  geom_signif(comparisons = list(c("Within individual", "Within period")), 
              annotations = c('***'), vjust = 0.5)+
  labs(y = 'Bray-Curtis dissimilarity')+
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
wilcox.test(df$dist~df$type)
p4 = ggplot(df, aes(x=type, y=dist, color=type))+
  geom_boxplot()+
  scale_color_manual(values = c('#1d2d44','#8daa9d'))+
  geom_signif(comparisons = list(c("Within individual", "Within period")), 
              annotations = c('***'), vjust = 0.5)+
  labs(y = 'Bray-Curtis dissimilarity')+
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

