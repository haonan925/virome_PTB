##############################################################################
# Visualization and statistical testing for Figure 5 and Figure S9
##############################################################################
library(dplyr)
library(data.table)
library(stringr)
library(reshape2)
library(openxlsx)
library(ggplot2)
library(patchwork)
library(ggh4x)
source('help_func.R')
select = dplyr::select

# figS9a Associations between blood cells and PTB ---------------------------------------------
library(ggtree)
library(aplot)
df = read.xlsx('results/diff_blood_count_preterm_logz.xlsx')
col_group = colorspace::darken(c('#7eabcb','#f591b6'), amount = 0.3)

# blood cells clusting
tree_data = dcast(df, period~abbreviation, value.var = 'beta') %>% select(-period)
tree = hclust(dist(t(tree_data)), 'complete')
plot_tree = tree %>% ggtree(layout = 'dendrogram', branch.length = 'none', linewidth=0.2)
# heatmap
plot_d_melt = df %>% select(exposure, period, abbreviation, beta, pv) %>% 
  mutate(text = ifelse(pv<0.05, '+', NA))
plot_map = ggplot(plot_d_melt, aes(y=period, x=abbreviation, fill=beta))+
  geom_tile()+
  geom_text(aes(label = text), color = 'black', size = 2.5)+
  geom_hline(yintercept = 1.5, linewidth = 0.2)+
  scale_y_discrete(expand = c(0,0))+
  scale_x_discrete(expand = c(0,0))+
  scale_fill_gradient2(low=col_group[2],mid='white',high = col_group[1],limits=c(-4.5,2.6))+
  theme_bw()+
  theme(axis.text.x = element_text(angle = -40, hjust = 0, size = 9, color = 'black'),
        axis.text.y = element_text(color = 'black'),
        legend.margin = margin(0, 0, 0, 0),
        legend.key.size = unit(3, 'mm'), 
        legend.title = element_text(size=9),
        strip.background = element_rect(color='black', fill = 'white'),
        panel.spacing = unit(0,'mm'))+
  labs(x='',y='',fill='Beta / log(OR)')
plot_map %>% insert_top(plot_tree, height = 0.16)
ggsave('graph/figS9a_diff_bloodcount_preterm.pdf', width = 6, height = 2.2, device = cairo_pdf)

# fig5a Pairwise associations between omic features and blood cells--------------------------------------------
library(tidygraph)
library(ggraph)
library(igraph)
blood_cor = read.xlsx('results/bloodcount_omics_lme_adjwt.xlsx')
blood_cor = blood_cor %>% filter(pv_FDR < 0.05)
# create nodes # clustering
mat = blood_cor %>% dcast(omics_name~blood_name, value.var = 'beta')
mat[is.na(mat)] = 0
dist_omics = vegan::vegdist(mat[,-1], method = "euclidean")
hc = hclust(dist_omics, method = "ward.D2")
omics_order = mat[hc$order,1]
virus_nodes = omics_order[str_detect(omics_order, 'contig')]
bact_nodes = omics_order[str_detect(omics_order, '^g')]
metab_nodes = omics_order[!str_detect(omics_order, '^g|contig')]
mat = blood_cor %>% dcast(blood_name~omics_name, value.var = 'beta')
mat[is.na(mat)] = 0
dist_blood = vegan::vegdist(mat[,-1], method = "euclidean")
hc = hclust(dist_blood, method = "ward.D2")
blood_nodes = mat[hc$order,1]
mcount = length(metab_nodes)
bcount = length(bact_nodes)
vcount = length(virus_nodes)
ccount = length(blood_nodes)
# row 1: virus (center)
space.x = 1.8
virus_start = - (vcount-1) * space.x / 2
virus_x = seq(virus_start, virus_start + (vcount-1) * space.x, length.out = vcount)
# row 2: blood cell (center-left)
space.x = 5
blood_start = - (ccount-1) * space.x / 2 * 1.1
blood_x = seq(blood_start, blood_start + (ccount-1) * space.x, length.out = ccount)
# row 3: metabolites (left) + bacteria (right)
space.x = 4; space.y = 1.5; space.row1 = 3
row1_total = mcount + bcount + space.row1
row1_start = - (row1_total-1) * space.x / 2 * 1.25
metab_x = seq(row1_start, row1_start+(mcount-1) * space.x, length.out = mcount)
bact_x = seq(max(metab_x)+space.row1*space.x, max(metab_x)+(space.row1+bcount-1) * space.x, length.out = bcount)
nodes = data.frame(
  name = c(virus_nodes, blood_nodes, metab_nodes, bact_nodes),
  type = c(rep('Viruses', vcount), rep('Blood cell\nparameters', ccount), rep('Metabolites', mcount), rep('Bacteria', bcount)),
  x = c(virus_x, blood_x, metab_x, bact_x),
  y = c(rep(space.y, vcount), rep(0, ccount), rep(-space.y+0.5, mcount + bcount))
)
degree_tab = data.frame(table(blood_cor$omics_name)) %>% 
  rbind(data.frame(table(blood_cor$blood_name)))
name_tab = unique(blood_cor %>% select(name=blood_name, std_name=abbreviation)) %>% 
  rbind(unique(blood_cor %>% select(name=omics_name, std_name))) %>% 
  mutate(std_name = metab_std_name(genus_std_name(std_name)))
nodes = nodes %>% left_join(name_tab) %>% left_join(degree_tab, by=c('name'='Var1'))

# create edges
edges = blood_cor %>%
  select(from = omics_name, to = blood_name, beta, pv_FDR) %>%
  mutate(edge_sign = ifelse(beta > 0, 'Positive', 'Negative'))

# create network graph
g = igraph::graph_from_data_frame(edges, vertices = nodes, directed = FALSE)
col_node = c("#4a7b9d", "#839B97", "#8f87b3", "#fede7e")
layout_custom = as.matrix(data.frame(
  x = V(g)$x,
  y = V(g)$y
))
ggraph(g, layout = layout_custom)+
  geom_edge_diagonal(aes(edge_color = edge_sign), alpha = 0.2, 
                     edge_width = 0.2, strength = 1) +
  geom_node_point(aes(fill = type, color=type, size = Freq), alpha = 0.9, shape=21)+
  geom_node_text(aes(label = std_name, filter = (type=='Blood cell\nparameters')),
                 angle = -40, hjust = 0, vjust = 1.3, size = 3) +
  geom_node_text(aes(label = std_name, filter = (type=='Metabolites')),
                 angle = -40, hjust = 0, vjust = 1.2, size = 3) +
  geom_node_text(aes(label = std_name, filter = (type=='Bacteria')),
                 angle = -40, hjust = 0, vjust = 1.2, size = 3, fontface='italic') +
  scale_y_continuous(limits = c(-2.5, 2))+
  scale_x_continuous(expand = c(0.1, 0))+
  scale_color_manual(values = col_node, breaks = c('Metabolites','Bacteria','Blood cell\nparameters','Viruses'), name = 'Nodes') +
  scale_fill_manual(values = col_node, breaks = c('Metabolites','Bacteria','Blood cell\nparameters','Viruses'), name = 'Nodes') +
  scale_size_continuous(guide = NULL, range = c(1,6))+
  scale_edge_color_manual(values = c('#ee7c6e','#3971AA'), breaks = c('Positive', 'Negative'), name = 'Coefficients') +
  guides(fill = guide_legend(order = 1), color = guide_legend(order = 1))+
  theme_void() + 
  theme(legend.position = c(0.91,0.21), legend.justification = c(1, 0),
        legend.title = element_text(size=10), legend.text = element_text(size=9))
ggsave('graph/fig5a_bloodcount_omic_lme.pdf', width = 10, height = 4, device = cairo_pdf)

# fig5b MONO-Asp-PTB mediation analysis ----------------------------------------------------
rlt = read.xlsx('results/mediation_pairwise_bloodcount_to_metab.xlsx')
rlt = rlt %>% filter(prop.pv < 0.05)
rlt_rev = read.xlsx('results/mediation_pairwise_metab_to_bloodcount.xlsx')
rlt_rev = rlt_rev %>% filter(period_metab=='T3' & period_blood=='T3') %>% 
  filter(M %in% c('MONO','SIRI') & X=='MEDN0009')

# MONO - Asp - preterm
height = 2 * sqrt(3)
triangle_data <- data.frame(
  x = c(0, 0, height),  
  y = c(-2, 2, 0),
  labels = c("MONO","L-Aspartate","Preterm"),
  colors = c("#8f87b3", "#4a7b9d", "#7eabcb")
)
ggplot() +
  coord_fixed(ratio = 1)+
  scale_x_continuous(limits = c(-2,5))+
  scale_y_continuous(limits = c(-4,4))+
  # triangle background
  geom_segment(aes(x = 0, y = -2, xend = height, yend = 0), size = 0.4) +
  geom_segment(aes(x = 0, y = 2, xend = height, yend = 0), size = 0.4) +
  geom_segment(aes(x = 0, y = -2, xend = 0, yend = 2), size = 0.4)+
  # nodes
  geom_point(aes(x = x, y = y), data = triangle_data, fill = triangle_data$colors,
             size = 10, color = "black", shape = 21, stroke = 0.6)+
  # node labels
  geom_text(aes(x = x, y = y, label = labels), data = triangle_data,
            vjust = c(2.5, -1.5, 3.2), size = 5, color = "black")+
  # Forward path
  geom_segment(aes(x = 0.2, y = -2 + sqrt(3)*0.2+0.1, xend = 0.2, yend = 2 - sqrt(3)*0.2), 
               lineend = 'round', color = '#2495b6', size = 0.8, alpha = 0.8) +
  geom_segment(aes(x = 0.2, y = 2 - sqrt(3)*0.2, xend = height-0.5, yend = 0.1/sqrt(3)),
               arrow = arrow(length = unit(0.2, "cm"), type = "closed"),
               lineend = 'round', color = '#2495b6', size = 0.8, alpha = 0.8)+
  # backward path
  geom_segment(aes(x = 0.4, y = 2 - sqrt(3)*0.4, xend = 0.4, yend = -2 + sqrt(3)*0.2 + 0.2/sqrt(3)),
               lineend = 'round', color = "#fb8500", size = 0.8, alpha = 0.8) +
  geom_segment(aes(x = 0.4, y = -2 + sqrt(3)*0.2 + 0.2/sqrt(3), xend = height-0.7, yend = -0.3/sqrt(3)),
               arrow = arrow(length = unit(0.2, "cm"), type = "closed"),
               lineend = 'round', color = "#fb8500", size = 0.8, alpha = 0.8)+
  # path labels
  annotate("label", x = height/2-0.3, y = 0, label = '36.8%', color = "#2495b6", size = 4.2) +
  annotate("text", x = height/2, y = 1, angle = -30, vjust = 2.3,
           label = expression(paste(italic(P),"=0.013")), color = "#2495b6", size = 3.8) +
  annotate("text", x = height/2, y = -1, angle = 30, vjust = -1.5,
           label = expression(paste(italic(P),"=0.085")), color = "#fb8500", size = 3.8)+
  theme_void()
ggsave('graph/fig5b_mediation_mono.pdf', width = 4.5, height = 4.5)

# SIRI - Asp - preterm
height = 2 * sqrt(3)
triangle_data <- data.frame(
  x = c(0, 0, height),  
  y = c(-2, 2, 0),
  labels = c("SIRI","L-Aspartate","Preterm"),
  colors = c("#8f87b3", "#4a7b9d", "#7eabcb")
)
ggplot() +
  coord_fixed(ratio = 1)+
  scale_x_continuous(limits = c(-2,5))+
  scale_y_continuous(limits = c(-4,4))+
  # triangle background
  geom_segment(aes(x = 0, y = -2, xend = height, yend = 0), size = 0.4) +
  geom_segment(aes(x = 0, y = 2, xend = height, yend = 0), size = 0.4) +
  geom_segment(aes(x = 0, y = -2, xend = 0, yend = 2), size = 0.4)+
  # nodes
  geom_point(aes(x = x, y = y), data = triangle_data, fill = triangle_data$colors,
             size = 10, color = "black", shape = 21, stroke = 0.6)+
  # node labels
  geom_text(aes(x = x, y = y, label = labels), data = triangle_data,
            vjust = c(2.5, -1.5, 3.2), size = 5, color = "black")+
  # Forward path
  geom_segment(aes(x = 0.2, y = -2 + sqrt(3)*0.2+0.1, xend = 0.2, yend = 2 - sqrt(3)*0.2), 
               lineend = 'round', color = '#2495b6', size = 0.8, alpha = 0.8) +
  geom_segment(aes(x = 0.2, y = 2 - sqrt(3)*0.2, xend = height-0.5, yend = 0.1/sqrt(3)),
               arrow = arrow(length = unit(0.2, "cm"), type = "closed"),
               lineend = 'round', color = '#2495b6', size = 0.8, alpha = 0.8)+
  # backward path
  geom_segment(aes(x = 0.4, y = 2 - sqrt(3)*0.4, xend = 0.4, yend = -2 + sqrt(3)*0.2 + 0.2/sqrt(3)),
               lineend = 'round', color = "#fb8500", size = 0.8, alpha = 0.8) +
  geom_segment(aes(x = 0.4, y = -2 + sqrt(3)*0.2 + 0.2/sqrt(3), xend = height-0.7, yend = -0.3/sqrt(3)),
               arrow = arrow(length = unit(0.2, "cm"), type = "closed"),
               lineend = 'round', color = "#fb8500", size = 0.8, alpha = 0.8)+
  # path labels
  annotate("label", x = height/2-0.3, y = 0, label = '49.4%', color = "#2495b6", size = 4.2) +
  annotate("text", x = height/2, y = 1, angle = -30, vjust = 2.3,
           label = expression(paste(italic(P),"=0.014")), color = "#2495b6", size = 3.8) +
  annotate("text", x = height/2, y = -1, angle = 30, vjust = -1.5,
           label = expression(paste(italic(P),"=0.211")), color = "#fb8500", size = 3.8)+
  theme_void()
ggsave('graph/fig5b_mediation_SIRI.pdf', width = 4.5, height = 4.5)

# figS9b MONO-Glu-PTB mediation analysis ------------------------------------
rlt = read.xlsx('results/mediation_pairwise_bloodcount_to_metab.xlsx')
rlt = rlt %>% filter(prop.pv < 0.05)
rlt_rev = read.xlsx('results/mediation_pairwise_metab_to_bloodcount.xlsx')
rlt_rev = rlt_rev %>% filter(period_metab=='T3' & period_blood=='T3') %>% 
  filter(M %in% c('MONO','SIRI') & X=='MEDN0011')

# MONO - glu - preterm
height = 2 * sqrt(3)
triangle_data <- data.frame(
  x = c(0, 0, height),  
  y = c(-2, 2, 0),
  labels = c("MONO","L-Glutamate","Preterm"),
  colors = c("#8f87b3", "#4a7b9d", "#7eabcb")
)
ggplot() +
  coord_fixed(ratio = 1)+
  scale_x_continuous(limits = c(-2,5))+
  scale_y_continuous(limits = c(-4,4))+
  # triangle background
  geom_segment(aes(x = 0, y = -2, xend = height, yend = 0), size = 0.4) +
  geom_segment(aes(x = 0, y = 2, xend = height, yend = 0), size = 0.4) +
  geom_segment(aes(x = 0, y = -2, xend = 0, yend = 2), size = 0.4)+
  # nodes
  geom_point(aes(x = x, y = y), data = triangle_data, fill = triangle_data$colors,
             size = 10, color = "black", shape = 21, stroke = 0.6)+
  # node labels
  geom_text(aes(x = x, y = y, label = labels), data = triangle_data,
            vjust = c(2.5, -1.5, 3.2), size = 5, color = "black")+
  # Forward path
  geom_segment(aes(x = 0.2, y = -2 + sqrt(3)*0.2+0.1, xend = 0.2, yend = 2 - sqrt(3)*0.2), 
               lineend = 'round', color = '#2495b6', size = 0.8, alpha = 0.8) +
  geom_segment(aes(x = 0.2, y = 2 - sqrt(3)*0.2, xend = height-0.5, yend = 0.1/sqrt(3)),
               arrow = arrow(length = unit(0.2, "cm"), type = "closed"),
               lineend = 'round', color = '#2495b6', size = 0.8, alpha = 0.8)+
  # backward path
  geom_segment(aes(x = 0.4, y = 2 - sqrt(3)*0.4, xend = 0.4, yend = -2 + sqrt(3)*0.2 + 0.2/sqrt(3)),
               lineend = 'round', color = "#fb8500", size = 0.8, alpha = 0.8) +
  geom_segment(aes(x = 0.4, y = -2 + sqrt(3)*0.2 + 0.2/sqrt(3), xend = height-0.7, yend = -0.3/sqrt(3)),
               arrow = arrow(length = unit(0.2, "cm"), type = "closed"),
               lineend = 'round', color = "#fb8500", size = 0.8, alpha = 0.8)+
  # pathway labels
  annotate("label", x = height/2-0.3, y = 0, label = '33.3%', color = "#2495b6", size = 4.2) +
  annotate("text", x = height/2, y = 1, angle = -30, vjust = 2.3,
           label = expression(paste(italic(P),"=0.022")), color = "#2495b6", size = 3.8) +
  annotate("text", x = height/2, y = -1, angle = 30, vjust = -1.5,
           label = expression(paste(italic(P),"=0.067")), color = "#fb8500", size = 3.8)+
  theme_void()
ggsave('graph/figS8b_mediation_mono_glu.pdf', width = 4.5, height = 4.5)

# SIRI - glu - preterm
height = 2 * sqrt(3)
triangle_data <- data.frame(
  x = c(0, 0, height),  
  y = c(-2, 2, 0),
  labels = c("SIRI","L-Glutamate","Preterm"),
  colors = c("#8f87b3", "#4a7b9d", "#7eabcb")
)
ggplot() +
  coord_fixed(ratio = 1)+
  scale_x_continuous(limits = c(-2,5))+
  scale_y_continuous(limits = c(-4,4))+
  # triangle background
  geom_segment(aes(x = 0, y = -2, xend = height, yend = 0), size = 0.4) +
  geom_segment(aes(x = 0, y = 2, xend = height, yend = 0), size = 0.4) +
  geom_segment(aes(x = 0, y = -2, xend = 0, yend = 2), size = 0.4)+
  # nodes
  geom_point(aes(x = x, y = y), data = triangle_data, fill = triangle_data$colors,
             size = 10, color = "black", shape = 21, stroke = 0.6)+
  # node labels
  geom_text(aes(x = x, y = y, label = labels), data = triangle_data,
            vjust = c(2.5, -1.5, 3.2), size = 5, color = "black")+
  # Forward path
  geom_segment(aes(x = 0.2, y = -2 + sqrt(3)*0.2+0.1, xend = 0.2, yend = 2 - sqrt(3)*0.2), 
               lineend = 'round', color = '#2495b6', size = 0.8, alpha = 0.8) +
  geom_segment(aes(x = 0.2, y = 2 - sqrt(3)*0.2, xend = height-0.5, yend = 0.1/sqrt(3)),
               arrow = arrow(length = unit(0.2, "cm"), type = "closed"),
               lineend = 'round', color = '#2495b6', size = 0.8, alpha = 0.8)+
  # backward path
  geom_segment(aes(x = 0.4, y = 2 - sqrt(3)*0.4, xend = 0.4, yend = -2 + sqrt(3)*0.2 + 0.2/sqrt(3)),
               lineend = 'round', color = "#fb8500", size = 0.8, alpha = 0.8) +
  geom_segment(aes(x = 0.4, y = -2 + sqrt(3)*0.2 + 0.2/sqrt(3), xend = height-0.7, yend = -0.3/sqrt(3)),
               arrow = arrow(length = unit(0.2, "cm"), type = "closed"),
               lineend = 'round', color = "#fb8500", size = 0.8, alpha = 0.8)+
  # pathway labels
  annotate("label", x = height/2-0.3, y = 0, label = '33.3%', color = "#2495b6", size = 4.2) +
  annotate("text", x = height/2, y = 1, angle = -30, vjust = 2.3,
           label = expression(paste(italic(P),"=0.029")), color = "#2495b6", size = 3.8) +
  annotate("text", x = height/2, y = -1, angle = 30, vjust = -1.5,
           label = expression(paste(italic(P),"=0.105")), color = "#fb8500", size = 3.8)+
  theme_void()
ggsave('graph/figS9b_mediation_SIRI_glu.pdf', width = 4.5, height = 4.5)


# fig5d IL-6 difference -----------------------------------------------------
df = fread('data/exp/elisa_IL6.txt')
df_group = fread('data/exp/elisa_group.txt')
df = df %>% left_join(df_group)

df1 <- df %>% group_by(sample,time) %>% summarise(mean = mean(conc))
df1 <- left_join(df1, df_group, by="sample") %>% 
  mutate(group = str_to_sentence(group),
         time = case_match(time, 'A'~'T1', 'B'~'T2', 'C'~'T3'))
wilcox.test(mean~group, data = df1 %>% filter(time=='T1')) # 0.780
wilcox.test(mean~group, data = df1 %>% filter(time=='T2')) # 0.968
wilcox.test(mean~group, data = df1 %>% filter(time=='T3')) # 0.004

col_group = colorspace::lighten(c('#7eabcb','#f591b6'), amount = 0.05)
ggplot(df1, aes(x=time, y=mean, fill = group))+
  geom_jitter(aes(color = group), size=0.6, alpha=1,
              position = position_jitterdodge(dodge.width = 0.7, jitter.width = 0.2))+
  geom_boxplot(size=0.35, alpha=0.6, outlier.shape = NA,
               position = position_dodge(0.7), width = 0.55)+
  scale_fill_manual(values = col_group)+
  scale_color_manual(values = col_group)+
  scale_y_continuous(limits = c(0, 110), expand = c(0,1))+
  geom_signif(xmin = c(0.825, 1.825, 2.825), xmax = c(1.175, 2.175, 3.175),
              y_position = rep(104, 3), annotations = c("0.780", "0.968", "0.004"),
              tip_length=0.015, size=0.35, textsize = 3.3, vjust = -0.2)+
  labs(x="",y="IL-6 (pg/ml)")+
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
ggsave('graph/fig5d_IL6_elisa_boxplot.pdf', width = 3, height = 2.9)


# figS9c cytokine qPCR difference ------------------------
library(ggpubr)
df <- fread("data/exp/qpcr.txt")
df <- subset(df, df$CT!="Undetermined")
df$CT <- as.numeric(df$CT)

df.1 <- df[,c(1,2,3,4,5)]
df.1 <- df.1%>% group_by(sample, group, target)%>%
  summarize(avg_CT = mean(CT), avg_internal=mean(`beta-actin`))
df.1 <- mutate(df.1, result = avg_CT - avg_internal)
df.1 = df.1 %>% mutate(target = str_replace(target, 'alpha', 'α'),
                       target = str_replace(target, 'beta', 'β'))

col_group = colorspace::lighten(c('#7eabcb','#f591b6'), amount = 0.05)
ggplot(df.1,aes(x=group,y=result,fill=group))+
  geom_boxplot(width=0.4, alpha=0.6, outlier.size = 0.5)+
  scale_fill_manual(values = col_group)+
  scale_y_continuous(expand = c(0.15,0))+
  stat_compare_means(aes(group = group, label = sprintf("italic(P) == %.3f", as.numeric(..p..))),
                     method = "wilcox.test", paired = FALSE, size = 3, 
                     label.x.npc = "center", hjust = 0.5, parse = TRUE)+
  facet_wrap(.~target,scale="free_y")+
  labs(y = 'ΔCt (target - β-actin)')+
  theme_bw()+
  theme(axis.title.x = element_blank(),
        axis.title.y = element_text(size = 12, color = "black", vjust = 1.9),
        axis.text.x = element_text(size = 11, color = "black"), 
        axis.text.y = element_text(size = 10, color = "black", vjust = 0.5),
        axis.ticks.length = unit(1.5, 'mm'), 
        strip.background = element_rect(fill = 'grey90'),
        strip.text = element_text(size = 10),
        legend.title = element_blank(),
        legend.direction = 'horizontal',
        legend.position = c(0.7, 0.1))
ggsave('graph/figS9c_cytokine_ct_boxplot.pdf', width = 6, height = 5.4, device = cairo_pdf)
