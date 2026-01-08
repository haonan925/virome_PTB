##############################################################################
# Visualization and statistical testing for Figure 4 and Figure S5a
##############################################################################
library(dplyr)
library(data.table)
library(stringr)
library(reshape2)
library(openxlsx)
library(ggplot2)
library(ggsankey)
library(patchwork)
library(vegan)
library(ggh4x)
source('help_func.R')
select = dplyr::select

# fig4a Associations between metabolites and PTB --------------------------------------------------------------
library(ggtree)
library(aplot)
df = read.xlsx('results/diff_metabolite_preterm_logz.xlsx')
df = df %>% mutate(Class.I = str_to_sentence(Class.I))
# differential metabolites
meta_sel = df %>% filter(pv_FDR<0.05) %>% pull(exposure) %>% unique() # 34
df = df %>% filter(exposure %in% meta_sel) %>% 
  mutate(type = ifelse(Class.I=='Amino acid and its metabolites', 
                       'Amino acid and its metabolites', 'Others')) %>% 
  mutate(sugg_cmpd_name = metab_std_name(sugg_cmpd_name))

col_group = colorspace::darken(c('#7eabcb','#f591b6'), amount = 0.3)
col_type = c('#15616d', '#ffecd1')
# metabolites class
plot_type = df %>% select(type, sugg_cmpd_name)
plot_type = ggplot(plot_type, aes(y=1,x=sugg_cmpd_name,fill=type))+
  geom_tile() + 
  scale_fill_manual(values = col_type)+
  labs(fill='Type')+
  scale_x_discrete(expand = c(0,0))+
  theme_void()+theme(legend.title = element_blank(),
                     legend.margin = margin(5, 0, 0, 0),
                     legend.key.size = unit(3, 'mm'))

# metabolites clustering
tree_data = dcast(df, period~sugg_cmpd_name, value.var = 'beta') %>% select(-period)
tree = hclust(dist(t(tree_data)), 'ward.D2')
plot_tree = tree %>% ggtree(layout = 'dendrogram', branch.length = 'none', linewidth=0.2)

# heatmap
col_meta = 'black'
plot_d_melt = df %>% select(exposure, period, sugg_cmpd_name, beta, pv, pv_FDR, type) %>% 
  mutate(text = ifelse(pv_FDR<0.01, '*', ifelse(pv_FDR<0.05, '+', NA)))
plot_map = ggplot(plot_d_melt, aes(y=period, x=sugg_cmpd_name, fill=beta))+
  geom_tile()+
  geom_text(aes(label = text), color = 'black', size = 2.5)+
  geom_hline(yintercept = 1.5, linewidth = 0.2)+
  scale_y_discrete(expand = c(0,0))+
  scale_x_discrete(expand = c(0,0))+
  scale_fill_gradient2(low=col_group[2],mid='white',high = col_group[1],limits=c(-4.5,2.6))+
  theme_bw()+
  theme(axis.text.x = element_text(angle = -40, hjust = 0, size = 7.5, color = col_meta),
        axis.text.y = element_text(color = 'black'),
        legend.margin = margin(0, 0, 0, 0),
        legend.key.size = unit(3, 'mm'), 
        legend.title.position = 'top',
        legend.direction = 'horizontal',
        legend.title = element_text(size=9),
        strip.background = element_rect(color='black', fill = 'white'),
        panel.spacing = unit(0,'mm'))+
  labs(x='',y='',fill='Beta / log(OR)')
plot_map %>% 
  insert_top(plot_type, height = 0.12) %>% 
  insert_top(plot_tree, height = 0.16)

ggsave('graph/fig5a_diff_metab_preterm.pdf', width = 9.8, height = 2.7)

# fig4b Virus-metabolite network --------------------------------------------------------
library(ggraph)
library(tidygraph)
vm_cor = read.xlsx('results/metab_micro_lme_adjwt_new.xlsx')
vm_cor = vm_cor %>% filter(source=='virus' & pv_FDR < 0.05)
vb_link = vm_cor %>% select(micro_name, host_name) %>% unique() %>% arrange(host_name) %>% 
  mutate(host_name = ifelse(is.na(host_name), 'Unassigned', host_name))
df = bind_rows(vm_cor %>% select(node1 = micro_name, node2 = sugg_cmpd_name, beta, pv_FDR),
               vb_link %>% select(node1 = host_name, node2 = micro_name)) %>% 
  mutate(edge_sign = ifelse(is.na(beta), 0, sign(beta)))
df$node1 = metab_std_name(genus_std_name(df$node1))
df$node2 = metab_std_name(genus_std_name(df$node2))
# Coefficients-to-distance conversion: negative links increase node distance
df = df %>% mutate(dist = sqrt(0.5 * (1 - beta ) )) %>%
  mutate(dist = ifelse(edge_sign==0, sqrt(0.5 * (1 - 0.2)) , dist)) %>% 
  mutate(mlogp = ifelse(edge_sign==0, 3, -log10(pv_FDR)))
# nodes list
bdiff = read.xlsx('results/diff_16s_preterm_clr_iphop_all.xlsx')
bdiff = bdiff %>% filter(period == 'Pooled') %>% select(name = genus2, node_sign = beta) %>% 
  mutate(node_sign = sign(node_sign), name = genus_std_name(name))
mdiff = read.xlsx('results/diff_metabolite_preterm_logz.xlsx')
mdiff = mdiff %>% filter(period == 'Pooled') %>% select(name = sugg_cmpd_name, node_sign = beta) %>% 
  mutate(node_sign = sign(node_sign), name = metab_std_name(name))
vdiff = read.xlsx('results/diff_contigs_preterm_mixed.xlsx')
vdiff = vdiff %>% filter(pv_FDR < 0.2) %>% arrange(pv_FDR) %>% filter(!duplicated(exposure)) %>% 
  select(name = exposure, node_sign = beta) %>% mutate(node_sign = sign(node_sign))
network = igraph::graph_from_data_frame(df, directed = F)
network = as_tbl_graph(network) %>% activate(nodes) %>% 
  mutate(degree = centrality_degree()) %>% 
  mutate(nodetype = case_when(str_detect(name, 'contig') ~ 'Virus',
                              name %in% mdiff$name ~ 'Metabolites',
                              .default = 'Bacteria')) %>% 
  mutate(nodetype = factor(nodetype, levels = c('Metabolites','Bacteria','Virus'))) %>% 
  # mutate(degree = ifelse(nodetype=='Virus', 1, degree)) %>%
  left_join(bind_rows(bdiff, vdiff, mdiff))

# Defining text labels for visualization
blabel = union(network %>% activate(nodes) %>% as_tibble %>% filter(degree > 5 & nodetype=='Bacteria') %>% pull(name),
               c('Bifidobacterium','Burkholderia', 'Blautia','Streptococcus', 'Bacteroides',
                 'Escherichia', 'Agathobacter', 'Alistipes','Prevotella'))
mlabel = network %>% activate(nodes) %>% as_tibble %>% filter(degree > 20 & nodetype=='Metabolites') %>% pull(name)
col_node = c("#7acdea", "#839B97", "#fdd14c")
col_edge = c('#ee7c6e','#3971AA', 'black')
col_text = c('#7eabcb','#f591b6')
set.seed(1234)
layout = create_layout(network, 'kk', maxiter = 10000, weights = dist)
ggraph(layout)+
  geom_edge_fan(aes(color = as.character(edge_sign), width = mlogp), alpha = 0.3)+
  scale_edge_color_manual(breaks = c('1','-1','0'), values = col_edge, name='Links',
     label=c('positive correlation','negative correlation','predicted host'))+
  scale_edge_width_continuous(guide = NULL, range = c(0.2,0.6))+
  geom_node_point(aes(fill = nodetype, shape = nodetype, size = degree), 
                  color = 'black', stroke = 0.3)+
  geom_node_text(aes(label = ifelse(name %in% mlabel, name, NA)), 
                 size = 3.5, fontface = 'bold', color = "black")+
  geom_node_text(aes(label = ifelse(name %in% blabel, name, NA)), 
                 fontface = 'bold.italic', color = "#1e2f34")+
  # scale_color_manual(values = col_text, na.value = 'black', breaks = c('1','-1'))+
  scale_shape_manual(values = c(21,24,22), name = 'Node types')+
  scale_size_continuous(guide = NULL, range = c(1,5))+
  scale_fill_manual(values = col_node, name = 'Node types')+
  theme_void() + coord_equal()+
  theme(legend.position = 'bottom', legend.direction = 'vertical',
        legend.title.position = 'left')
ggsave('graph/fig4b_multiomic_network.pdf', width = 8, height = 8)


# fig4c External validation of virus-metabolite associations ------------------------------------------------------
vm_cor = read.xlsx('results/metab_micro_lme_adjwt_new.xlsx')
vm_cor = vm_cor %>% filter(source=='virus' & pv_FDR < 0.05)
vm_val = read.xlsx('results/corr_virus_metab_lme_metafor_validated.xlsx')
vm_val = vm_val %>% filter(pv_FDR < 0.05 & Q_pv > 0.05)
cor_count = vm_cor %>% group_by(sugg_cmpd_name) %>% summarise(count = n()) %>% 
  left_join(vm_val %>% group_by(sugg_cmpd_name) %>% summarise(count_val = n()) %>% 
              tidyr::complete(sugg_cmpd_name = unique(vm_cor$sugg_cmpd_name)) %>% 
              mutate(count_val = ifelse(is.na(count_val), 0, count_val))) %>% 
  mutate(name = metab_std_name(sugg_cmpd_name)) %>% 
  mutate(prop = count_val/count)
m_order = cor_count %>% arrange(count_val, count) %>% pull(name)
cor_count$name = factor(cor_count$name, levels = m_order)

ggplot(cor_count, aes(x = name))+
  geom_segment(aes(y = count_val, yend = count), linewidth = 0.2)+
  geom_point(aes(y=count, shape = 'Discovery'), color = '#e66236', size = 1.8)+
  geom_point(aes(y=count_val, shape = 'Validated'), color = '#65599f', size = 1.8)+
  guides(shape = guide_legend(title = NULL))+
  coord_flip()+
  labs(y = 'Significant virus-metabolite associations')+
  theme_bw(base_line_size = 0.3)+
  theme(axis.text.y = element_text(color='black', size=9),
        axis.text.x = element_text(color='black'),
        axis.title.y = element_blank(),
        axis.title.x = element_text(hjust = 1),
        panel.grid.major.y = element_line(linetype = 2),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        legend.background = element_blank(),
        legend.position = c(1,0), legend.justification = c(1, 0),
        plot.background = element_blank())
ggsave('graph/fig4c_validated_virus_metab_lme.pdf', width = 3.8, height = 5, device = cairo_pdf)

# fig4d External validation of bacteria-metabolite associations ------------------------------------------------------
bm_cor = read.xlsx('results/metab_micro_lme_adjwt_new.xlsx')
bm_cor = bm_cor %>% filter(source=='bact' & pv_FDR < 0.05)
bm_val = read.xlsx('results/corr_bact_metab_lme_metafor_validated.xlsx')
bm_val = bm_val %>% filter(pv_FDR < 0.05 & Q_pv > 0.05)
cor_count = bm_cor %>% group_by(sugg_cmpd_name) %>% summarise(count = n()) %>% 
  left_join(bm_val %>% group_by(sugg_cmpd_name) %>% summarise(count_val = n()) %>% 
              tidyr::complete(sugg_cmpd_name = unique(bm_cor$sugg_cmpd_name)) %>% 
              mutate(count_val = ifelse(is.na(count_val), 0, count_val))) %>% 
  mutate(name = metab_std_name(sugg_cmpd_name)) %>% 
  mutate(prop = count_val/count)
m_order = cor_count %>% arrange(count_val, count) %>% pull(name)
cor_count$name = factor(cor_count$name, levels = m_order)

ggplot(cor_count, aes(x = name))+
  geom_segment(aes(y = count_val, yend = count), linewidth = 0.2)+
  geom_point(aes(y=count, shape = 'Discovery'), color = '#e66236', size = 1.8)+
  geom_point(aes(y=count_val, shape = 'Validated'), color = '#65599f', size = 1.8)+
  guides(shape = guide_legend(title = NULL))+
  coord_flip()+
  labs(y = 'Significant bacteria-metabolite associations')+
  theme_bw(base_line_size = 0.3)+
  theme(axis.text.y = element_text(color='black', size=9),
        axis.text.x = element_text(color='black'),
        axis.title.y = element_blank(),
        axis.title.x = element_text(hjust = 1),
        panel.grid.major.y = element_line(linetype = 2),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        legend.background = element_blank(),
        legend.position = c(1,0), legend.justification = c(1, 0),
        plot.background = element_blank())

ggsave('graph/fig4d_validated_bact_metab_lme.pdf', width = 3.8, height = 3.5, device = cairo_pdf)

# figS5a Bacteria-metabolite heatmap ------------------------------------------------------
bm_cor = read.xlsx('results/metab_micro_lme_adjwt_new.xlsx')
binfo = fread('data/g_genus_new.txt') %>% select(micro_name=ID, genus2) %>% unique()
bm_cor = bm_cor %>% filter(source=='bact') %>% left_join(binfo)
bm_cor = bm_cor %>% mutate(beta_0 = ifelse(pv < 0.05, beta, NA)) %>% 
  mutate(sugg_cmpd_name = metab_std_name(sugg_cmpd_name),
         genus_name = genus_std_name(genus2))
bm_val = read.xlsx('results/corr_bact_metab_lme_metafor_validated.xlsx')
bm_val = bm_val %>% left_join(binfo) %>% filter(pv_FDR < 0.05 & Q_pv > 0.05) %>% 
  mutate(sugg_cmpd_name = metab_std_name(sugg_cmpd_name),
         genus_name = genus_std_name(genus2))

ggplot(bm_cor, aes(x=sugg_cmpd_name, y=genus_name))+
  geom_tile(aes(fill = beta_0), color = 'grey10')+
  guides(size = 'none')+
  labs(fill = "Coefficients")+
  scale_y_discrete(limits = sort(unique(bm_cor$genus_name)) %>% rev())+
  scale_fill_gradient2(low="#276fb0",mid='white',high = '#b82530',
                       na.value = 'transparent')+
  geom_text(label = '+', data = bm_cor %>% filter(pv_FDR<0.05))+
  geom_tile(data = bm_val, color = 'darkred', fill = 'transparent', linewidth = 1)+
  theme_void()+
  theme(axis.text.y = element_text(size = 10, color = 'black', face = 'italic', hjust = 1),
        panel.grid = element_blank(),
        axis.text.x = element_text(color = 'black', size = 10, angle = 40, 
                                   vjust = 1, hjust = 1),
        axis.title = element_blank(), legend.position = c(-0.27, 0.17),
        plot.background = element_rect(fill = 'white', color = 'transparent'))
ggsave('graph/figS5_bact_metab_lme.pdf', width = 9.1, height = 5.8, device = cairo_pdf)

# fig4e KEGG enriched pathway ----------------------------------------------------------
# # differential metabolites
df = read.xlsx('results/diff_metabolite_preterm_logz.xlsx')
meta_sel = df %>% filter(pv_FDR<0.05) %>% pull(exposure) %>% unique() # 34
df = df %>% select(exposure, sugg_cmpd_name:kegg_map) %>% 
  filter(exposure %in% meta_sel) %>% unique() %>% 
  mutate(sugg_cmpd_name = metab_std_name(sugg_cmpd_name))
# write.xlsx(df, 'metab_enrich/metab_tab_enrich34.xlsx')

# Pathway enrichment analysis using MetaboAnalyst 6.0 (online)
enrich_tab = read.xlsx('metab_enrich/msea_ora_result.xlsx')
enrich_tab = enrich_tab %>% filter(FDR < 0.05)
col_path = '#4a7b9d'
ggplot(enrich_tab, aes(x = pathway, y = -log10(Raw.p)))+
  geom_col(fill = col_path, width = 0.48)+
  geom_text(aes(label = pathway), y = 0.08, hjust = 0, color = 'black', size = 5)+
  geom_text(aes(label = cmpd), y = 0.08, hjust = 0, vjust = 2.75, 
            fontface='italic', color = col_path)+
  scale_x_discrete(limits = rev(enrich_tab$pathway))+
  scale_y_continuous(expand = c(0,0))+
  coord_flip()+
  theme_classic(base_line_size = 0.5)+
  labs(y = expression(paste("-log"[10],' ',italic(P))))+
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.title.y = element_blank(), 
        axis.title.x = element_text(size = 15),
        axis.text.x = element_text(color='black', size = 12))
ggsave('graph/fig4e_kegg_pathway_enrich.pdf', width = 4.84, height = 3, device = cairo_pdf)

# fig4f Biological link -------------------------------------------------------
df = read.xlsx('structure_docking/biological_link_check_list_manual.xlsx')
df = df %>% filter(flag==1) %>% select(micro_name, FinalResult, cmpd)

df_sankey <- df %>% make_long(micro_name, FinalResult, cmpd)
ggplot(df_sankey, aes(x = x, next_x = next_x, 
                      node = node, next_node = next_node,
                      fill = factor(node)))+
  scale_fill_manual(values = c('#ff8882','#fdd14c','#fdd14c','#4a7b9d'))+
  scale_y_continuous(expand = c(1,0))+
  geom_sankey(width = 0.55, node.color = "black", space = 2, flow.alpha = 0.3)+
  geom_sankey_text(aes(label = node, vjust = ifelse(str_detect(node, 'contig'), 2.5, 3.75)), space = 2)+
  theme_sankey()+
  theme(axis.title = element_blank(),
        axis.text = element_blank(),
        legend.position = 'none')
ggsave('graph/fig4f_biological_link.pdf', width = 4.84, height = 2.9, device = cairo_pdf)

