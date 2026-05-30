##############################################################################
# Visualization and statistical testing for Figure 4 and Figure S6-8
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
meta_sel = df %>% filter(pv_FDR<0.05) %>% pull(exposure) %>% unique() # 35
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
tree = hclust(dist(t(tree_data)), 'complete')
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
ggsave('graph/fig4a_diff_metab_preterm.pdf', width = 9, height = 2.7)

# fig4b KEGG enriched pathway ----------------------------------------------------------
# differential metabolites
df = read.xlsx('results/diff_metabolite_preterm_logz.xlsx')
meta_sel = df %>% filter(pv_FDR<0.05) %>% pull(exposure) %>% unique() # 35
df = df %>% select(exposure, sugg_cmpd_name:kegg_map) %>% 
  filter(exposure %in% meta_sel) %>% unique() %>% 
  mutate(sugg_cmpd_name = metab_std_name(sugg_cmpd_name))
# write.xlsx(df, 'metab_enrich/metab_tab_enrich35.xlsx')

# Pathway enrichment analysis using MetaboAnalyst 6.0 (online)
enrich_tab = read.xlsx('metab_enrich/msea_ora_result.xlsx')
enrich_tab = enrich_tab %>% filter(FDR < 0.05)
col_path = '#4a7b9d'
ggplot(enrich_tab, aes(x = pathway, y = -log10(Raw.p)))+
  geom_col(fill = col_path, width = 0.5)+
  geom_text(aes(label = pathway), y = 0.08, hjust = 0, color = 'black', size = 4.7)+
  geom_text(aes(label = cmpd), y = 0.08, hjust = 0, vjust = 3.6, size = 4,
            fontface='italic', color = col_path)+
  scale_x_discrete(limits = rev(enrich_tab$pathway))+
  scale_y_continuous(expand = c(0,0))+
  coord_flip()+
  theme_classic(base_line_size = 0.5)+
  labs(y = expression(paste("-log"[10],' ',italic(P))))+
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.title.y = element_blank(), 
        axis.title.x = element_text(size = 20),
        axis.text.x = element_text(color='black', size = 15))
ggsave('graph/fig4b_kegg_pathway_enrich.pdf', width = 4, height = 6, device = cairo_pdf)

# fig4c External validation of virus-metabolite associations ------------------------------------------------------
vm_cor = read.xlsx('results/metab_micro_lme_adjwt_core_micro.xlsx')
vm_cor = vm_cor %>% filter(source=='virus' & pv_FDR < 0.05)
vm_val = read.xlsx('results/corr_virus_metab_lme_metafor_validated_core_micro.xlsx')
vm_val = vm_val %>% filter(pv_FDR < 0.05 & Q_pv > 0.05)
cor_count = vm_cor %>% group_by(sugg_cmpd_name) %>% summarise(count = n()) %>% 
  left_join(vm_val %>% group_by(sugg_cmpd_name) %>% summarise(count_val = n()) %>% 
              tidyr::complete(sugg_cmpd_name = unique(vm_cor$sugg_cmpd_name)) %>% 
              mutate(count_val = ifelse(is.na(count_val), 0, count_val))) %>% 
  mutate(name = metab_std_name(sugg_cmpd_name)) %>% 
  mutate(prop = count_val/count)
m_order = cor_count %>% arrange(desc(count), desc(count_val)) %>% pull(name)
cor_count$name = factor(cor_count$name, levels = m_order)

p1 = ggplot(cor_count, aes(x = name))+
  geom_segment(aes(y = count_val, yend = count), linewidth = 0.2)+
  geom_point(aes(y=count, shape = 'Discovery'), color = '#e66236', size = 1.8)+
  geom_point(aes(y=count_val, shape = 'Validated'), color = '#65599f', size = 1.8)+
  guides(shape = guide_legend(title = NULL))+
  labs(y = 'Virus-metabolite associations')+
  theme_bw(base_line_size = 0.3)+
  theme(axis.text.x = element_text(color='black', size=9, angle = 40, hjust=1),
        axis.text.y = element_text(color='black', size=9),
        axis.title.y = element_text(size = 9),
        axis.title.x = element_blank(),
        panel.grid.major.x = element_line(linetype = 2),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
        legend.background = element_blank(),
        legend.position = 'none',
        plot.background = element_blank(),
        plot.margin = margin(0,0,0,5,'mm'))
# ggsave('graph/fig4c_validated_virus_metab_lme.pdf', width = 7, height = 3.8, device = cairo_pdf)

# fig4d External validation of bacteria-metabolite associations ------------------------------------------------------
bm_cor = read.xlsx('results/metab_micro_lme_adjwt_core_micro.xlsx')
bm_cor = bm_cor %>% filter(source=='bact' & pv_FDR < 0.05)
bm_val = read.xlsx('results/corr_bact_metab_lme_metafor_validated_core_micro.xlsx')
bm_val = bm_val %>% filter(pv_FDR < 0.05 & Q_pv > 0.05)
cor_count = bm_cor %>% group_by(sugg_cmpd_name) %>% summarise(count = n()) %>% 
  left_join(bm_val %>% group_by(sugg_cmpd_name) %>% summarise(count_val = n()) %>% 
              tidyr::complete(sugg_cmpd_name = unique(bm_cor$sugg_cmpd_name)) %>% 
              mutate(count_val = ifelse(is.na(count_val), 0, count_val))) %>% 
  mutate(name = metab_std_name(sugg_cmpd_name)) %>% 
  mutate(prop = count_val/count)
m_order = cor_count %>% arrange(desc(count), desc(count_val)) %>% pull(name)
cor_count$name = factor(cor_count$name, levels = m_order)

p2 = ggplot(cor_count, aes(x = name))+
  geom_segment(aes(y = count_val, yend = count), linewidth = 0.2)+
  geom_point(aes(y=count, shape = 'Discovery'), color = '#e66236', size = 1.8)+
  geom_point(aes(y=count_val, shape = 'Validated'), color = '#65599f', size = 1.8)+
  guides(shape = guide_legend(title = NULL))+
  scale_y_continuous(breaks = c(0,2,4,6,8,10))+
  labs(y = 'Bacteria-metabolite associations')+
  theme_bw(base_line_size = 0.3)+
  theme(axis.text.x = element_text(color='black', size=9, angle = 40, hjust=1),
        axis.text.y = element_text(color='black', size=9),
        axis.title.y = element_text(size = 9),
        axis.title.x = element_blank(),
        panel.grid.major.x = element_line(linetype = 2),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
        legend.background = element_blank(),
        legend.position = c(1,1), legend.justification = c(1, 1),
        legend.text = element_text(size = 8),
        plot.background = element_blank())

(p1 + p2) + plot_layout(widths = c(35,20))&
  theme(plot.background = element_blank())
ggsave('graph/fig4cd_validated_micro_metab_lme.pdf', width = 10.5, height = 3.3, device = cairo_pdf)

# figS6 Virus-metabolite network --------------------------------------------------------
library(ggraph)
library(tidygraph)
vm_cor = read.xlsx('results/metab_micro_lme_adjwt_core_micro.xlsx')
vm_cor = vm_cor %>% filter(source=='virus' & pv_FDR < 0.05)
blist = c('g__Klebsiella','g__Prevotella','g__Actinomyces',
          'g__Colidextribacter','g__Subdoligranulum')
vb_link = vm_cor %>% select(micro_name, host_name = SILVA_genus) %>% 
  unique() %>% arrange(host_name) %>% 
  mutate(host_name = ifelse(host_name %in% blist, host_name, 'Others/unassigned'))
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
network = igraph::graph_from_data_frame(df, directed = F)
network = as_tbl_graph(network) %>% activate(nodes) %>% 
  mutate(degree = centrality_degree()) %>% 
  mutate(nodetype = case_when(str_detect(name, 'contig') ~ 'Viruses',
                              name %in% metab_std_name(vm_cor$sugg_cmpd_name) ~ 'Metabolites',
                              .default = 'Bacteria')) %>% 
  mutate(nodetype = factor(nodetype, levels = c('Metabolites','Bacteria','Viruses')))

# Defining text labels for visualization
blabel = c('Klebsiella','Prevotella','Actinomyces','Colidextribacter','Subdoligranulum','Others/unassigned')
mlabel = as_tbl_graph(network) %>% activate(nodes) %>% as_tibble %>% 
  filter(degree > 5 & nodetype=='Metabolites') %>% pull(name)
col_node = c("#7acdea", "#839B97", "#fdd14c")
col_edge = c('#ee7c6e','#3971AA', 'black')
col_text = c('#7eabcb','#f591b6')
set.seed(1234)
layout = create_layout(network, 'kk', maxiter = 10000, weights = dist)
ggraph(layout)+
  geom_edge_fan(aes(color = as.character(edge_sign), width = mlogp), alpha = 0.3)+
  scale_edge_color_manual(breaks = c('1','-1','0'), values = col_edge, name='Links',
                          label=c('Positive correlation','Negative correlation','Predicted host'))+
  scale_edge_width_continuous(guide = NULL, range = c(0.2,0.6))+
  geom_node_point(aes(fill = nodetype, shape = nodetype, size = degree), 
                  color = 'black', stroke = 0.3)+
  geom_node_text(aes(label = ifelse(name %in% mlabel, name, NA)), 
                 size = 3.5, fontface = 'bold', color = "black")+
  geom_node_text(aes(label = ifelse(name %in% blabel, name, NA)), 
                 fontface = 'bold.italic', color = "#1e2f34")+
  scale_shape_manual(values = c(21,24,22), name = 'Node types')+
  scale_size_continuous(guide = NULL, range = c(1,5))+
  scale_fill_manual(values = col_node, name = 'Node types')+
  theme_void() + coord_equal()+
  theme(legend.position = 'bottom', legend.direction = 'vertical',
        legend.title.position = 'left')
ggsave('graph/figS6_multiomic_network.pdf', width = 8, height = 8, device = cairo_pdf)


# figS7 Bacteria-metabolite heatmap ------------------------------------------------------
bm_cor = read.xlsx('results/metab_micro_lme_adjwt_core_micro.xlsx')
binfo = fread('data/g_genus.txt') %>% select(micro_name=ID, genus) %>% unique()
bm_cor = bm_cor %>% filter(source=='bact') %>% left_join(binfo)
bm_cor = bm_cor %>% mutate(beta_0 = ifelse(pv < 0.05, beta, NA)) %>% 
  mutate(sugg_cmpd_name = metab_std_name(sugg_cmpd_name),
         genus_name = genus_std_name(genus))
bm_val = read.xlsx('results/corr_bact_metab_lme_metafor_validated_core_micro.xlsx')
bm_val = bm_val %>% left_join(binfo) %>% filter(pv_FDR < 0.05 & Q_pv > 0.05) %>% 
  mutate(sugg_cmpd_name = metab_std_name(sugg_cmpd_name),
         genus_name = genus_std_name(genus))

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
ggsave('graph/figS7_bact_metab_lme.pdf', width = 9.3, height = 5.8, device = cairo_pdf)


# figS8a/S8b Bacterial and viral contributions to metabolites ---------------------------------------
library(tidytext)
# discovery set
r2_in = read.xlsx('results/total_micro_to_metab_lmeR2_adjwt.xlsx')
df = r2_in %>% 
  mutate(FDR_total = p.adjust(pv_total, 'BH')) %>% 
  filter(FDR_total < 0.05) %>% 
  mutate(R2_both = R2_both+R2_both2,
         genus = str_remove(genus, '^g__'),
         sugg_cmpd_name = metab_std_name(sugg_cmpd_name),) %>% 
  select(genus, sugg_cmpd_name, R2_virus_net, R2_bact_net, R2_both, pv_inter) %>% 
  reshape2::melt(id.vars = c(1,2,6)) %>% 
  mutate(value = pmax(value, 0))
df_pv = df %>% group_by(genus, sugg_cmpd_name) %>%
  summarise(pv_inter = ifelse(any(variable=='R2_both'&value==0),NA,first(pv_inter)),
            total_R2 = sum(value), .groups = 'drop') %>% 
  mutate(text = ifelse(pv_inter < 0.05, "*", NA))
df = df %>% left_join(df_pv %>% select(genus, sugg_cmpd_name, total_R2)) %>%
  mutate(sugg_cmpd_name = reorder_within(sugg_cmpd_name, total_R2, genus))
df_pv = df_pv %>% mutate(sugg_cmpd_name = reorder_within(sugg_cmpd_name, total_R2, genus))
df$variable = factor(df$variable, levels=c('R2_both','R2_bact_net','R2_virus_net'))

vpa_col = c("#F0D05C", "#839B97", '#BDB6A8')
p1 = ggplot(df, aes(x = value, y = sugg_cmpd_name, fill = variable)) +
  facet_wrap(~genus, nrow = 1, scales = "free_y") +
  geom_col(position = "stack", width = 0.7) +
  geom_text(data = df_pv, aes(x = total_R2, y = sugg_cmpd_name, label = text),
            inherit.aes = FALSE, hjust = 0, vjust = 0.7, size = 4, color = "black") +
  scale_y_reordered() +
  scale_x_continuous(expand = c(0.08,0)) +
  scale_fill_manual(values = vpa_col, limits = c('R2_virus_net','R2_bact_net','R2_both'),
                    labels = c('Unique viral variance','Unique bacterial variance','Shared & interactive variance')) +
  labs(x = bquote(R^2), y = "") +
  theme_bw(base_line_size = 0.5) +
  theme(legend.position = "none", 
        legend.title = element_blank(),
        panel.grid = element_blank(), 
        strip.background = element_rect(fill = "grey90", color = "black"), 
        strip.text = element_text(face = "italic", size = 10.5, color = 'black'),
        axis.text.y = element_text(size = 10, color = "black"),
        axis.text.x = element_text(size = 9, color = "black"),
        axis.title.x = element_text(size = 10, color = "black"),
        axis.title.y = element_blank())

# validation set
r2_ex = read.xlsx('results/total_micro_to_metab_lmeR2_adjwt_validation.xlsx')
df = r2_ex %>% 
  mutate(FDR_total = p.adjust(pv_total, 'BH')) %>% 
  filter(FDR_total < 0.05) %>% 
  mutate(R2_both = R2_both+R2_both2,
         genus = str_remove(genus, '^g__'),
         sugg_cmpd_name = metab_std_name(sugg_cmpd_name),) %>% 
  select(genus, sugg_cmpd_name, R2_virus_net, R2_bact_net, R2_both, pv_inter) %>% 
  reshape2::melt(id.vars = c(1,2,6)) %>% 
  mutate(value = pmax(value, 0))
df_pv = df %>% group_by(genus, sugg_cmpd_name) %>%
  summarise(pv_inter = ifelse(any(variable=='R2_both'&value==0),NA,first(pv_inter)),
            total_R2 = sum(value), .groups = 'drop') %>% 
  mutate(text = ifelse(pv_inter < 0.05, "*", NA))
df = df %>% left_join(df_pv %>% select(genus, sugg_cmpd_name, total_R2)) %>%
  mutate(sugg_cmpd_name = reorder_within(sugg_cmpd_name, total_R2, genus))
df_pv = df_pv %>% mutate(sugg_cmpd_name = reorder_within(sugg_cmpd_name, total_R2, genus))
df$variable = factor(df$variable, levels=c('R2_both','R2_bact_net','R2_virus_net'))

vpa_col = c("#F0D05C", "#839B97", '#BDB6A8')
p2 = ggplot(df, aes(x = value, y = sugg_cmpd_name, fill = variable)) +
  facet_wrap(~genus, nrow = 1, scales = "free_y") +
  geom_col(position = "stack", width = 0.7) +
  geom_text(data = df_pv, aes(x = total_R2, y = sugg_cmpd_name, label = text),
            inherit.aes = FALSE, hjust = 0, vjust = 0.7, size = 4, color = "black") +
  scale_y_reordered() +
  scale_x_continuous(expand = c(0.08,0)) +
  scale_fill_manual(values = vpa_col, limits = c('R2_virus_net','R2_bact_net','R2_both'),
                    labels = c('Unique viral variance','Unique bacterial variance','Shared & interactive variance')) +
  labs(x = bquote(R^2), y = "") +
  theme_bw(base_line_size = 0.5) +
  theme(legend.position = "bottom", 
        legend.title = element_blank(),
        panel.grid = element_blank(), 
        strip.background = element_rect(fill = "grey90", color = "black"), 
        strip.text = element_text(face = "italic", size = 10.5, color = 'black'),
        axis.text.y = element_text(size = 10, color = "black"),
        axis.text.x = element_text(size = 9, color = "black"),
        axis.title.x = element_text(size = 10, color = "black"),
        axis.title.y = element_blank())

(wrap_elements(p1) / wrap_elements(p2))+
  plot_annotation(tag_levels = 'a')
ggsave('graph/figS8_metab_bact_virus_interaction.pdf', width = 16, height = 8.5, device = cairo_pdf)


# fig4e Biological link -------------------------------------------------------
vm_cor = read.xlsx('results/metab_micro_lme_adjwt_core_micro.xlsx')
host_info = unique(vm_cor %>% filter(source=='virus') %>% select(micro_name, host_name:SILVA_lineage))
blist = c('g__Klebsiella','g__Prevotella','g__Actinomyces','g__Colidextribacter','g__Subdoligranulum')
host_info = host_info %>% mutate(host_name = ifelse(SILVA_genus %in% blist, SILVA_genus, 'Others/unassigned'))

# statistical associations
vm_cor = vm_cor %>% filter(source=='virus' & pv_FDR < 0.05) %>% 
  select(contig.id=micro_name, host_name=SILVA_genus, sugg_cmpd_name, beta, pv, pv_FDR) %>% 
  mutate(host_name = ifelse(host_name %in% blist, host_name, 'Others/unassigned'),
         host_name = str_remove(host_name, 'g__'),
         sugg_cmpd_name = metab_std_name(sugg_cmpd_name))
host_levels = c("Prevotella", "Klebsiella", "Actinomyces", "Colidextribacter", "Subdoligranulum", "Others/unassigned")
target_metabs = c("L-Aspartate", "L-Glutamate", "N-Carbamoyl-L-Aspartate",
                  "Glu-Leu", "Trp-Gly", "Thr-Phe", 'Ser-Phe-Ala', 'Phe-Val', 'Glu-Met')
stats_agg = vm_cor %>% filter(sugg_cmpd_name %in% target_metabs) %>%
  group_by(host_name, sugg_cmpd_name) %>%
  summarise(sig_count = n(), .groups = "drop") %>%
  mutate(host_name = factor(host_name, levels = host_levels),
         sugg_cmpd_name = factor(sugg_cmpd_name, levels = target_metabs))

p1 = ggplot(stats_agg, aes(x = sugg_cmpd_name, y = host_name)) +
  geom_point(aes(size = sig_count, fill = sig_count), shape = 21, color = "black", stroke = 0.6) +
  scale_fill_gradient(low = "#bad3e3", high = "#284B63", breaks = c(5,15,25)) +
  scale_size_continuous(range = c(3, 8), breaks=c(5,15,25)) +
  guides(fill = guide_legend(), size = guide_legend()) +
  labs(y = 'Predicted bacterial hosts', fill = 'Significant count', 
       size = 'Significant count')+
  theme_minimal() +
  theme(
    axis.title.x = element_blank(),
    axis.title.y = element_text(size = 10.5, color = "black"),
    axis.text.x = element_text(size = 9, color = "black", angle = 40, vjust = 1, hjust = 1), 
    axis.text.y = element_text(size = 9.5, color = "black", face = 'italic'),
    panel.grid.major = element_line(color = "grey90", linetype = "dashed"),
    panel.grid.minor = element_blank(),
    legend.position = "bottom"
  )

# AMG presence
vlink = read.xlsx('results/enzyme_predict_ec196.xlsx')
vlink = vlink %>% left_join(host_info %>% select(contig.id=micro_name, host_name)) %>% 
  relocate(host_name, contig.id, .before = 1) %>% 
  select(host_name, contig.id, Accession, score, module, FinalResult, accepted_name, reaction) %>% 
  filter(module!='Other AMGs') %>% 
  mutate(host_name = str_remove(host_name, 'g__'),
         accepted_name = str_replace(accepted_name, "^(?!dUTP)(.)", toupper))

module_levels <- c("Aspartate metabolism", "Glutamate-coupled\naminotransferases", "Nucleotide metabolism", "Peptidases")
AMG_agg = vlink %>% group_by(host_name, module, accepted_name) %>%
  summarise( flag = 1) %>% 
  mutate(module = case_match(module, 'Glutamate-coupled aminotransferases'~'Glutamate-coupled\naminotransferases', .default = module)) %>% 
  mutate(host_name = factor(host_name, levels = host_levels),
         module = factor(module, levels = module_levels)) %>% 
  group_by(module) %>%
  tidyr::complete(host_name, accepted_name, fill = list(flag = 0)) %>%
  ungroup()

module_col = c('#427AB2','#F09148','#C59D94',"#D4A86A")
p2 = ggplot(AMG_agg, aes(x = accepted_name, y = host_name, fill = flag))+
  facet_grid2(~module, scales = 'free', space = 'free',
              strip = strip_themed(background_x = elem_list_rect(fill = module_col)))+
  geom_tile(color = 'grey10')+
  scale_x_discrete(expand = c(0,0))+
  scale_y_discrete(expand = c(0,0))+
  scale_fill_gradient(low = 'white', high = '#284B63')+
  labs(y = 'Predicted bacterial hosts')+
  theme_minimal()+
  theme(
    axis.title.x = element_blank(), 
    axis.text.y = element_blank(),
    axis.title.y = element_blank(),
    axis.text.x = element_text(size = 9, color = "black", angle = 40, vjust = 1, hjust = 1), 
    panel.grid = element_blank(),
    strip.text = element_text(size = 8, color = 'white', lineheight = 0.8),
    panel.spacing = unit(0, "mm"),
    legend.position = 'none',
    strip.background = element_rect(color = 'transparent')
  )
(p1 | p2) + plot_layout(widths = c(1.1,2))&
  theme(plot.background = element_blank())
ggsave('graph/fig4e_biological_link.pdf', width = 10.5, height = 4.6)

