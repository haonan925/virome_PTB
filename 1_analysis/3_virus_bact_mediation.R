#######################################################
# Analyses in Fig 3
# virus-bact-preterm mediation analysis 
# bact-virus-preterm mediation analysis 
#######################################################
library(dplyr)
library(data.table)
library(stringr)
library(reshape2)
library(openxlsx)
library(ggplot2)
library(patchwork)
library(vegan)
library(weights)
library(lme4)
library(lmerTest)
library(doSNOW)
library(patchwork)
source('help_func.R')
select = dplyr::select

# loading data ----------------------------------------------------------------
vdata = readRDS('data/virome_mixed_relab.rds')
bdata = readRDS('data/16s_clr.rds')
hostinfo = fread('data/hostinfo_iphop.txt')
binfo = fread('data/g_genus.txt')
id_info = readRDS('data/id_cov_long.rds')
datac = id_info %>% left_join(vdata %>% select(-group)) %>% left_join(bdata) %>% 
  mutate(across(starts_with('cat_'), ~as.numeric(as.factor(.x)))-1)
# HSEA-enriched & differential bacterial genus
glist = read.xlsx('results/diff_16s_preterm_clr_iphop_nosign.xlsx')
glist = glist %>% filter(pv < 0.05) %>% pull(genus) %>% unique()
# GSEA leading edge viral contigs
gsea_rlt = readRDS('results/gsea_nosign_contig_host.rds')
vlist = split(gsea_rlt$leadingEdge, gsea_rlt$period)
vlist = lapply(vlist, function(x) unique(unlist(x)))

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
table(hostlist %>% select(genus, period))

# mediation analysis PC1 binary PTB ---------------------------------------------------------
library(mediation)
cov_name = c('wk','age','BMI_prep','parity','smk','drk','no_inflam_prep',"cat_carbo",
             "cat_meat","cat_egg","cat_dairy","cat_vege","cat_fruit", "transit_grp2")

# bact-virus-preterm
rlt = c()
for (i in 1:3){
  for (j in i:3){
    period_bact = paste0('T', i)
    period_virus = paste0('T',j)
    cat('\n', format(Sys.time()), 'Bact:', period_bact, 'Vir:', period_virus, '\n')
    pair_list = data.frame(microi = glist, virus_cluster = glist)
    
    cl <- makeCluster(getOption("cl.cores", 12))
    registerDoSNOW(cl)
    pb <- txtProgressBar(max = nrow(pair_list), style = 3)
    progress <- function(n) setTxtProgressBar(pb, n)
    opts <- list(progress = progress)
    
    tmp_rlt = foreach(ll = 1:nrow(pair_list), .combine = rbind, .options.snow = opts,
                      .packages = c('dplyr','stringr','mediation','weights')) %dopar% {
      microi = pair_list$microi[ll]
      virus_cluster = pair_list$virus_cluster[ll]
      
      # get virome PC1
      data_virus = datac %>% filter(period==period_virus) %>% data.frame()
      v_match = hostlist %>% filter(period==period_virus) %>% 
        filter(genus==microi) %>% pull(contig.id)
      PC_match = get_PC(data_virus %>% select(all_of(v_match)), thre = 0)
      cat(sprintf('PC1 contr: %.2f\n', PC_match$contr))
      data_virus = cbind(data_virus, PC_match$df)
      
      # merge with bacterial data
      newgid = binfo %>% filter(genus==microi) %>% pull(ID)
      data_merge = data_virus %>% select(id, PC1) %>% 
        left_join(datac %>% filter(period==period_bact) %>% 
                    select(id, group, all_of(c(newgid,cov_name))), by = 'id')
      if (nrow(data_merge)==0) next
      data_merge$group = as.numeric(data_merge$group =='Preterm')
      dummy_data <- model.matrix(~ . - id, data = data_merge)[,-1] %>% data.frame()
      cov_name2 = setdiff(names(dummy_data), c('group','PC1',newgid))
      tmp = cbind(virus_cluster, period_bact, period_virus, PC1_contr=PC_match$contr,
                  my.mediation.binary(newgid,'PC1','group',dummy_data,cov_name2))
      tmp$X = microi
      tmp
    }
    stopCluster(cl)
    close(pb)
    rlt = rbind(rlt, tmp_rlt)
    write.xlsx(rlt, 'results/mediation_16shost_to_contigsPC1_binary_iphop_gsea.xlsx')
  }
}

# virus-bact-preterm
cov_name = c('wk','age','BMI_prep','parity','smk','drk','no_inflam_prep',"cat_carbo",
             "cat_meat","cat_egg","cat_dairy","cat_vege","cat_fruit", "transit_grp2")
rlt = c()
for (i in 1:3){
  for (j in i:3){
    period_virus = paste0('T',i)
    period_bact = paste0('T', j)
    cat('\n',format(Sys.time()), 'Vir:', period_virus, 'Bact:', period_bact, '\n')
    pair_list = data.frame(microi = glist, virus_cluster = glist)
    
    cl <- makeCluster(getOption("cl.cores", 12))
    registerDoSNOW(cl)
    pb <- txtProgressBar(max = nrow(pair_list), style = 3)
    progress <- function(n) setTxtProgressBar(pb, n)
    opts <- list(progress = progress)
    
    tmp_rlt = foreach(ll = 1:nrow(pair_list), .combine = rbind, .options.snow = opts,
                      .packages = c('dplyr','stringr','mediation')) %dopar% {
      microi = pair_list$microi[ll]
      virus_cluster = pair_list$virus_cluster[ll]
      
      # get virome PC1
      data_virus = datac %>% filter(period==period_virus) %>% data.frame()
      v_match = hostlist %>% filter(period==period_virus) %>% 
        filter(genus==microi) %>% pull(contig.id)
      PC_match = get_PC(data_virus %>% select(all_of(v_match)), thre = 0)
      cat(sprintf('PC1 contr: %.2f\n', PC_match$contr))
      data_virus = cbind(data_virus, PC_match$df)
      
      # merge with bacterial data
      newgid = binfo %>% filter(genus==microi) %>% pull(ID)
      data_merge = data_virus %>% select(id, PC1) %>% 
        left_join(datac %>% filter(period==period_bact) %>% select(id, group, all_of(newgid)), by = 'id') %>% 
        left_join(datac %>% filter(period==period_virus) %>% select(id, all_of(cov_name)), by = 'id')
      if (nrow(data_merge)==0) next
      data_merge$group = as.numeric(data_merge$group =='Preterm')
      dummy_data <- model.matrix(~ . - id, data = data_merge)[,-1] %>% data.frame()
      cov_name2 = setdiff(names(dummy_data), c('group','PC1',newgid))
      tmp = cbind(virus_cluster, period_bact, period_virus, PC1_contr=PC_match$contr,
                  my.mediation.binary('PC1',newgid,'group',dummy_data,cov_name2))
      tmp$M = microi
      tmp
    }
    stopCluster(cl)
    close(pb)
    rlt = rbind(rlt, tmp_rlt)
    write.xlsx(rlt, 'results/mediation_contigsPC1_to_16shost_binary_iphop_gsea.xlsx')
  }
}
