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
binfo = fread('data/g_genus_new.txt')
id_info = readRDS('data/id_cov_long.rds')
datac = id_info %>% left_join(vdata %>% select(-group)) %>% left_join(bdata)
# differential viral contigs
rlt_pool = read.xlsx('results/diff_contigs_preterm_mixed.xlsx')
rlt_pool = rlt_pool %>% filter(pv_FDR < 0.2) %>% rename(contig.id=exposure)
vlist = unique(rlt_pool %>% pull(contig.id)) # 任意一期显著
vlist = list(T1 = vlist, T2 = vlist, T3 = vlist)
# differential bacterial hosts
glist = c('g__Bifidobacterium','g__Eubacterium','g__Burkholderia',
          'g__Blautia','g__Streptococcus', 'g__Rothia', 'g__Bacteroides',
          'g__Escherichia', 'g__Agathobacter', 'g__Alistipes','g__Prevotella')

hostlist = do.call(rbind, lapply(vlist, function(x){
  hostinfo %>% 
    filter(genus2 %in% glist) %>% 
    filter(contig.id %in% x) %>%
    select(genus=genus2, contains('contig')) %>% 
    arrange(genus) %>% 
    mutate(genus = case_match(genus, 'g__Burkholderia'~'g__Burkholderia-Caballeronia-Paraburkholderia',
                              'g__Escherichia'~'g__Escherichia-Shigella', .default = genus)) %>% 
    left_join(binfo %>% select(genus, gid=ID)) %>% 
    relocate(gid, .before = 1) %>% 
    data.frame()
}))
hostlist$period = str_remove(rownames(hostlist), '\\..*$')
table(hostlist %>% select(genus, period))

# mediation analysis PC1 binary PTB ---------------------------------------------------------
library(mediation)
glist = c('g__Bifidobacterium','g__Eubacterium','g__Burkholderia-Caballeronia-Paraburkholderia',
          'g__Blautia','g__Streptococcus', 'g__Rothia', 'g__Bacteroides',
          'g__Escherichia-Shigella', 'g__Agathobacter', 'g__Alistipes','g__Prevotella')

# bact-virus-preterm
cov_name = c('age','BMI_prep','wk','smk','drk','no_inflam_prep')
rlt = c()
for (i in 1:3){
  for (j in i:3){
    period_bact = paste0('T', i)
    period_virus = paste0('T',j)
    cat('\n', format(Sys.time()), 'Vir:', period_virus, 'Bact:', period_bact, '\n')
    pair_list = data.frame(microi = glist, virus_cluster = c(glist, rep('All', length(glist))))
    
    cl <- makeCluster(getOption("cl.cores", 12))
    registerDoSNOW(cl)
    pb <- txtProgressBar(max = nrow(pair_list), style = 3)
    progress <- function(n) setTxtProgressBar(pb, n)
    opts <- list(progress = progress)
    
    tmp_rlt = foreach(ll = 1:nrow(pair_list), 
            .combine = rbind, 
            .packages = c('dplyr','stringr','mediation','weights'),
            .options.snow = opts) %dopar% {
        microi = pair_list$microi[ll]
        virus_cluster = pair_list$virus_cluster[ll]
        
        # get PC1 for viruses
        data_virus = datac %>% filter(period==period_virus) %>% data.frame() 
        if (virus_cluster == 'All'){
          v_match = vlist[[period_virus]]
        } else{
          v_match = hostlist %>% filter(period==period_virus) %>% 
            filter(genus==microi) %>% pull(contig.id)
        }
        PC_match = get_PC(data_virus %>% select(all_of(v_match)), thre = 0)
        cat(sprintf('PC1 contr: %.2f\n', PC_match$contr))
        data_virus = cbind(data_virus, PC_match$df)
        
        # merge with bacterial data
        newgid = binfo %>% filter(genus2==microi) %>% pull(ID)
        data_merge = data_virus %>% select(id, PC1) %>% 
          left_join(datac %>% filter(period==period_bact) %>% 
                      select(id, group, all_of(c(newgid,cov_name))), by = 'id')
        if (nrow(data_merge)==0) next
        data_merge$group = as.numeric(data_merge$group =='Preterm')
        tmp = cbind(virus_cluster, period_bact, period_virus, PC1_contr=PC_match$contr,
                    wt.mediation.binary(newgid,'PC1','group',data_merge,cov_name))
        tmp$X = microi
        tmp
    }
    stopCluster(cl)
    close(pb)
    rlt = rbind(rlt, tmp_rlt)
    write.xlsx(rlt, 'results/mediation_16shost_to_contigsPC1_binary_iphop_fdr20.xlsx')
  }
}

# virus-bact-preterm
cov_name = c('age','BMI_prep','wk','smk','drk','no_inflam_prep')
rlt = c()
for (i in 1:3){
  for (j in i:3){
    period_virus = paste0('T',i)
    period_bact = paste0('T', j)
    cat('\n',format(Sys.time()), 'Vir:', period_virus, 'Bact:', period_bact, '\n')
    pair_list = data.frame(microi = glist, virus_cluster = c(glist, rep('All', length(glist))))
    
    cl <- makeCluster(getOption("cl.cores", 12))
    registerDoSNOW(cl)
    pb <- txtProgressBar(max = nrow(pair_list), style = 3)
    progress <- function(n) setTxtProgressBar(pb, n)
    opts <- list(progress = progress)
    
    tmp_rlt = foreach(ll = 1:nrow(pair_list), .combine = rbind, .options.snow = opts,
                      .packages = c('dplyr','stringr','mediation')) %dopar% {
      microi = pair_list$microi[ll]
      virus_cluster = pair_list$virus_cluster[ll]
      
      # get PC1 for viruses
      data_virus = datac %>% filter(period==period_virus) %>% data.frame()
      if (virus_cluster == 'All'){
        v_match = vlist[[period_virus]]
      } else{
        v_match = hostlist %>% filter(period==period_virus) %>% 
          filter(genus==microi) %>% pull(contig.id)
      }
      PC_match = get_PC(data_virus %>% select(all_of(v_match)), thre = 0)
      cat(sprintf('PC1 contr: %.2f\n', PC_match$contr))
      data_virus = cbind(data_virus, PC_match$df)
      
      # merge with bacterial data
      newgid = binfo %>% filter(genus2==microi) %>% pull(ID)
      data_merge = data_virus %>% select(id, PC1) %>% 
        left_join(datac %>% filter(period==period_bact) %>% 
                    select(id, group, all_of(c(newgid,cov_name))), by = 'id')
      if (nrow(data_merge)==0) next
      data_merge$group = as.numeric(data_merge$group =='Preterm')
      tmp = cbind(virus_cluster, period_bact, period_virus, PC1_contr=PC_match$contr,
                  wt.mediation.binary('PC1',newgid,'group',data_merge,cov_name))
      tmp$M = microi
      tmp
    }
    stopCluster(cl)
    close(pb)
    rlt = rbind(rlt, tmp_rlt)
    write.xlsx(rlt, 'results/mediation_contigsPC1_to_16shost_binary_iphop_fdr20.xlsx')
  }
}


# mediation analysis pairwise PTB --------------------------------
library(mediation)
glist = c('g__Bifidobacterium','g__Eubacterium','g__Burkholderia-Caballeronia-Paraburkholderia',
          'g__Blautia','g__Streptococcus', 'g__Rothia', 'g__Bacteroides',
          'g__Escherichia-Shigella', 'g__Agathobacter', 'g__Alistipes','g__Prevotella')
# bact-virus-preterm
cov_name = c('age','BMI_prep','wk','smk','drk','no_inflam_prep')
rlt = c()
for (microi in glist){
  for (i in 1:3){
    for (j in i:3){
      period_bact = paste0('T', i)
      period_virus = paste0('T',j)
      v_match = hostlist %>% filter(period==period_virus) %>% 
          filter(genus==microi) %>% pull(contig.id)
      
      for (virus_i in v_match){
        cat('Bact:', microi, period_bact, '-> Vir:', virus_i, period_virus, '\n')
        data_virus = datac %>% filter(period==period_virus) %>% data.frame()
        newgid = binfo %>% filter(genus2==microi) %>% pull(ID)
        data_merge = data_virus %>% select(id, all_of(virus_i)) %>% 
          left_join(datac %>% filter(period==period_bact) %>% 
                      select(id, group, all_of(c(newgid,cov_name))), by = 'id')
        if (nrow(data_merge)==0) next
        data_merge$group = as.numeric(data_merge$group =='Preterm')
        tmp = cbind(period_bact, period_virus, 
                    tryCatch(
                      wt.mediation.binary(newgid,virus_i,'group',data_merge,cov_name),
                      error = function(e) {
                        data.frame(X=newgid, M=virus_i, TE=NA, TE.pv=NA, prop=NA, prop.pv=NA, 
                                   ADE=NA, ADE.pv=NA, ACME=NA, ACME.pv=NA)
                      }))
        tmp$X = microi
        rlt = rbind(rlt, tmp)
      }
    }
  }
}
write.xlsx(rlt, 'results/mediation_pairwise_16shost_to_contigs_binary_iphop_fdr20.xlsx')

# virus-bact-preterm
cov_name = c('age','BMI_prep','wk','smk','drk','no_inflam_prep')
rlt = c()
for (microi in glist){
  for (i in 1:3){
    for (j in i:3){
      period_virus = paste0('T',i)
      period_bact = paste0('T', j)
      v_match = hostlist %>% filter(period==period_virus) %>% 
        filter(genus==microi) %>% pull(contig.id)
      
      for (virus_i in v_match){
        cat('Vir:', virus_i, period_virus, '-> Bact:', microi, period_bact, '\n')
        data_virus = datac %>% filter(period==period_virus) %>% data.frame()
        newgid = binfo %>% filter(genus2==microi) %>% pull(ID)
        data_merge = data_virus %>% select(id, all_of(virus_i)) %>% 
          left_join(datac %>% filter(period==period_bact) %>% 
                      select(id, group, all_of(c(newgid,cov_name))), by = 'id')
        if (nrow(data_merge)==0) next
        data_merge$group = as.numeric(data_merge$group =='Preterm')
        tmp = cbind(period_bact, period_virus, 
                    tryCatch(
                      wt.mediation.binary(virus_i,newgid,'group',data_merge,cov_name),
                      error = function(e) {
                        data.frame(X=virus_i, M=newgid, TE=NA, TE.pv=NA, prop=NA, prop.pv=NA, 
                                   ADE=NA, ADE.pv=NA, ACME=NA, ACME.pv=NA)
                      }))
        tmp$M = microi
        rlt = rbind(rlt, tmp)
      }
    }
  }
}
write.xlsx(rlt, 'results/mediation_pairwise_contigs_to_16shost_binary_iphop_fdr20.xlsx')

