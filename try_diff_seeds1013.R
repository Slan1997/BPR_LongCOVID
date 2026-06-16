
library(pacman)
pacman::p_load(tidyr, dplyr,readr,stringr,magrittr,PReMiuM)
        
clean_covid_num1 = as.data.frame(read_csv('bpr_clean_covid_num1_1013_newdefn.csv'))
nrow(clean_covid_num1)
str(clean_covid_num1)
covNames = names(clean_covid_num1%>% dplyr::select(-any_symptom_fu90) )
preds = clean_covid_num1[, c(covNames, "any_symptom_fu90")]

n_sweeps = 2e4 #1e4 #
n_burn = 2e4 #1e4 #5e3

start = Sys.time() 

set.seed(123)
seeds = c(sample(1:100,3),sample(101:1000,3),sample(1001:100000,4))
seeds

#index=Sys.getenv("SLURM_ARRAY_TASK_ID")
#i = as.numeric(index)   # i can be from 1 to 10

#nclus = rep(NA,length(seeds))
#clusterSizes = vector("list",length(seeds))

for (n_init in c(10,15,20)){
  clustering = matrix(NA,nrow=nrow(clean_covid_num1),ncol=length(seeds))
  colnames(clustering)=paste0('class_seed',1:length(seeds))
  
  for (i in 1:length(seeds)){
    
    print(seeds[i])
    fit <- profRegr(data = clean_covid_num1, outcome = "any_symptom_fu90", 
                    covNames =covNames, nClusInit = n_init, output = "sp_output",
                    nSweeps = n_sweeps, nBurn = n_burn, predict = preds, 
                    seed = seeds[i])
    #end = Sys.time() 
    
    dissimObj2 <- calcDissimilarityMatrix(fit)
    #heatDissMat(dissimObj2)
    clusObj2 <- calcOptimalClustering(dissimObj2, maxNClusters = 20)
    riskProfileObj2 <- calcAvgRiskAndProfile(clusObj2)
    
    clustering[,i] = riskProfileObj2$riskProfClusObj$clustering
    
    print(riskProfileObj2$riskProfClusObj$nClusters)
    print(riskProfileObj2$riskProfClusObj$clusterSizes)
    
    #nclus[i] = riskProfileObj2$riskProfClusObj$nClusters
    #clusterSizes[[i]] = riskProfileObj2$riskProfClusObj$clusterSizes
    #nclus = riskProfileObj2$riskProfClusObj$nClusters
    #clusterSizes = riskProfileObj2$riskProfClusObj$clusterSizes
    
    #riskProfileObj2
    ## Figure 1a (covariates 1-5)
    #plotRiskProfile(riskProfileObj2, 
    #               paste0('seed_',seeds[i],"_sp-summary-sim-1.png"),
    #             whichCovariates =1:5,orderBy ="Empirical" )
  }
  
  #save(nclus,clusterSizes,
  #     file=paste0('~/BPR/result/bpr_seeds1.RData')) 
  
  clean_covid_out = clean_covid_num1 %>% bind_cols(clustering)
  
  write_csv(clean_covid_out,paste0('~/Desktop/RA_RVTN_VIEW/ML project/rerun1013/BPR result/clean_covid_out_1013_',"n_init",n_init,'.csv'))
}

end = Sys.time() 


seed_table_new = NULL
for (n_init in c(10,15,20)){
  clean_covid_out = read_csv(paste0('~/Desktop/RA_RVTN_VIEW/ML project/rerun1013/BPR result/clean_covid_out_1013_',"n_init",n_init,'.csv'))
  clustering = clean_covid_out %>% dplyr::select(class_seed1:class_seed10 )%>% as.data.frame
  len = lapply(clustering,table) %>% lapply(length) %>% as.numeric
  size = lapply(clustering,table) %>% lapply(\(x) paste0(x,collapse = ', ')) %>%
    unlist%>% as.vector
  seed_table = tibble(`Initial No. clusters`=n_init,
                      `seed index` = 1:10, seed=seeds, `No. clusters` = len,
                    `cluster size` = as.vector(unlist(size)))
  seed_table_new = bind_rows(seed_table_new,seed_table)
}
seed_table_new1 = seed_table_new %>% mutate(row=1:n()) %>%
  relocate(row,1)
seed_table_new1 %>% write_csv("~/Desktop/RA_RVTN_VIEW/ML project/rerun1013/seed_table_new1_1013newdefn.csv")
