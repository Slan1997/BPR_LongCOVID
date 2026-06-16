options(repos = list(CRAN="http://cran.rstudio.com/"))
install.packages('pacman')
library(pacman)
pacman::p_load(tidyr, dplyr,readr,stringr,magrittr,PReMiuM)


#install.packages('pacman')
#library(pacman)
#p_load(tidyr, dplyr, readr,magrittr,PReMiuM)
 #ggplot2,
      # hrbrthemes,viridis,
       # for this project specifically
        
clean_covid_num1 = as.data.frame(read_csv('bpr_clean_covid_num1_sensitivity.csv'))
nrow(clean_covid_num1)
str(clean_covid_num1)
covNames = names(clean_covid_num1%>% dplyr::select(-any_symptom_fu90) )
preds = clean_covid_num1[, c(covNames, "any_symptom_fu90")]

n_sweeps = 2e4 #1e4 #
n_burn = 2e4 #1e4 #5e3

#start = Sys.time() 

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
  
  write_csv(clean_covid_out,paste0('~/BPR/result/clean_covid_out_sensitivity_',"n_init",n_init,'.csv'))
}
