install.packages("poLCA")
library("poLCA")
setwd('~/BPR')
library(pacman)
p_load(tidyr, dplyr, readr,magrittr)
#load('bpr_clean_covid_num1.RData')
clean_covid_num1 = read_csv("bpr_clean_covid_num1_sensitivity.csv")
str(clean_covid_num1)
table(clean_covid_num1$any_symptom_fu90)
symps = c('fever','cough',"sore_throat",'runny_nose',
          'congestion','fatigue','wheezing','sob',
          'chest_pain','smell','headache',
          'abdominal_pain','diarrhea','vomiting','aches')
          
dt = clean_covid_num1 %>% mutate_if(is.numeric,function(x) x=x+1) %>%
  mutate(
    any_symptom_fu90 = factor(any_symptom_fu90,levels = 1:2,labels=c("No",'Yes')),
    record_type = factor(record_type,levels=1:2,labels=c('Index','Contact')),
    age_grp = factor(age_grp,levels=1:4,labels=c('<18','[18,50)','[50,65)','\u226565')),
    sex = factor(sex,levels = 1:3,labels = c('Female','Male','Other/Unknown')),
    # race_ethnicity = factor(race_ethnicity,levels = 1:6,
    #                         labels = c('NH-White','NH-Black','NH-Asian',
    #                                    'NH-Native','NH-Other','Hispanic')),
    antiviral = factor(antiviral,levels = 1:3,labels=c('Yes',"No",'Unknown')),
    vaccine_infection = factor(vaccine_infection,levels = 1:5,
                               labels=c("Neither",'Vaccine-only',
                                        'Infection-only','Both','Unknown'))
  ) %>%
  mutate_at(c("smoking","asthma","other_lung","heart_disease","diabetes",     
              "cancer","immune","obesity","kidney","liver","immune_meds"),
            function(x) factor(x,levels=1:3,labels=c('Yes','No','Unknown'))) %>%
  mutate_at(symps, function(x) factor(x,levels=1:2,labels=c('No','Yes')))

str(dt)
dt %>% filter_all(any_vars(is.na(.)))
#paste(paste0(names(dt[,-1]),collapse=','),') ~',1)

f = cbind(record_type,age_grp,sex,#race_ethnicity,
          antiviral,vaccine_infection,
          smoking,asthma,other_lung,heart_disease,diabetes,cancer,immune,obesity,
          kidney,liver,immune_meds,fever,cough,sore_throat,runny_nose,
          congestion,fatigue,wheezing,sob,chest_pain,smell,headache,
          abdominal_pain,diarrhea,vomiting,aches ) ~ 1

max_class = 15
result_all = NULL
set.seed(123)
seeds = c(sample(1:100,3),sample(101:1000,3),sample(1001:100000,4))
seeds  # 31    79    51   626   295   918 63708  7746 17128 22491

for (seed in seeds){
    result = matrix(NA,nrow=max_class,ncol=6)
    result[,1] = rep(seed,max_class)
    #nes_all = list()
    set.seed(seed)
    for (i in 1:max_class
         ){
      nes = poLCA(f,dt,nclass=i,maxiter=1e4)
        #nes_all = c(nes,nes_all)
      if(i == 5){
        nes5 = nes
        save(nes5,file=paste0(seed,"nes5_sensitivity.RData"))
      }else if(i==7){
        nes7 = nes
        save(nes7,file=paste0(seed,"nes7_sensitivity.RData"))
      }
        result[i,2] = nes$aic
        result[i,3] = nes$bic
        result[i,4] = nes$Gsq
        result[i,5] = nes$Chisq
        result[i,6] = nes$llik
    }
    result_all = rbind(result_all,result)
}
colnames(result_all) = c('seed','AIC','BIC','G2','X2',"llik")
write_csv(as.data.frame(result_all),'LCA_result_all_sensitivity.csv')

result_all %>% as_tibble %>% group_by(seed) %>% summarise(best=which.min(BIC))

result_all %>% as_tibble %>% group_by(seed) %>% mutate(idx=1:15)%>%arrange(BIC) %>% slice(1:2
                                                                       )
