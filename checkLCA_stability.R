set.seed(123)
seeds = c(sample(1:100,3),sample(101:1000,3),sample(1001:100000,4))
seeds  # 31    79    51   626   295   918 63708  7746 17128 22491

LCA_pred_class = NULL
for (seed in seeds){
  load(paste0("~/BPR/rerun101425/LCA_models/nes5_",seed,".RData"))
  nes_temp = nes5
  print(table(nes_temp$predclass))
  LCA_pred_class = bind_cols(LCA_pred_class,nes_temp$predclass)
}

colnames(LCA_pred_class) = seeds

tab1 = apply(LCA_pred_class,2,table)

tab1[c(2,5,3,4,1),2]
# 79: 25431
tab1[c(1,2,4,3,5),10]
# 22491: 12435

tab2 = apply(tab1,2,sort)
tab2[,-c(7,8)]
