# EVA data challenge 2021: score functions

# set working directory 
setwd("C:/Maths/EVA_DataChallenge")
# read data:
load("data_train.RData")
# show severity thresholds:
u_ba # for BA
u_cnt # for CNT
# show weights used for the weighted RPS:
weights_ba
weights_cnt
#==========================================================
# CNT scoring function:
# ARGS:
# cnt.obs: numeric vector of CNT values
# p.mat: matrix of (predicted) probabilities of dimension=length(cnt.obs)*28 
# Output: single numeric (the score)
#===================================
score_cnt <- function(cnt.obs, p.mat){
# subfunction to calculate inner summation for fixed i
  score_i <- function(cnt_i, p.hat){
    sum(weights_cnt*((u_cnt <= cnt_i) - p.hat)^2)
  }
  AllScores <- sapply(1:length(cnt.obs), function(i) score_i(cnt_i=cnt.obs[i],
                                                             p.hat=p.mat[i, ]))
  sum(AllScores)
}
#====================================
#====================================
# ARGS:
# ba.obs: numeric vector of BA values
# p.mat: matrix of (predicted) probabilities of dimension=length(ba.obs)*28 
# Output: single numeric (the score)
#======================================
score_BA <- function(ba.obs, p.mat){
  # subfunction to calculate inner summation for fixed i
  score_i <- function(ba_i, p.hat){
    sum(weights_ba*((u_ba <= ba_i) - p.hat)^2)
  }
  AllScores <- sapply(1:length(ba.obs), function(i) score_i(cnt_i=ba.obs[i],
                                                             p.hat=p.mat[i, ]))
  sum(AllScores)
}
#======================================
  
  
  