# this script contains code for model fitting. 
# main package for fitting is mgcv
# we fit models separately on 9 subregions
# we use the dataframe df produces in load_data.R script which calculates some extra variables

library(mgcv) 
library(tidyverse)
library(raster)
library(countreg)

load("data_train.RData") 
load("df.RData") # load df data frame as created in load_data.R script 

# split data in to 9 subregions as defined by region.index variable
data_list <- lapply(1:9, function(i) df %>% filter(region.index==i))

data_CNT_list <- lapply(1:9, function(i) data_list[[i]] %>% filter(!is.na(CNT)))

data_BA_missing_list <- lapply(1:9, function(i) data_list[[i]] %>% filter(is.na(BA))) 
# we need estimated zero probabilities for these elements

rm(data_list) 
#===============================================================================
#===============================================================================
#===============================================================================
# fit CNT models to data_CNT on 9 subregions
# fit a Poisson hurdle model for each subregion

mod.fits.CNT <- lapply(1:9, function(i) mgcv::gam(list(CNT ~ lc11 +lc16+ lc18 + s(clim3) + s(clim4) + s(RH) + ti(clim4,RH) + s(clim5) + 
                                                         s(clim9) + s(clim10) + s(clim9.lead) + s(clim10.lag) + 
                                                         s(month, bs="re") + s(cell_ID, bs="re") + offset(log(area*no_of_days)),
                                                       ~ lc7+ lc11 + lc16 + lc15 +lc17 + lc18 + s(clim3) + s(clim4) + s(clim5)  + 
                                                         s(clim9) + s(clim10) + s(RH) + altiMean),
                                                  data = data_CNT_list[[i]],
                                                  family=ziplss())) 
#===============================================================================
id.cnt <- data_CNT_missing$region.index # get region.index for each missing observation

CNT_pred <- lapply(1:length(id.cnt), function(i) predict(mod.fits.CNT[[id.cnt[i]]],
                                                                newdata=data_CNT_missing[i, ,drop=FALSE],
                                                                type="link"))
#===============================================================================
# each element of above list is a data frame with 2 columns... first is predicted value of untruncated Poisson part
# on log scale, second is probability of presence (i.e non-zero) on complementary log-log scale
#===============================================================================
p0.list <- lapply(1:length(id.cnt), function(i) CNT_pred[[i]][ , 2])
ilink <- binomial(link = "cloglog")$linkinv
p0.list <- lapply(p0.list, function(i) ilink(i))
p0 <- unlist(p0.list)  # probability of presence
p0 <- 1 - p0  # probability of zero 
p0 <- pmin(1, p0)
cond.mean.list <- lapply(1:length(id.cnt), function(i) CNT_pred[[i]][ , 1])
cond.mean.list <- lapply(cond.mean.list, function(i) exp(i)) # mean of (untruncated) Poisson part i.e. lambda
cond.mean <- unlist(cond.mean.list)
# get prediction matrix for CNT
prediction_cnt_final <- matrix(nrow = nrow(data_CNT_missing), ncol = length(u_cnt))
for(k in 1:length(u_cnt)){
  prediction_cnt_final[ ,k] = p0 + (1-p0)*pztpois(q = u_cnt[k], lambda = cond.mean)
}
#===============================================================================
#===============================================================================
#===============================================================================
# Now, for each missing BA observation, get probability of zero from CNT models
p0_ba_list <- lapply(1:9, function(i) predict(mod.fits.CNT[[i]], 
                                              newdata=data_BA_missing_list[[i]],
                                              type="link"))
p0_ba_list <- lapply(1:9,function(i) p0_ba_list[[i]][ ,2]) 
ilink <- binomial(link = "cloglog")$linkinv
p0_ba_list <- lapply(p0_ba_list, function(i) 1 - ilink(i))
#===============================================================================
#===============================================================================
#===============================================================================
# for BA models we fit log-normal models using GMRF spatial smooth from mgcv package... 
# we need to set up neighbourhood information for each region
# we use the raster package for this
#===============================================================================
# need a function that will take the df data frame and subset according region.index;
# it should return a list with two elements:
# 1.) the subregional data frame with an extra column, ras_cell (a factor), and 2.) a neighbourhood list for use with mrf basis
# Inputs are a dataframe (data = df) and k = the region index
#================================
#================================
#================================
region.df <- function(data, k){
  # work only with region.index k
  data <- data %>% filter(region.index==k)
  
  # for the purpose of setting up the mrf basis extract a layer with full data coverage; April 1993 has no data masked
  
  data_layer <- data %>% filter(month_year=="Apr1993")
  
  # convert to  a raster layer with cell_ID value stored in raster cell
  data_ras <- rasterFromXYZ(data_layer[ ,c("lon", "lat", "cell_ID")], res=c(NA,NA), crs="+proj=longlat +datum=WGS84")
  
  # get cells that have data i.e. land cells
  CellsWithData <- Which(!is.na(data_ras), cells=TRUE)
  
  # For each raster cell in CellsWithData, get their neighbours; use adjacent function from raster package
  GetNbrs <- lapply(CellsWithData,
                    function(i) adjacent(data_ras, 
                                         cells=i, directions=4, pairs=FALSE, 
                                         target=CellsWithData)) 
  #===================================================================
  # For purpose of using mrf basis we need to replace the actual cell values of neighbours
  # by their corresponding level/index in CellsWithData 
  #=============================================================================
  # function to take the cells of neighbours and return their index in the CellsWithData/CellsRef vector; 
  # Input: NbrsList: a single list/vector, 
  #        CellsRef: and numeric vector of reference cells (= CellsWithData)
  GetNbrsIndex <- function(NbrsList, CellsRef){
    NbrsIndex <- sapply(1:length(NbrsList),
                        function(i) which(CellsRef==NbrsList[[i]])) 
    NbrsIndex
  }
  #=============================================================================
  # get neighbours list 
  FullNbrsList <- lapply(GetNbrs, function(i) GetNbrsIndex(i, CellsRef=CellsWithData)) 
  nb <- FullNbrsList  # this is passed to mgcv when using bs="mrf"
  names(nb) <- as.factor(CellsWithData) 
  
  # we need to add an extra column, ras_cell, to data frame with the raster cell value corresponding to cell_ID 
  x <- data$cell_ID
  cell_ID_numeric <- as.numeric(levels(x))[x]
  ras_cell <- sapply(cell_ID_numeric, function(i) Which(data_ras==i, cells=TRUE))  
  data$ras_cell <- as.factor(ras_cell)
  data <- as.data.frame(data)
  return(list(data=data, nb=nb))
}
#===============================================================================
#===============================================================================
#===============================================================================
#===============================================================================
#===============================================================================
# now get the 9 regional df's and neighbourhood lists
# we should input the full original data frame as the rows that require predictions need a ras_cell
regional.dfs.nb <- lapply(1:9, function(i) region.df(data=df, k=i))
# save(regional.dfs.nb, file="regional.dfs.nb.RData")
regional.dfs <- lapply(1:9, function(i) regional.dfs.nb[[i]][[1]]) # regional dataframes
nb.list <- lapply(1:9, function(i) regional.dfs.nb[[i]][[2]]) # regional neighbourhood lists
#===============================================================================
# function to fit BA model (to a subregion) 
# ARGS: 
# BA_train: dataframe with no missing BA. Used to fit log-normal model 
# BA_missing: data frame with missing BA values for a given subregion
# nb.list: neighbourhood list information as required for using mrf smooth
# p0_ba: vector of predicted zero probabilities (extracted from p0_ba_list)
# rank.mean: rank of mean mrf component used for tensor product with months
# rank.sd: rank of mrf for std.dev part
# k: positive integer, refers to subregion we are working with - is used to generate the file name for saving out data
# Output/Value:
# a prediction matrix for missing BA observation and a key (used to rearrange all subregional matrices in correct order)
#===============================================================================
BA_pred <- function(BA_train, BA_missing, nb.list, p0_ba, rank.mean, rank.sd, k){
  BA_train <- BA_train %>% filter(BA > 0)
  
  ctrl <- gam.control(nthreads = 5) 
  
  mod.fits.BA_mrf2 <-  mgcv::gam(formula=list(log(BA) ~ lc12+lc16+lc17+ lc18 + s(clim4,bs="ts") + s(clim5,bs="ts") +
                                                s(clim6,bs="ts") + s(clim7.lead,bs="ts")+ s(clim9,bs="ts") + s(clim10.lag,bs="ts") +
                                                te(clim4,RH,bs="ts") + s(RH,bs="ts") + s(altiMean,bs="ts") + s(month, bs="re") + 
                                                s(WS,bs="ts") + s(Wdir,bs="cc") + 
                                                s(ras_cell, bs="mrf",  xt=list(nb=nb.list)) + 
                                                te(ras_cell, month, k=c(rank.mean, 7), bs=c("mrf", "re"), xt=list(nb=nb.list)), 
                                              ~ s(ras_cell, bs="mrf",k=rank.sd, xt=list(nb=nb.list))),
                                 data = BA_train,
                                 drop.unused.levels=FALSE,
                                 control = ctrl,
                                 family=gaulss()) 
  
  # now get predicted means for missing BA values (we already have predicted zero probabilities)
  # predicted mean and reciprocal std.dev.for mrf2 model
  BA_pred <- predict(mod.fits.BA_mrf2, 
                     BA_missing,
                     type="response")
  BA_pred_log_mrf2 <- BA_pred[ ,1] # predicted means of log BA, BA > 0
  BA_sd_log_mrf2   <- BA_pred[ ,2] # reciprocal std.deviations... 
  BA_sd_log_mrf2 <- 1 / BA_sd_log_mrf2 
  
  prediction_ba_mrf2 <- matrix(nrow = nrow(BA_missing), ncol = length(u_ba))
  
  for(j in 1:length(u_ba)){
    prediction_ba_mrf2[,j] = p0_ba + (1 - p0_ba)*pnorm(log(u_ba[j]),
                                                       mean = BA_pred_log_mrf2, 
                                                       sd = BA_sd_log_mrf2)  
  }
  # get key for missing BA observation will use this later to recompile all prediction matrices in correct order
  key <- BA_missing$key
  BApreds_and_key <- list(prediction_ba_mrf2, key)
  names(BApreds_and_key) <- c(paste0("prediction_ba_region", k),
                              paste0("ba_key_region", k))
  filename <- paste0("BApreds_and_key_region", k, ".RData")
  save(BApreds_and_key, file=filename)
}
#===============================================================================
# we vary the rank of the mrfs in each subregion according to the size of the region~
rank.mean.vec <- c(270, 400, 400, 400, 300, 300, 400, 400, 250)
rank.sd.vec   <- c(150, 225, 225, 225, 170, 170, 225, 225, 150) 


data_BA_list <- lapply(1:9, function(i) regional.dfs.nb[[i]][[1]])
data_BA_missing <- lapply(1:9, function(i) data_BA_list[[i]] %>% filter(is.na(BA)))
data_BA_train   <- lapply(1:9, function(i) data_BA_list[[i]] %>% filter(!is.na(BA)))
regional.nb.lists <- lapply(1:9, function(i) regional.dfs.nb[[i]][[2]])

BA_preds <- lapply(1:9, function(i) BA_pred(BA_train=data_BA_train[[i]], 
                                       BA_missing=data_BA_missing[[i]], 
                                       nb.list=regional.nb.lists[[i]], 
                                       p0_ba=p0_ba_list[[i]], 
                                       rank.mean=rank.mean.vec[i], 
                                       rank.sd=rank.sd.vec[i], 
                                       k=i))
#===============================================================================
# gather all subregional BA prediction matrices in to a single matrix
prediction_ba <- rbind(BA_preds[[1]][[1]], BA_preds[[2]][[1]], BA_preds[[3]][[1]],
                       BA_preds[[4]][[1]], BA_preds[[5]][[1]], BA_preds[[6]][[1]],
                       BA_preds[[7]][[1]], BA_preds[[8]][[1]], BA_preds[[9]][[1]])

# get the key for rearranging prediction_ba in correct order
ba_key <- c(BA_preds[[1]][[2]], BA_preds[[2]][[2]], BA_preds[[3]][[2]],
            BA_preds[[4]][[2]], BA_preds[[5]][[2]], BA_preds[[6]][[2]],
            BA_preds[[7]][[2]], BA_preds[[8]][[2]], BA_preds[[9]][[2]])

ba_key_rank <- rank(ba_key) # 
prediction_ba[ba_key_rank, ] <- prediction_ba # now in correct order

# make some corrections to prediction matrices

# the missing CNT values that we need to predict exceedance probabilities for
data_CNT_missing <- data_train_DF %>% filter(is.na(CNT)) 
# from the data_CNT_missing dataframe find the rows where BA is 0 since in this case
# we know that CNT=0 also so that Prob(CNT <= u) = 1 for each u in U_CNT.
Area0 <- which(data_CNT_missing$BA==0)
prediction_cnt[Area0, ] <- 1 # set probability to 1 in such cases
save(prediction_cnt, file="prediction_cnt.RData")

BA_missing <- data_train_DF %>% filter(is.na(BA))
Count0 <- which(BA_missing$CNT==0)
prediction_ba[Count0, ] <- 1 
save(prediction_ba, file="prediction_ba.RData")






