# This script creates a new data frame from data_train_DF by calculating some new variables such as realtive humidity that
# can be calculated from variables already present in data_train_DF
# we also give each unique combination of lat/lon a cell ID (a factor variable) for use with random effects

library(tidyverse)
load("data_train.RData")
source("utils.R") # used to define a region index variable
## data_train_DF
## -------------
df <- data_train_DF %>% mutate(key=1:nrow(data_train_DF)) %>% group_by(lon, lat) %>% nest()
## sort by latitude
## df <- data_train_DF %>% arrange(lat) %>% group_by(lon, lat) %>% nest()
df.id <- data.frame(cell_ID=1:nrow(df))
df    <- bind_cols(df, df.id) %>% unnest(data) %>% arrange(cell_ID) %>%
    mutate(
        date       = as.Date(paste0(year, paste0(0,month), "01" ),  "%Y%m%d"),
        RH         = exp(17.502*(clim3 - 273.16)/(clim3 - 32.19)) / exp(17.502*(clim4 - 273.16)/(clim4 - 32.19)),
        WS         = sqrt(clim1^2 + clim2^2),
        Wdir       = atan2(clim1/WS, clim2/WS),
        month      = month.abb[month],
        gntr       = clim6-clim7,
        month_year = paste0(month, year),
        month_cell_ID = paste0(month, cell_ID),
        year_cell_ID = paste0(year, cell_ID),
        year_month_cell_ID = paste0(year, month, cell_ID))  %>% ungroup %>%
    arrange(date) %>% group_by(cell_ID) %>% nest() %>%
    mutate(data=map(data, function(x) {
        x.nest <- x %>% group_by(year) %>% nest %>%
            mutate(data=map(data, function(y){
                ## -------------------                
                ## **Lags and Leads**
                ## -------------------
                ## A problem here is the missing of lag 1 and lag nrow(y)
                ## values for all March and September months recorded respectively.
                ## Approach below
                ## imputes by respective months' values                
                y <- y %>% mutate(clim10.lag = dplyr::lag(clim10),
                                  clim5.lead = dplyr::lead(clim5),
                                  clim7.lead = dplyr::lead(clim7),
                                  clim9.lead = dplyr::lead(clim9))
                y$clim10.lag[1]       <- y$clim10[1]
                y$clim5.lead[nrow(y)] <- y$clim5[nrow(y)]
                y$clim7.lead[nrow(y)] <- y$clim7[nrow(y)]
                y$clim9.lead[nrow(y)] <- y$clim9[nrow(y)]
                y
            }))
        x <- x.nest %>% unnest(data)
        x
    })) %>% unnest(data)


df <- df %>% mutate(month.copy1 = month)

df$cell_ID <- as.factor(df$cell_ID)
df$year <- as.factor(df$year )
df$month <- as.factor(df$month)
df$month_cell_ID <- as.factor(df$month_cell_ID)
df$month_year <- as.factor(df$month_year)
df$year_month_cell_ID <- as.factor(df$year_month_cell_ID)
df$year_cell_ID <- as.factor(df$year_cell_ID)
df$year_month_cell_ID <- as.factor(df$year_month_cell_ID)

coords <- df %>% ungroup %>% dplyr::select(lon, lat) %>% unique %>% as.matrix
## ---------------------------------------------------
## split domain in regions
## ---------------------------------------------------
J <- 4
qlon <- unname(quantile(coords[,1], seq(0,1,len=J)))
qlat <- unname(quantile(coords[,2], seq(0,1,len=J)))
mat.lon <- do.call(rbind, replicate(length(qlon)-1, cbind(lag(qlon), qlon)[-1,], simplify=FALSE))
mat.lat <- do.call(rbind, replicate(length(qlat)-1, cbind(lag(qlat), qlat)[-1,], simplify=FALSE))
## store intervals in matrix. col1 and col2 are lon.low and lon.high,
## col3 and col4 are lat.low and lat high for an box (row of matrix)
mat.lon.lat.intervals <- as.matrix(data.frame(lon.low = mat.lon[,1], lon.high = mat.lon[,2]) %>%
                                   arrange(lon.low) %>%
                                   mutate(lat.low=mat.lat[,1], lat.high=mat.lat[,2],
                                          region.index = 1:((length(qlon)-1)*(length(qlat)-1))))
df$region.index <- unlist(lapply(1:nrow(df), function(k) which.region.index(df$lon[k],df$lat[k],mat.lon.lat.intervals=mat.lon.lat.intervals)))
