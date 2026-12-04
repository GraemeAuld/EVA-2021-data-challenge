# this script is sourced in load_data.R in order to define a region index variable 

inCell <- function(lon, lat, coords){
    dists <- apply(coords, 1, function(x) sqrt((x[1]-lon)^2 + (x[2]-lat)^2))
    which(dists==min(dists))
}


which.region.index <- function(lon, lat, mat.lon.lat.intervals){
    res <- which((mat.lon.lat.intervals[,1] <= lon) &
        (mat.lon.lat.intervals[,2] >= lon) &
        (mat.lon.lat.intervals[,3] <= lat) &
        (mat.lon.lat.intervals[,4] >= lat))[1]
    res
}
