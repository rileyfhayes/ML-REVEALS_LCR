# here's a script to generate grids for spatial aggregation that can be saved to file,
# rather than repetitively constructed in multiple scripts

library(raster)
library(terra)
library(data.table)

source('./Scripts/00_modernPollen_config.R')  
source('./Scripts/Functions/utils/make_grid.R') # Andria's grid-making function

# path for inputs
  in_path_pol = './Data/ML_inputs/pollen/'
#in_path_cover = paste0('./Data/ML_inputs/adaptive buff/') # try out buff dependent upon depositional environment
  in_path_cover = paste0('./Data/ML_inputs/buff ', r, 'm/')

# read list of assemblages for which cover data were irrecoverable
  badCover = readRDS(paste0(in_path_cover, list.files(in_path_cover, pattern = 'badCover')))
  
# read training data
  pol_dat = readRDS(paste0(in_path_pol, list.files(in_path_pol, pattern = 'surfPolData_ML')))
  covr_dat = readRDS(paste0(in_path_cover, list.files(in_path_cover, pattern = paste0(rastr_source, '_coverData')) ))
  covr_dat = as.data.table(covr_dat)

# remove badCover from pollen data, which should eliminate any difference in dimensions between pollen and cover
  pol_dat = right_join(pol_dat, covr_dat[,c('long', 'lat'), with = FALSE], by = c('long', 'lat'))

# hmm, currently there's some stuff at 10 km buffer with NaN cover. Need to make sure that doesn't make it through in future
  moreBadCover = which(is.na(rowSums(covr_dat > 1)) == TRUE)

  if(length(moreBadCover) >0 ){
    pol_dat = pol_dat[-moreBadCover,]
    covr_dat = covr_dat[-moreBadCover,]
  }
  
  if(rastr_source == 'Copernicus'){
    covr_dat[,Tree:=NULL]
  }

  covr_types = colnames(covr_dat[,!c('long', 'lat'), with = FALSE]) # make an object containing cover types you've retained  

# drop regions beyond realm of interest  
# drop Hawaii
  Hawaii_pol = pol_dat[pol_dat$lat < 30 &
                       pol_dat$long < -150,]

  pol_dat = dplyr::anti_join(pol_dat, Hawaii_pol, by = c('long', 'lat'))
  covr_dat = dplyr::anti_join(covr_dat, Hawaii_pol, by = c('long', 'lat'))

# drop Mexico
  Mexico_pol = pol_dat[pol_dat$lat < 24,]
  
  # oops, left in some stuff at ~30 N in northwestern Mexico. Removing that now...
  NW_Mexico_pol = pol_dat[pol_dat$lat < 32 &
                            pol_dat$long < -108,]
  
  Mexico_pol = rbind(Mexico_pol, NW_Mexico_pol)
  
  pol_dat = dplyr::anti_join(pol_dat, Mexico_pol, by = c('long', 'lat'))
  covr_dat = dplyr::anti_join(covr_dat, Mexico_pol, by = c('long', 'lat'))

# create spatial objects and project
# convert data to spatial object
  pol_dat_vect = terra::vect(pol_dat, c('long', 'lat'), crs = 'epsg:4326')

# project the data
  pol_dat_vect_proj = sf::st_transform(sf::st_as_sf(pol_dat_vect), 102008)
  pol_dat_vect_proj = terra::vect(pol_dat_vect_proj)

# make the grids  
# here's grid NA in lat-long projection at 1x1 resolution
  grid_NA = make_grid(pol_dat, 
                      coord_fun = ~ long + lat, 
                      projection = 'epsg:4326', 
                      resolution = 1)
  
# here's grid NA in epsg:102008 at 100 km resolution
    pol_dat_proj_coords = as.data.frame(terra::crds(pol_dat_vect_proj))
    
    # note: this function ASSUMES data passed are already in projection epsg:102008
    grid_NA_proj = make_grid_equalArea(pol_dat_proj_coords, 
                                       coord_fun = ~ x + y, 
                                       resolution = 100000)
# save grids
  saveRDS(grid_NA, paste0('./Data/aggregation_grid/grid_NA_epsg4326_1degree.rds'))
  saveRDS(grid_NA_proj, paste0('./Data/aggregation_grid/grid_NA_epsg102008_100km.rds'))

  
