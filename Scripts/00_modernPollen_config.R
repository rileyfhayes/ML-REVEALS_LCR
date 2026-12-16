# purpose of this script is to set parameters for preparation of modern pollen & land cover data for ML

### ------------------------------------------------- CONFIG ------------------------------------------------- ###
# call packages
  library(neotoma2)
  library(hdf5r)
  
  library(geojsonsf)
  library(sf)
  library(terra) 
  library(exactextractr)
  
  library(data.table)
  library(dplyr)
  library(tibble)

  library(doParallel)
  library(foreach)
  
  library(ggplot2)
  library(tidyterra)

# source functions
  #source('./Scripts/Functions/efficentExtract_forestComp.R')
  source('./Scripts/Functions/extract_allComp.R')
  #source('./Scripts/Functions/extract_allComp_MOD44B.R')
  
  source('./Scripts/Functions/extractForest_Ensemble.R')
  source('./Scripts/Functions/extractForest_SCANFI.R')
  source('./Scripts/Functions/extractForest_TreeMap.R')
  source('./Scripts/Functions/extractForest_AK.R')

# set script parameters
# desired data type
  dataset_type = 'pollen surface sample'

# the radius of the circular buffer area around pollen assemblages, in METERS
  r = 57000

# the raster data to reference for land cover
  rastr_source = 'Copernicus'
    
  forst_source = 'ensemble'
  
# draw a manual polygon to gather assemblage data from region of interest?
  manual_poly = TRUE

# download new data?
  new_dl = FALSE

# crop rasters to a non-global domain of interest?
  crop_rast = TRUE
  
# plot surface pollen?
  plot_surfacePol = FALSE

# recalculate cover?
  cover_cal = TRUE

# desired ecological groups
  eco_grps = c('TRSH', 'UPHE', 'SUCC', 'UPBR', 'VACR')

# minimum number of counted pollen grains
  min_grain = 0

# drop nuisance cover classes (i.e. those we do not care about reconstructing)?
  drop_nuisance_cover = T
  
# set a batch size for memory-intensive spatial operations performed on pollen assemblages during cover calculations 
  chunk_size = 50
  
# spatial bounds of manually-drawn polygon
  long_min = -180
  long_max = -45
  lat_min = 24
  lat_max = 90
  
# directory for GEOJSON files defining non-manual area of interest
  geojson_in = './Data/Surface_pollen/geojson/'
  
# input for North American political boundaries
  in_path_politic = paste0('./Data/plot_elements/', list.files('./Data/plot_elements/', pattern = 'lat_long'))    
  
# directory for land cover rasters
  if(rastr_source == 'Copernicus'){
    #fract_spatial_dir = './Data/LCR_calibration/Copernicus Global Dynamic Land Cover/v3_2019/Fractional/'
    fract_spatial_dir = './Data/LCR_calibration/Copernicus Global Dynamic Land Cover/Aggregated/Fractional/'
    filFormat = 'tif' # Copernicus data stored as GEOtiffs
  }
  
  if(rastr_source == 'MCD12C1'){
    fract_spatial_dir = './Data/LCR_calibration/MODIS/MCD12C1/'
    
    filFormat = 'hdf' # MCD12C1 data stored as hdf5s
  }
  
  if(rastr_source == 'MOD44B'){
    fract_spatial_dir = './Data/LCR_calibration/MODIS/MOD44B/2019/'
    
    filFormat = 'tif' # MOD44B data stored as GEOtiffs
  }
  
# directory for forest type rasters
  if(forst_source == 'Copernicus'){
    discr_spatial_dir = './Data/LCR_calibration/Copernicus Global Dynamic Land Cover/v3_2019/Discrete/' # note that this is not aggregated, but tbf this doesn't get used anymore
  }
  
  if(forst_source == 'ensemble'){
    SCANFI_dir = './Data/LCR_calibration/SCANFIv2/Data/Aggregated_cover/'
    in_path_SCANFI = paste0(SCANFI_dir, list.files(SCANFI_dir, pattern = '.tif$'))
                            
    SCANFItaxa_dir = './Data/LCR_calibration/SCANFIv2/Data/2020/' # just use 2020, as taxa are assigned to cover category BEFORE averaging across years
    in_path_SCANFItaxa = paste0(SCANFItaxa_dir, list.files(SCANFItaxa_dir, pattern = '.tif$'))
    
    AK_dir = './Data/LCR_calibration/US FIA Forest Atlas/'
    in_path_AK = paste0(AK_dir, list.files(AK_dir, pattern = '.tif$'))
    
    US_dir = './Data/LCR_calibration/TreeMap/2022/Data/'
    in_path_US = paste0(US_dir, list.files(US_dir, pattern = '.tif$'))
  }
  
# cover types corresponding to rasters
  if(rastr_source == 'Copernicus'){
    cover_types = c('Tree', 'Shrub', 'Grass', 'MossLichen', 'Bare')
    nuisance_cover = c('Snow', 'BuiltUp', 'Crops', 'PermanentWater')
  }
  
  if(rastr_source == 'MCD12C1'){
    cover_types = c('PermanentWater', 'Grass', 'Shrub', 'Crop', 'Savanna', 'EBF', 'DBF', 'ENF', 'DNF', 'Bare', 'BuiltUp')
  }
  
  if(rastr_source == 'MOD44B'){
    cover_types = c('NonTree_Veg', 'NonVeg', 'Tree_Cover')
  }
  
# forest types 
  if(forst_source == 'Copernicus'){
    nuisance_forest = c('Unk')
  }
  
  if(forst_source == 'ensemble'){
    nuisance_forest = 999 # is this necessary? Should only affect TreeMap, I think
    
    # SCANFI
      SCANFI_fcodes = read.csv(paste0('./Data/LCR_calibration/SCANFIv2/', list.files('./Data/LCR_calibration/SCANFIv2/', pattern = '.csv')))
      SCANFI_fcodes$Type = rep(NA, nrow(SCANFI_fcodes))
      SCANFI_fcodes$Type[SCANFI_fcodes$Evergreen_Deciduous == 'Evergreen'] = 'ETS'
      SCANFI_fcodes$Type[SCANFI_fcodes$Evergreen_Deciduous == 'Deciduous'] = 'STS'
      SCANFI_fcodes$Type[SCANFI_fcodes$Evergreen_Deciduous == 'Mix_phenology'] = 'Mix'
    
    # TreeMap
      TreeMap_fcodes = read.csv('./Data/Harmonization/FIA_ForestTypeCode_breakdown.csv')
      TreeMap_fcodes$Type = rep(NA, nrow(TreeMap_fcodes))
      TreeMap_fcodes$Type[TreeMap_fcodes$Evergreen_Deciduous == 'Evergreen'] = 'ETS'
      TreeMap_fcodes$Type[TreeMap_fcodes$Evergreen_Deciduous == 'Deciduous'] = 'STS'
      TreeMap_fcodes$Type[TreeMap_fcodes$Evergreen_Deciduous == 'Mix_phenology'] = 'Mix'
    
    # Alaska 
      AK_fcodes = TreeMap_fcodes %>% 
        group_by(ForestTypeCode_Group, ForestType_Group, Type) %>%
        summarise(n = length((Type)), .groups = 'drop_last')
      
      AK_fcodes = AK_fcodes %>%
        group_by(ForestTypeCode_Group) %>%
        slice(which.max(n)) %>%
        arrange(ForestTypeCode_Group, ForestType_Group, Type)
  }

# path for outputs from this script
  out_path_pol = './Data/ML_inputs/pollen/'
  out_path_cover = paste0('./Data/ML_inputs/buff ', r, 'm/')