# problem: raster operations on SCANFI are slow due to how many layers there are
# solution: let's reduce to ETS + STS BEFORE extracting

# wait, i think you need to do this again
# try summing into ets & sts for each year FIRST, then taking the mean of those
# issue is that max of current ets raster is 148 lol

library(terra)

aggregate_taxa = TRUE
aggregate_cover = FALSE

# get rasters
  SCANFI_dir = './Data/LCR_calibration/SCANFIv2/Data/'
  in_path_SCANFI2015 = paste0(SCANFI_dir, list.files(SCANFI_dir, pattern = '2015'), '/')
  in_path_SCANFI2020 = paste0(SCANFI_dir, list.files(SCANFI_dir, pattern = '2020'), '/')
  
  yrs = c(2015, 2020)
  SCANFI_by_year = c(in_path_SCANFI2015, in_path_SCANFI2020)
  
  taxa = c('balsamFir', 'blackSpruce', 'broadleaf', 'douglasFir', 'jackPine', 'lodgepolePine',
           'otherConiferous', 'ponderosaPine', 'tamarack', 'whiteRedPine')
  
  # aggregate rasters for 2015 and 2020
  # get label definitions
    SCANFI_fcodes = read.csv(paste0('./Data/LCR_calibration/SCANFIv2/', list.files('./Data/LCR_calibration/SCANFIv2/', pattern = '.csv')))
    SCANFI_fcodes$Type = rep(NA, nrow(SCANFI_fcodes))
    SCANFI_fcodes$Type[SCANFI_fcodes$Evergreen_Deciduous == 'Evergreen'] = 'ETS'
    SCANFI_fcodes$Type[SCANFI_fcodes$Evergreen_Deciduous == 'Deciduous'] = 'STS'
    SCANFI_fcodes$Type[SCANFI_fcodes$Evergreen_Deciduous == 'Mix_phenology'] = 'Mix'
  
  # create rasters for each year corresponding to ETS & STS
    for(yr in SCANFI_by_year){
        yr_now = yrs[which(SCANFI_by_year == yr)]
        yr_files = paste0(yr, list.files(yr, pattern = 'sps'))
        
      frst_r = terra::rast(yr_files[grep('.tif$', yr_files)])
      names(frst_r) = taxa
      
      lyr_indx = sapply(SCANFI_fcodes$ForestType, grep, names(frst_r))
      
      ets = subset(frst_r, lyr_indx[SCANFI_fcodes$Type == 'ETS'])
      sts = subset(frst_r, lyr_indx[SCANFI_fcodes$Type == 'STS'])
      
      # get SUM of those rasters and write to disk  
      ets_sum = terra::app(ets, fun = sum, na.rm = TRUE, filename = paste0(SCANFI_dir, 'Aggregated_cover/SCANFIv2_ETS_', yr_now, '.tif'))
      sts_sum = terra::app(sts, fun = sum, na.rm = TRUE, filename = paste0(SCANFI_dir, 'Aggregated_cover/SCANFIv2_STS_', yr_now, '.tif'))
    }
    
# now get mean of those rasters
  ets_r = terra::rast(paste0(SCANFI_dir, 'Aggregated_cover/', list.files(paste0(SCANFI_dir, 'Aggregated_cover/'), pattern = 'ETS')))
  sts_r = terra::rast(paste0(SCANFI_dir, 'Aggregated_cover/', list.files(paste0(SCANFI_dir, 'Aggregated_cover/'), pattern = 'STS'))) 
    
  ets_mean =terra::app(ets_r, fun = mean, na.rm = TRUE, filename = paste0(SCANFI_dir, 'Aggregated_cover/SCANFIv2_ETS_mean.tif'))
  sts_mean = terra::app(sts_r, fun = mean, na.rm = TRUE, filename = paste0(SCANFI_dir, 'Aggregated_cover/SCANFIv2_STS_mean.tif'))
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
# here's the old approach
  library(terra)
  
  aggregate_taxa = TRUE
  aggregate_cover = FALSE
  
  # get rasters
  SCANFI_dir = './Data/LCR_calibration/SCANFIv2/Data/'
  in_path_SCANFI2015 = paste0(SCANFI_dir, list.files(SCANFI_dir, pattern = '2015'), '/')
  in_path_SCANFI2020 = paste0(SCANFI_dir, list.files(SCANFI_dir, pattern = '2020'), '/')
  
# create taxon-specific mean rasters across 2015 and 2020 data
  taxa = c('balsamFir', 'blackSpruce', 'broadleaf', 'douglasFir', 'jackPine', 'lodgepolePine',
           'otherConiferous', 'ponderosaPine', 'tamarack', 'whiteRedPine')
  
  # loop through taxa, getting mean for each and then writing raster to file
  if(aggregate_taxa == TRUE){
    for(tg in taxa){
      tg_2015 = paste0(in_path_SCANFI2015, list.files(in_path_SCANFI2015, pattern = '.tif$'))
      tg_2015 = tg_2015[ grep(tg, tg_2015) ]
        
      tg_2020 = paste0(in_path_SCANFI2020, list.files(in_path_SCANFI2020, pattern = '.tif$'))
      tg_2020 = tg_2020[ grep(tg, tg_2020) ]
      
      tg_rast = terra::rast(c(tg_2015, 
                              tg_2020)) # window necessary?
      
      tg_mean = terra::app(tg_rast, fun = mean, filename = paste0(SCANFI_dir, 'Aggregated_taxa/SCANFIv2_2015-2020_mean_', tg, '.tif'))
    }
  }
  
# aggregate the mean taxon-specific rasters 
  # get label definitions
    SCANFI_fcodes = read.csv(paste0('./Data/LCR_calibration/SCANFIv2/', list.files('./Data/LCR_calibration/SCANFIv2/', pattern = '.csv')))
    SCANFI_fcodes$Type = rep(NA, nrow(SCANFI_fcodes))
    SCANFI_fcodes$Type[SCANFI_fcodes$Evergreen_Deciduous == 'Evergreen'] = 'ETS'
    SCANFI_fcodes$Type[SCANFI_fcodes$Evergreen_Deciduous == 'Deciduous'] = 'STS'
    SCANFI_fcodes$Type[SCANFI_fcodes$Evergreen_Deciduous == 'Mix_phenology'] = 'Mix'

# grab rasters corresponding to ETS & STS
  if(aggregate_cover == TRUE){
    frst_r = terra::rast(paste0(SCANFI_dir, 'Aggregated_taxa/',
                                list.files(paste0(SCANFI_dir, 'Aggregated_taxa/'))))
    names(frst_r) = taxa
  
    lyr_indx = sapply(SCANFI_fcodes$ForestType, grep, names(frst_r))
  
    ets = subset(frst_r, lyr_indx[SCANFI_fcodes$Type == 'ETS'])
    sts = subset(frst_r, lyr_indx[SCANFI_fcodes$Type == 'STS'])
  
  # get SUM of those rasters and write to disk  
    ets_sum = terra::app(ets, fun = sum, filename = paste0(SCANFI_dir, 'Aggregated_cover/SCANFIv2_ETS_sum.tif'))
    sts_sum = terra::app(sts, fun = sum, filename = paste0(SCANFI_dir, 'Aggregated_cover/SCANFIv2_STS_sum.tif'))
  
    #writeRaster(sts_sum, paste0(SCANFI_dir, 'Aggregated_cover/SCANFIv2_ETS_sum.tif'))
    #writeRaster(ets_sum, paste0(SCANFI_dir, 'Aggregated_cover/SCANFIv2_STS_sum.tif'))
  }
  