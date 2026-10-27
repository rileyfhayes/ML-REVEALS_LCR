# purpose of this script: take an average of 2015-2019 Copernicus cover, rather than just picking one

library(terra)

# get rasters
  Cop_dir = './Data/LCR_calibration/Copernicus Global Dynamic Land Cover/'
    in_path_Cop2015 = paste0(Cop_dir, list.files(Cop_dir, pattern = 'v3_2015'), '/Fractional/')
    in_path_Cop2016 = paste0(Cop_dir, list.files(Cop_dir, pattern = 'v3_2016'), '/Fractional/')
    in_path_Cop2017 = paste0(Cop_dir, list.files(Cop_dir, pattern = 'v3_2017'), '/Fractional/')
    in_path_Cop2018 = paste0(Cop_dir, list.files(Cop_dir, pattern = 'v3_2018'), '/Fractional/')
    in_path_Cop2019 = paste0(Cop_dir, list.files(Cop_dir, pattern = 'v3_2019'), '/Fractional/')
    
# set target cover type
  cvrs = c('Bare', 'Grass', 'MossLichen', 'Shrub', 'Tree')
    
# loop through cover types, getting mean for each and then writing raster to file
  for(tg in cvrs){
    tg_2015 = paste0(in_path_Cop2015, list.files(in_path_Cop2015, pattern = tg))
    tg_2016 = paste0(in_path_Cop2016, list.files(in_path_Cop2016, pattern = tg))
    tg_2017 = paste0(in_path_Cop2017, list.files(in_path_Cop2017, pattern = tg))
    tg_2018 = paste0(in_path_Cop2018, list.files(in_path_Cop2018, pattern = tg))
    tg_2019 = paste0(in_path_Cop2019, list.files(in_path_Cop2019, pattern = tg))
    
    tg_rast = terra::rast(c(tg_2015, 
                            tg_2016,
                            tg_2017,
                            tg_2018,
                            tg_2019),
                          win = c(-180, -45, 20, 85)) # no need to do entire globe
  
    tg_mean = terra::app(tg_rast, fun = mean, na.rm = TRUE, filename = paste0(Cop_dir, 'Aggregated/Copernicus_2015-2019_mean_', tg, '.tif'))
  }