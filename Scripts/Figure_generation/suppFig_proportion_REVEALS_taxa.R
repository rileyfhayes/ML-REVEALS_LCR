# here's a script to make a figure showing how many taxa per sample have REVEALS parameters available

### ------------------------------------------------------------------------------------------------------ ###
### ----------------------------------------------- CONFIG ----------------------------------------------- ###
### ------------------------------------------------------------------------------------------------------ ###
# call packages
  library(terra)
  library(sp)
  library(tidyterra)
  library(gridExtra)
  library(patchwork)
  library(viridis)
  
  library(extrafont)
  loadfonts(device = 'win')

# Load configuration
  source('./Scripts/00_modernPollen_config.R')  
  source('./Scripts/Functions/utils/plotting/view_cover.R')
  source('./Scripts/Functions/utils/plotting/CV_results_plots.R')
  
# set font and size for plots
  curr_font = 'Arial'
  curr_font_size = 12

# set seed
  set.seed(9006)
  
# map limits, formatted as c(xmin, xmax, ymin, ymax)
  NA_lim = c(-3513000, 3014000, -1656000, 4433000)

# path for inputs
  in_path_pol = './Data/ML_inputs/pollen/'
  in_path_cover = paste0('./Data/ML_inputs/buff ', r, 'm/')
  
# input for political boundaries
  in_path_politic = paste0('./Data/plot_elements/', list.files('./Data/plot_elements/', pattern = 'lat_long'))

# read list of assemblages for which cover data were irrecoverable
  badCover = readRDS(paste0(in_path_cover, list.files(in_path_cover, pattern = 'badCover')))

# read training data
  pol_dat = readRDS(paste0(in_path_pol, list.files(in_path_pol, pattern = 'surfPolData_ML')))
  covr_dat = readRDS(paste0(in_path_cover, list.files(in_path_cover, pattern = paste0(rastr_source, '_coverData')) ))

# remove badCover from pollen data, which should eliminate any difference in dimensions between pollen and cover
  covr_dat = as.data.table(covr_dat)
  pol_dat = right_join(pol_dat, covr_dat[,c('long', 'lat'), with = FALSE], by = c('long', 'lat'))

  pol_dat = right_join(pol_dat, covr_dat[,c('long', 'lat'), with = FALSE], by = c('long', 'lat'))
  
  if(rastr_source == 'Copernicus'){
    covr_dat[,Tree:=NULL]
  }

covr_types = colnames(covr_dat[,!c('long', 'lat'), with = FALSE]) # make an object containing cover types you've retained  

# read in pollen data from lakes & mires, *and* pollen data from big lakes, according to Neotoma lake sizes
    pol_locs_depEnv = readRDS(paste0(in_path_pol, list.files(in_path_pol, pattern = 'surfPolData_depEnvs')))
    pol_locs_depEnv = dplyr::right_join(pol_locs_depEnv, covr_dat[,c('long', 'lat'), with = FALSE], by = c('long', 'lat'))
    
      # drop everything that isn't a lake/mire
        pol_locs_depEnv = pol_locs_depEnv[ pol_locs_depEnv$REVEALS_include == TRUE, ]
        
    lake_area = read.csv('./Data/REVEALS/Neotoma_full_lakeparameters.csv', header = T, check.names = FALSE)
    lake_area = lake_area[,c('siteid', 'Surface area (ha)')]
    colnames(lake_area) = c('siteid', 'lake_area_ha')
        
    pol_locs_NeotomaBigLakes = left_join(pol_locs_depEnv, lake_area, join_by('siteid' == 'siteid'))
    pol_locs_NeotomaBigLakes = pol_locs_NeotomaBigLakes[which(pol_locs_NeotomaBigLakes$lake_area_ha > 48),]
    
    
# taxon-specific REVEALS parameters  
  pol_params = read.csv('./Data/REVEALS/Andria_REVEALS_input_table.csv', header = T, check.names = F)
        
### ------------------------------------------------------------------------------------------------------ ###
### ------------------------------------ CALCULATE REVEALS FRACTION -------------------------------------- ###
### ------------------------------------------------------------------------------------------------------ ###
  boo = rep(NA, nrow(pol_dat))
  
  for(ko in 1:nrow(pol_dat)){
    co = sum( ceiling( round( pol_dat[ko,] %>% select(any_of( pol_params$Whitmore_TaxonLatin )), digits = 8 ) ))
    do = sum( ceiling( round( pol_dat[ko,]  %>% select( !(c('long', 'lat'))), digits = 8 ) ))
    mo = co/do
    boo[ko] = mo
  }
  
### ------------------------------------------------------------------------------------------------------ ###
### ------------------------------------------------ PLOT ------------------------------------------------ ###
### ------------------------------------------------------------------------------------------------------ ###
  # spatial pollen data
  pol_dat_vect = terra::vect(pol_dat, c('long', 'lat'), crs = 'epsg:4326')
  
  pol_dat_vect_proj = sf::st_transform(sf::st_as_sf(pol_dat_vect), 102008)
  pol_dat_vect_proj = terra::vect(pol_dat_vect_proj)
  
  pol_dat_vect_proj$REVEALS_fract = boo
  
  # add polygon with political boundaries
  politic_latlong = readRDS(in_path_politic)
  politic_proj = sf::st_transform(sf::st_as_sf(politic_latlong), 102008)
  politic_proj = terra::vect(politic_proj)  
  
  # create map of pollen buffer areas used to attribute cover
  REVEALS_fractMap = ggplot() +
                      geom_spatvector(data = politic_proj, fill = NA) +
                      geom_spatvector(data = pol_dat_vect_proj, aes(color = REVEALS_fract),
                                      size = 2, alpha = 0.5) +
                      scale_color_viridis_c(option = 'viridis') +
                      xlim(NA_lim[1:2]) +
                      ylim(NA_lim[3:4]) +
                      labs(color = 'Fraction \nof taxa') +
                      theme(text = element_text(family = curr_font, size = curr_font_size))
                      
  print(REVEALS_fractMap )
  
  ggsave(plot = REVEALS_fractMap, width = 8, height = 8, units = 'in', filename = "SuppFig_REVEALS_taxon_fraction.png")
  
  
