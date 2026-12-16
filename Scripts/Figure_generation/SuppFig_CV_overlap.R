# here's a script to visualize CV procedure
# three panels: (A) the CV grid, (B) overlap between train/valid in one CV fold, (C) overlap removal

### ------------------------------------------------------------------------------------------------------ ###
### ----------------------------------------------- CONFIG ----------------------------------------------- ###
### ------------------------------------------------------------------------------------------------------ ###
# call packages
  library(xgboost)
  library(iml)
  
  library(terra)
  library(blockCV)
  library(sp)
  
  library(tidyterra)
  library(gridExtra)
  
  library(patchwork)
  library(extrafont)
  loadfonts(device = 'win')

# Load configuration
  source('./Scripts/00_modernPollen_config.R')  
  source('./Scripts/Functions/utils/make_grid.R') # Andria's grid-making function
  source('./Scripts/Functions/utils/plotting/CV_results_plots.R')
  source('./Scripts/Functions/utils/plotting/SHAP_plots.R')

# set font and size for plots
  curr_font = 'Arial'
  curr_font_size = 20
  
# map limits, formatted as c(xmin, xmax, ymin, ymax)
  NA_lim = c(-3513000, 3014000, -1656000, 4433000)
  
# set seed
  set.seed(9006)
  
 # input for political boundaries
  in_path_politic = paste0('./Data/plot_elements/', list.files('./Data/plot_elements/', pattern = 'lat_long'))  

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
  
  pol_dat = right_join(pol_dat, covr_dat[,c('long', 'lat'), with = FALSE], by = c('long', 'lat'))

  if(rastr_source == 'Copernicus'){
    covr_dat[,Tree:=NULL]
  }

# create spatial objects and project
# convert data to spatial object
  pol_dat_vect = terra::vect(pol_dat, c('long', 'lat'), crs = 'epsg:4326')

# project the data
  # hmm, terra::project still throwing errors on home network
  pol_dat_vect_proj = terra::project(pol_dat_vect, 'epsg:102008')
  pol_dat_vect_proj = sf::st_transform(sf::st_as_sf(pol_dat_vect), 102008)
  pol_dat_vect_proj = terra::vect(pol_dat_vect_proj)
  
# add polygon with political boundaries
  politic_latlong = readRDS(in_path_politic)
  politic_proj = sf::st_transform(sf::st_as_sf(politic_latlong), 102008)
  politic_proj = terra::vect(politic_proj) 
          
# plot the folds used for CV
  cv_folds = readRDS(paste0('./Data/ML_outputs/', list.files('./Data/ML_outputs/', pattern = 'CV_folds')) )
  cv_folds_plot = cv_plot(cv_folds)
  
  add_dots = TRUE
  
  
  cv_folds_plot = cv_folds_plot + 
                  #geom_spatvector(data = pol_dat_vect_proj, color = 'grey70') +
                  xlim(NA_lim[1:2]) +
                  ylim(NA_lim[3:4]) +
                  geom_spatvector(data = politic_proj, fill = NA) +
                  theme(panel.background = element_rect(fill = 'grey92', color = 'white'),
                        panel.grid.major = element_line(color = 'white'),
                        panel.grid.minor = element_line(color = 'white'),
                        text = element_text(size = curr_font_size, family = curr_font),
                        axis.ticks.y = element_line(),
                        axis.ticks.x = element_blank(),
                        #axis.ticks.x = element_line(),
                        axis.text.x = element_blank()
                        )
  
  if(add_dots == TRUE){
    cv_folds_plot = cv_folds_plot +
                    geom_spatvector(data = pol_dat_vect_proj, color = 'grey70', size = 0.5)
    
    cv_folds_plot$layers = list(cv_folds_plot$layers[[3]],
                                cv_folds_plot$layers[[4]],
                                cv_folds_plot$layers[[1]],
                                cv_folds_plot$layers[[2]])
  } else {
    cv_folds_plot$layers = list(cv_folds_plot$layers[[3]],
                                cv_folds_plot$layers[[1]],
                                cv_folds_plot$layers[[2]])
  }
  

# read drop maps saved during CV
  CV_drops = readRDS(paste0('./Data/ML_outputs/', list.files('./Data/ML_outputs/', pattern = 'CV_dropMap')))
  
  dropPlot = CV_drops[[6]]
  
  dropPlot_out = dropPlot +
                  geom_spatvector(data = politic_proj, fill = NA) +
                  xlim(NA_lim[1:2]) +
                  ylim(NA_lim[3:4])  +
                  theme(panel.background = element_rect(fill = 'grey92', color = 'white'),
                        panel.grid.major = element_line(color = 'white'),
                        panel.grid.minor = element_line(color = 'white'),
                        text = element_text(size = curr_font_size, family = curr_font),
                        axis.ticks.y = element_line(),
                        #axis.ticks.y = element_blank(),
                        #axis.text.y = element_blank(),
                        axis.ticks.x = element_line(),
                        plot.title = element_blank(),
                        plot.subtitle = element_blank())
  
      dropPlot_out$layers[[4]]$aes_params$size = 0.5
      dropPlot_out$layers[[5]]$aes_params$size = 0.5
  
      dropPlot_out$layers = list(dropPlot_out$layers[[6]],
                                 dropPlot_out$layers[[1]],
                                 dropPlot_out$layers[[2]],
                                 dropPlot_out$layers[[3]],
                                 dropPlot_out$layers[[4]],
                                 dropPlot_out$layers[[5]])   
      
    out_plot = cv_folds_plot + dropPlot_out + plot_layout(ncol = 1)
    
    ggsave(plot = out_plot, width = 8, height = 16, units = 'in', filename ='SuppFig_cv_plot.png')

