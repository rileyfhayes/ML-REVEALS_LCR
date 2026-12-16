# script to create SHAP beeswarm plots for each cover type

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

# Load configuration
  source('./Scripts/00_modernPollen_config.R')  
  source('./Scripts/Functions/utils/make_grid.R') # Andria's grid-making function
  source('./Scripts/Functions/utils/plotting/CV_results_plots.R')
  source('./Scripts/Functions/utils/plotting/SHAP_plots.R')
  
# set font and size for plots
  curr_font = 'Arial'
  curr_font_size = 12
  
# map limits, formatted as c(xmin, xmax, ymin, ymax)
  NA_lim = c(-3513000, 3014000, -1656000, 4433000)  

# set seed
  set.seed(9006)

# perform a new instance of CV? Do so if true, or load previous results if false
  perform_CV = FALSE
  
# construct new CV splits for CV?
  new_folds = FALSE
  
# aggregate results of test to 1x1 degree grid rather than reporting at site-level?
  gridAgg_results = TRUE
  
# perform hyperparameter tuning during CV?
  hp_tune = FALSE
  
# calculate SHAP values?
  calculate_SHAP = FALSE
  
# create overlap plots?
  overlap_plt = FALSE
  
# define grid for hyperparameter tuning
  # total iterations is product of length of grid elements * CV outer loop folds * CV inner loop folds
  hp_grid = list(max_depth = c(3, 6, 9, 12),
                 gamma = c(0, 0.4, 0.8),
                 eta = c(0.25, 0.5, 0.75),
                 min_child_weight = c(1, 3, 5),
                 subsample = c(0.5, 0.75, 1),
                 colsample_bytree = c(0.5, 0.75, 1))
  hp_grid_expand = expand.grid(hp_grid)

# path for inputs
  in_path_pol = './Data/ML_inputs/pollen/'
  #in_path_cover = paste0('./Data/ML_inputs/adaptive buff/') # try out buff dependent upon depositional environment
  in_path_cover = paste0('./Data/ML_inputs/buff ', r, 'm/')

# read ecological groups of taxa from harmonization table
  harmony = read.csv('./Data/Harmonization/Neotoma_WhitmoreHarmonize.csv')

# read list of assemblages for which cover data were irrecoverable
  badCover = readRDS(paste0(in_path_cover, list.files(in_path_cover, pattern = 'badCover')))

# read training data
  pol_dat = readRDS(paste0(in_path_pol, list.files(in_path_pol, pattern = 'surfPolData_ML')))
  covr_dat = readRDS(paste0(in_path_cover, list.files(in_path_cover, pattern = paste0(rastr_source, '_coverData')) ))
  covr_dat = as.data.table(covr_dat)
  
# remove badCover from pollen data, which should eliminate any difference in dimensions between pollen and cover
  #pol_dat = pol_dat[-badCover,] # wait if badCover is integer(0) will this just delete pol_dat 
  pol_dat = right_join(pol_dat, covr_dat[,c('long', 'lat'), with = FALSE], by = c('long', 'lat'))

# hmm, currently there's some stuff at 10 km buffer with NaN cover. Need to make sure that doesn't make it through in future
  #moreBadCover = which(is.na(rowSums(covr_dat > 1)) == TRUE)

  if(rastr_source == 'Copernicus'){
    covr_dat[,Tree:=NULL]
  }
  
  setnames(covr_dat, old = c('Bare', 'Grass', 'MossLichen', 'Shrub', 'ETS', 'STS'),
           new = c('Bare', 'Herbaceous', 'MossLichen', 'Shrub', 'Evergreen', 'Summergreen'))

  covr_types = colnames(covr_dat[,!c('long', 'lat'), with = FALSE]) # make an object containing cover types you've retained 
  
# create spatial objects and project
  pol_dat_vect = terra::vect(pol_dat, c('long', 'lat'), crs = 'epsg:4326')
  pol_dat_vect_proj = sf::st_transform(sf::st_as_sf(pol_dat_vect), 102008)
  pol_dat_vect_proj = terra::vect(pol_dat_vect_proj)
  
  pol_buff = terra::buffer(pol_dat_vect_proj, width = r )
  
### ------------------------------------------------------------------------------------------------------ ###
### --------------------------------------------- EVALUATION --------------------------------------------- ###
### ------------------------------------------------------------------------------------------------------ ###    
  # read ML outputs
  xgb_CV_vld_df_all = readRDS(paste0('./Data/ML_outputs/', list.files('./Data/ML_outputs/', pattern = 'vld_df_all')) )
  xgb_CV_vld_site_df_all = readRDS(paste0('./Data/ML_outputs/', list.files('./Data/ML_outputs/', pattern = 'vld_site')) )
  xgb_CV_err = readRDS(paste0('./Data/ML_outputs/', list.files('./Data/ML_outputs/', pattern = 'xgb_CV_err_[0-9]+')) ) # + matches one or more of preceding
  xgb_CV_err_perCvr = readRDS(paste0('./Data/ML_outputs/', list.files('./Data/ML_outputs/', pattern = 'xgb_CV_err_perCvr')) )
  shaps = readRDS(paste0('./Data/ML_outputs/', list.files('./Data/ML_outputs/', pattern = 'fitmodel_SHAP_')) )
 
# SHAP plots - might need to adjust beeswarm plot 
  bees = SHAP_beeswarm(shap_list = shaps, covr_fram = covr_dat, global_color = TRUE,
                       alph = 0.5, jttr = 0.3, plot_cut = 0.9, shorten_names = TRUE)
  
  bees_bare = bees[[1]] + labs(title = 'Bare') +
    theme(axis.title.y = element_blank(),
          axis.title.x = element_blank(),
          legend.position = 'none',
          text = element_text(family = curr_font, size = curr_font_size))
  bees_grass = bees[[2]] + labs(title = 'Herbaceous') +
    theme(axis.title.y = element_blank(),
          axis.title.x = element_blank(),
          legend.position = 'none',
          text = element_text(family = curr_font, size = curr_font_size))
  bees_moss = bees[[3]] + labs(title = 'Moss & Lichen') +
    theme(axis.title.y = element_blank(),
          axis.title.x = element_blank(),
          legend.position = 'none',
          text = element_text(family = curr_font, size = curr_font_size))
  bees_shrub = bees[[4]] + labs(title = 'Shrubs') +
    theme(axis.title.y = element_blank(),
          axis.title.x = element_blank())
  bees_ets = bees[[5]] + labs(title = 'Evergreen') + xlab('SHAP value') +
    theme(axis.title.y = element_blank(),
          legend.position = 'none',
          text = element_text(family = curr_font, size = curr_font_size))
  bees_sts = bees[[6]] + labs(title = 'Summergreen') + xlab('SHAP value') +
    theme(axis.title.y = element_blank(),
          legend.position = 'none',
          text = element_text(family = curr_font, size = curr_font_size))
  

  plot_out = bees_bare + bees_grass + bees_moss + bees_shrub + bees_ets + bees_sts + plot_layout(ncol = 2, nrow = 3)
  
  ggsave(plot = plot_out,  width = 11, height = 8, units = 'in', filename ='Fig05_SHAP_beeswarm.png')
  
# FOR SUPPLEMENT -----
  #create page-size SHAP plots for all cover types
  # save as rasterpdf due limit size of resulting files
  
  library(rasterpdf)
  
  full_bees = SHAP_beeswarm(shap_list = shaps, covr_fram = covr_dat, global_color = TRUE,
                       alph = 0.5, jttr = 0.3, plot_cut = 0, shorten_names = FALSE)
  
  raster_pdf(file = paste0('SHAP_full_beeswarm_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.pdf'),
             width = 8.5, height = 11, units = 'in', res = 192)
  
  print(full_bees[[1]])
  print(full_bees[[2]])
  print(full_bees[[3]])
  print(full_bees[[4]])
  print(full_bees[[5]])
  print(full_bees[[6]])
  
  dev.off()

# SHAP dependence plots for single taxa (or pairwise interactions)
  depend_taxa = colnames(pol_dat %>% select(!c('long','lat')))
  
  raster_pdf(file = paste0('SHAP_perTaxon_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.pdf'),
             width = 8.5, height = 11, units = 'in', res = 192)  
  lapply(depend_taxa, FUN = SHAP_depend, shap_list = shaps, covr_fram = covr_dat, point_alpha = 0.5)
  dev.off()
  

