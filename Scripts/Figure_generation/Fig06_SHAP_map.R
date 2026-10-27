# here's a script to generate SHAP map figure
  # four panels: (1) abundance, (2) SHAP score, (3) prediction, (4) prediction absolute error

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
  
  library(rasterpdf)
  library(extrafont)
  loadfonts(device = 'win')

# Load configuration
  source('./Scripts/00_modernPollen_config.R')  
  source('./Scripts/Functions/utils/make_grid.R') # Andria's grid-making function
  source('./Scripts/Functions/utils/plotting/CV_results_plots.R')
  source('./Scripts/Functions/utils/plotting/SHAP_plots.R')

# set font and size for plots
  curr_font = 'Arial'
  curr_font_size = 12
  
# TOGGLE: create one or many plots?
  focal_plot = FALSE
  
  if(focal_plot == TRUE){
    focalTax = 'picea'
    focalLCT = 'Shrub'
  } else {
    focals = data.frame(focalTax = rep(NA, 6*98),
                        focalLCT = rep(NA, 6*98))
  }
  
# path for outputs
  plot_out_path = './Plots/Paper0_plots/Figure6_Picea_SHAPMap/'   
  
# map limits, formatted as c(xmin, xmax, ymin, ymax)
  NA_lim = c(-3513000, 3014000, -1656000, 4433000)
  
# input for political boundaries
  in_path_politic = paste0('./Data/plot_elements/', list.files('./Data/plot_elements/', pattern = 'lat_long'))  
  
# set seed
  set.seed(9006)

# path for inputs
  in_path_pol = './Data/ML_inputs/pollen/'
  in_path_cover = paste0('./Data/ML_inputs/buff ', r, 'm/')

# read list of assemblages for which cover data were irrecoverable
    badCover = readRDS(paste0(in_path_cover, list.files(in_path_cover, pattern = 'badCover')))

  # read training data
    pol_dat = readRDS(paste0(in_path_pol, list.files(in_path_pol, pattern = 'surfPolData_ML')))
    covr_dat = readRDS(paste0(in_path_cover, list.files(in_path_cover, pattern = paste0(rastr_source, '_coverData')) ))
    covr_dat = as.data.table(covr_dat)
  
  # drop undifferentiated tree category
    if(rastr_source == 'Copernicus'){
      covr_dat[,Tree:=NULL]
    }
  # make an object containing retained cover types
    covr_types = colnames(covr_dat[,!c('long', 'lat'), with = FALSE])
  
  # remove assemblages from pollen data for which cover calculations failed
  pol_dat = right_join(pol_dat, covr_dat[,c('long', 'lat'), with = FALSE], by = c('long', 'lat'))
  
# read ML outputs
  xgb_CV_vld_site_df_all = readRDS(paste0('./Data/ML_outputs/', list.files('./Data/ML_outputs/', pattern = 'vld_site')) )
  shaps = readRDS(paste0('./Data/ML_outputs/', list.files('./Data/ML_outputs/', pattern = 'SHAP')) )
  
  # 10/07/2026 update: rename cover codes for plotting
    clean_covr_types = c('Bare', 'Herbaceous', 'MossLichen', 'Shrub', 'Evergreen', 'Summergreen')
    setnames(covr_dat, old = covr_types, new = clean_covr_types)
    
    setnames(xgb_CV_vld_site_df_all, old = c(paste0(paste0(covr_types, '_true')), paste0(covr_types, '_hat')),
                                     new = c(paste0(paste0(clean_covr_types, '_true')), paste0(clean_covr_types, '_hat')))
  
# add polygon with political boundaries
  politic_latlong = readRDS(in_path_politic)
  politic_proj = sf::st_transform(sf::st_as_sf(politic_latlong), 102008)
  politic_proj = terra::vect(politic_proj) 
  
  poli_bounds = politic_proj
  
### ------------------------------------------------------------------------------------------------------ ###
### ------------------------------------------------ PLOT ------------------------------------------------ ###
### ------------------------------------------------------------------------------------------------------ ###    
# spatial SHAP plot for a single taxon & cover type
if(focal_plot == TRUE){ 
  
  spatialSHAP_plots = spatial_SHAP(shap_list = shaps, covr_fram = covr_dat, vld_df = xgb_CV_vld_site_df_all,
                                 focal_txn = focalTax, focal_cvr = focalLCT,
                                 shap_strsplit = TRUE,
                                 alph = 0.75)
  
  spatialSHAP_abund = spatialSHAP_plots[[1]] +
    geom_spatvector(data = poli_bounds, fill = NA) +
                      xlim(NA_lim[1:2]) +
                      ylim(NA_lim[3:4]) +
                      labs(subtitle = NULL) +
                      theme(axis.text.x = element_blank(),
                            text = element_text(family = curr_font, size = curr_font_size))
  
  spatialSHAP_shap = spatialSHAP_plots[[2]] +
    geom_spatvector(data = poli_bounds, fill = NA) +
                        xlim(NA_lim[1:2]) +
                        ylim(NA_lim[3:4]) +
                        labs(subtitle = NULL) +
                        theme(axis.text.y = element_blank(),
                              axis.text.x = element_blank(),
                              text = element_text(family = curr_font, size = curr_font_size))
                        
  spatialSHAP_pred = spatialSHAP_plots[[3]] +
    geom_spatvector(data = poli_bounds, fill = NA) +
                        xlim(NA_lim[1:2]) +
                        ylim(NA_lim[3:4]) +
                        labs(subtitle = NULL) +
                        theme(text = element_text(family = curr_font, size = curr_font_size))
                        
  spatialSHAP_err = spatialSHAP_plots[[4]] +
    geom_spatvector(data = poli_bounds, fill = NA) +
                        xlim(NA_lim[1:2]) +
                        ylim(NA_lim[3:4]) +
                        labs(subtitle = NULL) +
                        theme(axis.text.y = element_blank(),
                          text = element_text(family = curr_font, size = curr_font_size))
                        
  # export at 1750x1564 pixels
  plot_out = spatialSHAP_abund + spatialSHAP_shap + spatialSHAP_pred + spatialSHAP_err + plot_layout(ncol = 2, nrow = 2)
  ggsave(plot = plot_out,  width = 10.5, height = 8.5, units = 'in', filename =paste0(plot_out_path, 'raw_',focalTax,'_',focalLCT,'_SHAPMap.png')) 
} 
  
  
# FOR SUPPPLEMENT ------  
if(focal_plot == FALSE){
  # format data to iterate through
    focals = as.data.table(expand.grid(unique(shaps$feature), unique(shaps$class)))
    colnames(focals) = c('taxon', 'LCT')
    focals$LCT = as.factor(focals$LCT)
    levels(focals$LCT) = c(clean_covr_types)
    focals = focals[order(taxon),]
    
    ab = which(grepl("^[a-b]", focals$taxon, ignore.case = TRUE) == TRUE)
    cd = which(grepl("^[c-d]", focals$taxon, ignore.case = TRUE) == TRUE)
    ek = which(grepl("^[e-k]", focals$taxon, ignore.case = TRUE) == TRUE)
    lo = which(grepl("^[l-o]", focals$taxon, ignore.case = TRUE) == TRUE)
    pq = which(grepl("^[p-q]", focals$taxon, ignore.case = TRUE) == TRUE)
    rz = which(grepl("^[r-z]", focals$taxon, ignore.case = TRUE) == TRUE)
    
    alpha_itr = list(ab,cd,ek,lo,pq,rz)
    names(alpha_itr) = c('A-B', 'C-D', 'E-K', 'L-O', 'P-Q', 'R-Z')
    
  # to speed this up, perform strsplit on shap object BEFORE calling spatial_shap function
    feat_vals = as.numeric(sapply(strsplit(shaps$feature.value, '='), '[[',2 ))
    shaps$feature.value = feat_vals
  
for(az in 1:length(alpha_itr)){
  raster_pdf(file = paste0(plot_out_path, 'taxa', names(alpha_itr)[az],'_SHAPMaps_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.pdf'),
             height = 8.5, width = 10.5, units = 'in', res = 72)
  
  # plot! 
    lapply(alpha_itr[[az]], function(plt){
      cat(paste0('Plotting taxa ', names(alpha_itr)[az],'; plot ', match(plt, alpha_itr[[az]]), ' out of ', length(alpha_itr[[az]]), '...', '\n' ))
      focalTax = as.character(focals$taxon[plt])
      focalLCT = as.character(focals$LCT[plt])
      
      spatialSHAP_plots = spatial_SHAP(shap_list = shaps, covr_fram = covr_dat, vld_df = xgb_CV_vld_site_df_all,
                                       focal_txn = focalTax, focal_cvr = focalLCT,
                                       shap_strsplit = FALSE,
                                       alph = 0.75)
      
      spatialSHAP_abund = spatialSHAP_plots[[1]] +
        geom_spatvector(data = poli_bounds, fill = NA) +
        xlim(NA_lim[1:2]) +
        ylim(NA_lim[3:4]) +
        labs(subtitle = NULL) +
        theme(axis.text.x = element_blank(),
          text = element_text(family = curr_font, size = curr_font_size))
      
      spatialSHAP_shap = spatialSHAP_plots[[2]] +
        geom_spatvector(data = poli_bounds, fill = NA) +
        xlim(NA_lim[1:2]) +
        ylim(NA_lim[3:4]) +
        labs(subtitle = NULL) +
        theme(axis.text.y = element_blank(),
          axis.text.x = element_blank(),
          text = element_text(family = curr_font, size = curr_font_size))
      
      spatialSHAP_pred = spatialSHAP_plots[[3]] +
        geom_spatvector(data = poli_bounds, fill = NA) +
        xlim(NA_lim[1:2]) +
        ylim(NA_lim[3:4]) +
        labs(subtitle = NULL) +
        theme(text = element_text(family = curr_font, size = curr_font_size))
      
      spatialSHAP_err = spatialSHAP_plots[[4]] +
        geom_spatvector(data = poli_bounds, fill = NA) +
        xlim(NA_lim[1:2]) +
        ylim(NA_lim[3:4]) +
        labs(subtitle = NULL) +
        theme(axis.text.y = element_blank(),
          text = element_text(family = curr_font, size = curr_font_size))
      
      plot_out = spatialSHAP_abund + spatialSHAP_shap + spatialSHAP_pred + spatialSHAP_err + plot_layout(ncol = 2, nrow = 2)
      print(plot_out)
      cat('\n\n')
      
    })
  
    dev.off()  
  }  
}    
  