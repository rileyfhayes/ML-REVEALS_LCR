# here's a script to generate a scatterplot with REVEALS predictions on one axis and ML on the other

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
  curr_font_size = 12
  
# map limits, formatted as c(xmin, xmax, ymin, ymax)
  NA_lim = c(-3513000, 3014000, -1656000, 4433000)
  
# input for political boundaries
  in_path_politic = paste0('./Data/plot_elements/', list.files('./Data/plot_elements/', pattern = 'lat_long'))  
  
# use projected or unprojected grid to aggregate predictions?
  grid_proj = TRUE

# path for inputs
  in_path_pol = './Data/ML_inputs/pollen/'
  in_path_pol_REVEALS = './Data/REVEALS/'
  in_path_cover = paste0('./Data/ML_inputs/buff ', r, 'm/')
  
# read list of assemblages for which cover data were irrecoverable
  badCover = readRDS(paste0(in_path_cover, list.files(in_path_cover, pattern = 'badCover')))

# read training data
  pol_dat = readRDS(paste0(in_path_pol, list.files(in_path_pol, pattern = 'surfPolData_ML')))
  covr_dat = readRDS(paste0(in_path_cover, list.files(in_path_cover, pattern = paste0(rastr_source, '_coverData')) ))
  covr_dat = as.data.table(covr_dat)

# remove badCover from pollen data, which should eliminate any difference in dimensions between pollen and cover
  pol_dat = right_join(pol_dat, covr_dat[,c('long', 'lat'), with = FALSE], by = c('long', 'lat'))

  if(rastr_source == 'Copernicus'){
    covr_dat[,Tree:=NULL]
  }

  covr_types = colnames(covr_dat[,!c('long', 'lat'), with = FALSE]) # make an object containing cover types retained  

  
  # here's grid for spatial aggregation of results
  if(grid_proj == FALSE){
    grid_NA = readRDS(paste0('./Data/aggregation_grid/', list.files('./Data/aggregation_grid/', pattern = 'grid_NA_epsg4326') ))
  } else {
    grid_NA = readRDS(paste0('./Data/aggregation_grid/', list.files('./Data/aggregation_grid/', pattern = 'grid_NA_epsg102008') ))
  }

# read REVEALS outputs
  REVEALS_lctPred_all =  readRDS(paste0(in_path_pol_REVEALS, 'REVEALS_outputs/',
                                        list.files(paste0(in_path_pol_REVEALS,'REVEALS_outputs/'),
                                                   pattern = 'REVEALS_lctPred_all')))
  
      filtr_REVEALS_dat = dplyr::inner_join(REVEALS_lctPred_all, pol_dat, by = c('long', 'lat'))
      REVEALS_lctPred_all = filtr_REVEALS_dat[,colnames(REVEALS_lctPred_all)]
  
  # change labeling of REVEALS classes following plotting convention
    REVEALS_lctPred_all$LCT[which(REVEALS_lctPred_all$LCT == 'OVL')] = 'Herbaceous'
    REVEALS_lctPred_all$LCT[which(REVEALS_lctPred_all$LCT == 'ETS')] = 'Evergreen'
    REVEALS_lctPred_all$LCT[which(REVEALS_lctPred_all$LCT == 'STS')] = 'Summergreen'

# read ML outputs
  xgb_CV_vld_site_df_all = readRDS(paste0('./Data/ML_outputs/', list.files('./Data/ML_outputs/', pattern = 'vld_site')) )
  
  # reformat site-level predictions
    xgb_site_pred = xgb_CV_vld_site_df_all[,c('long', 'lat', 'ETS_hat', 'STS_hat', 'Grass_hat')]
    fact_ordr = c('Evergreen', 'Summergreen', 'Herbaceous')
    colnames(xgb_site_pred) = c('long', 'lat', 'Evergreen', 'Summergreen', 'Herbaceous')
  
    
  # rescale xgboost predictions after removal of bare/mosslichen/shrub, for consistency with REVEALS
    xgb_site_pred[, fact_ordr ] = xgb_site_pred[, fact_ordr ] / rowSums(xgb_site_pred[, fact_ordr ])
    
    xgb_site_pred = reshape2::melt(xgb_site_pred,
                                   measure.vars = fact_ordr)
    colnames(xgb_site_pred) = c('long', 'lat', 'LCT', 'ML_pred')
    
  # also reformat true cover and add to plots
    plot_covr_dat = as.data.frame(covr_dat[, c('long', 'lat', 'ETS', 'STS', 'Grass')])
    colnames(plot_covr_dat) = c('long', 'lat', 'Evergreen', 'Summergreen', 'Herbaceous')
    
    #covr_col = c('Grass', 'ETS', 'STS')
    
    plot_covr_dat[, fact_ordr ] = plot_covr_dat[, fact_ordr ] / rowSums(plot_covr_dat[, fact_ordr ])
    
    plot_covr_dat = reshape2::melt(plot_covr_dat,
                                   measure.vars = fact_ordr)
    colnames(plot_covr_dat) = c('long', 'lat', 'LCT', 'true')
    
  
  
  # need to join site-level predictions from REVEALS & ML, THEN aggregate in grid
    # this ensures that an *identical* set of sites influences values for each method in each grid cell
      all_site_pred = left_join(REVEALS_lctPred_all, xgb_site_pred, join_by('long', 'lat', 'LCT'))
      
      all_site_pred = left_join(all_site_pred, plot_covr_dat, join_by('long', 'lat', 'LCT'))
      
  # aggregate to grid
    if(grid_proj == FALSE){
      cell_id = raster::extract(grid_NA, all_site_pred[,c('long', 'lat')])
    } else {
      all_site_pred_coords = all_site_pred[,c('long', 'lat')]
      all_site_pred_coords_proj =  sf::st_transform(sf::st_as_sf(all_site_pred_coords, coords = c('long', 'lat'), crs = 4326), 102008)
      
      cell_id = raster::extract(grid_NA, all_site_pred_coords_proj)
      cell_id = cell_id$lyr.1
    }

    cell_xy = terra::xyFromCell(grid_NA, cell_id)
    
    all_site_pred = cbind(cell_id, cell_xy, all_site_pred)
    
    all_cell_pred = all_site_pred %>% summarise(cell_REVEALS = mean(meansim),
                                                cell_ML = mean(ML_pred),
                                                cell_True = mean(true),
                                                .by = c(cell_id, x, y, LCT))
    
### ------------------------------------------------------------------------------------------------------ ###
### ------------------------------------------------ PLOT ------------------------------------------------ ###
### ------------------------------------------------------------------------------------------------------ ###  
  # come up with linear stats
    cv_lms = lapply(unique(all_cell_pred$LCT), function(b){ now_lct = all_cell_pred %>% dplyr::filter(LCT == b);
                                                            go = lm(now_lct$cell_REVEALS ~ now_lct$cell_ML);
                                                            return(go) })
    #r_sqs = lapply(lapply(cv_lms, '[[', 1), '[[', 2)
    r_sqs = lapply(cv_lms, function(c){ bn = summary(c); return(bn$r.squared)})
    
    r_sq_perCvr = unlist(r_sqs)
    r_sq = mean(unlist(r_sqs))
    
    ms = lapply(cv_lms, function(d){ d$coefficients[2]})
    bs = lapply(cv_lms, function(d){ d$coefficients[1]})
    
    fact_annos = data.frame(LCT = unique(all_cell_pred$LCT),
                            rr = paste0('r^2 = ', round(unlist(r_sq_perCvr), digits = 3)),
                            form = paste0('y = ', round(unlist(ms), digits = 3),
                                          'x + ', round(unlist(bs), digits = 3)))
    
# make scatterplots
  # here's one that's just the three scatterplots
    ggplot(all_cell_pred, aes(x = cell_ML, y = cell_REVEALS)) +
      geom_point() +
      geom_abline() +
      geom_smooth(method = 'lm', formula = y ~ x, se = FALSE) +
      facet_wrap(~factor(LCT, levels = fact_ordr)) +
      ylim(0, 1) +
      xlim(0,1) +
      xlab('XGBoost cover prediction') +
      ylab('REVEALS cover prediction') +
      geom_text(data = fact_annos, aes(x = 1, y = 0.05, label = rr, hjust = 1)) +
      geom_text(data = fact_annos, aes(x = 1, y = 0, label = form, hjust = 1)) +
      theme(text = element_text(family = curr_font, size = curr_font_size))
    
  # let's make another set that can be bound to the maps below to create a 4x4 grid
    # adding a small buffer to top of plot should give room to place them
    ML_REVEALS_ovl_scttr = ggplot( all_cell_pred %>% dplyr::filter(LCT == 'Herbaceous')  ,
                                  aes(x = cell_ML, y = cell_REVEALS)) +
                            geom_point(alpha = 0.5) +
                            geom_abline() +
                            geom_smooth(method = 'lm', formula = y ~ x, se = FALSE) +
                            scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1), limits = c(0,1.1)) +
                            xlim(0,1) +
                            xlab('XGBoost cover prediction') +
                            ylab('REVEALS cover prediction') +
                            theme(text = element_text(family = curr_font, size = curr_font_size))
    
    ML_REVEALS_ets_scttr = ggplot( all_cell_pred %>% dplyr::filter(LCT == 'Evergreen')  ,
                                   aes(x = cell_ML, y = cell_REVEALS)) +
                            geom_point(alpha = 0.5) +
                            geom_abline() +
                            geom_smooth(method = 'lm', formula = y ~ x, se = FALSE) +
                            scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1), limits = c(0,1.1)) +
                            xlim(0,1) +
                            xlab('XGBoost cover prediction') +
                            ylab('REVEALS cover prediction') +
                            theme(text = element_text(family = curr_font, size = curr_font_size))
    
    ML_REVEALS_sts_scttr = ggplot( all_cell_pred %>% dplyr::filter(LCT == 'Summergreen')  ,
                                   aes(x = cell_ML, y = cell_REVEALS)) +
                            geom_point(alpha = 0.5) +
                            geom_abline() +
                            geom_smooth(method = 'lm', formula = y ~ x, se = FALSE) +
                            scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1), limits = c(0,1.1)) +
                            xlim(0,1) +
                            xlab('XGBoost cover prediction') +
                            ylab('REVEALS cover prediction') +
                            theme(text = element_text(family = curr_font, size = curr_font_size))
    
    # optional: turn off x-axis labeling for evergreen & summergreen scatterplots, and y-axis title for evergreen & grass
      ML_REVEALS_sts_scttr = ML_REVEALS_sts_scttr +
                              theme(axis.text.x = element_blank(),
                                    axis.title.x = element_blank(),
                                    axis.ticks.x = element_blank())
      
      ML_REVEALS_ets_scttr = ML_REVEALS_ets_scttr +
                              theme(axis.text.x = element_blank(),
                                    axis.title.x = element_blank(),
                                    axis.ticks.x = element_blank(),
                                    axis.title.y = element_blank())
      
      ML_REVEALS_ovl_scttr = ML_REVEALS_ovl_scttr +
                              theme(axis.title.y = element_blank())
                          
# make maps
  if(grid_proj == FALSE){
    all_cell_pred_crs = 'epsg:4326'
  } else {
    all_cell_pred_crs = 'epsg:102008'
  }   
      
  spv_all_ovl = terra::vect(all_cell_pred %>% dplyr::filter(LCT == 'Herbaceous'), c('x', 'y'), crs = all_cell_pred_crs)
  spv_all_ovl_proj = st_transform(sf::st_as_sf(spv_all_ovl), 102008)
  spv_all_ovl_proj = terra::vect(spv_all_ovl_proj)  
  
  spv_all_ets = terra::vect(all_cell_pred %>% dplyr::filter(LCT == 'Evergreen'), c('x', 'y'), crs = all_cell_pred_crs)
  spv_all_ets_proj = st_transform(sf::st_as_sf(spv_all_ets), 102008)
  spv_all_ets_proj = terra::vect(spv_all_ets_proj)  
  
  spv_all_sts = terra::vect(all_cell_pred %>% dplyr::filter(LCT == 'Summergreen'), c('x', 'y'), crs = all_cell_pred_crs)
  spv_all_sts_proj = st_transform(sf::st_as_sf(spv_all_sts), 102008)
  spv_all_sts_proj = terra::vect(spv_all_sts_proj) 
  
  # add polygon with political boundaries
    politic_latlong = readRDS(in_path_politic)
    politic_proj = sf::st_transform(sf::st_as_sf(politic_latlong), 102008)
    politic_proj = terra::vect(politic_proj)    
  
  # some plotting parameters for maps
    alph = 0.5  
    point_siz = 3

  # check out differences between ML and REVEALS predictions to chose an appropriate color scale
    ML_REVEALS_diff = all_cell_pred$cell_ML - all_cell_pred$cell_REVEALS
    ML_satellite_diff = all_cell_pred$cell_ML - all_cell_pred$cell_True
    REVEALS_satellite_diff = all_cell_pred$cell_REVEALS - all_cell_pred$cell_True
  
  # if the more extreme of these is reasonably close to -1 or 1, just set scale bounds as [-1,1]
  # if not, allow those bounds to be chosen dynamically
    print(min(c(ML_REVEALS_diff, ML_satellite_diff, REVEALS_satellite_diff)))
    print(max(c(ML_REVEALS_diff, ML_satellite_diff, REVEALS_satellite_diff)))
    
    scal_bound = 1
    scal_lim = c(-scal_bound, scal_bound)
  
  # Herbaceous -------------------------------
    REVEALS_ovl_plot = ggplot() +
      geom_spatvector(data = politic_proj, fill = NA) +
      geom_spatvector(data = spv_all_ovl_proj, aes(color = (cell_REVEALS - cell_True)),
                      alpha = alph, size = point_siz) +
      xlim(NA_lim[1:2]) +
      ylim(NA_lim[3:4]) +
      scale_color_continuous(palette = 'RdBu', limits = scal_lim) +
      theme(legend.position = 'none',
            axis.text.y = element_blank(),
            axis.ticks.y = element_blank()
            )
    
    ML_ovl_plot = ggplot() +
      geom_spatvector(data = politic_proj, fill = NA) +
      geom_spatvector(data = spv_all_ovl_proj, aes(color = (cell_ML - cell_True)),
                      alpha = alph, size = point_siz)  +
      xlim(NA_lim[1:2]) +
      ylim(NA_lim[3:4]) +
      scale_color_continuous(palette = 'RdBu', limits = scal_lim) +
      theme(axis.text.y = element_blank(),
            axis.ticks.y = element_blank(),
            legend.position = 'none')
    
    ML_REVEALS_ovl_plot = ggplot() +
      geom_spatvector(data = politic_proj, fill = NA) +
      geom_spatvector(data = spv_all_ovl_proj, aes(color = (cell_REVEALS - cell_ML)),
                      alpha = alph, size = point_siz)  +
      xlim(NA_lim[1:2]) +
      ylim(NA_lim[3:4]) +
      scale_color_continuous(palette = 'RdBu', limits = scal_lim) +
      theme(legend.position = 'none')
      
  # Evergreen -------------------------------
    REVEALS_ets_plot = ggplot() +
      geom_spatvector(data = politic_proj, fill = NA) +
      geom_spatvector(data = spv_all_ets_proj, aes(color = (cell_REVEALS - cell_True)),
                      alpha = alph, size = point_siz) +
      xlim(NA_lim[1:2]) +
      ylim(NA_lim[3:4]) +
      scale_color_continuous(palette = 'RdBu', limits = scal_lim) +
      theme(legend.position = 'none',
            axis.text.y = element_blank(),
            axis.text.x = element_blank(),
            axis.ticks = element_blank(),
            text = element_text(family = curr_font, size = curr_font_size))
      
    ML_ets_plot = ggplot() +
      geom_spatvector(data = politic_proj, fill = NA) +
      geom_spatvector(data = spv_all_ets_proj, aes(color = (cell_ML - cell_True)),
                      alpha = alph, size = point_siz)  +
      xlim(NA_lim[1:2]) +
      ylim(NA_lim[3:4]) +
      scale_color_continuous(palette = 'RdBu', limits = scal_lim) +
      theme(axis.text.y = element_blank(),
            axis.text.x = element_blank(),
            axis.ticks = element_blank(),
            legend.position = 'none',
            text = element_text(family = curr_font, size = curr_font_size))
      
    ML_REVEALS_ets_plot = ggplot() +
      geom_spatvector(data = politic_proj, fill = NA) +
        geom_spatvector(data = spv_all_ets_proj, aes(color = (cell_REVEALS - cell_ML)),
                        alpha = alph, size = point_siz)  +
      xlim(NA_lim[1:2]) +
      ylim(NA_lim[3:4]) +
        scale_color_continuous(palette = 'RdBu', limits = scal_lim) +
      theme(axis.text.x = element_blank(),
            axis.ticks.x = element_blank(),
            legend.position = 'none',
            text = element_text(family = curr_font, size = curr_font_size))
    
  # Summergreen -------------------------------
    REVEALS_sts_plot = ggplot() +
      geom_spatvector(data = politic_proj, fill = NA) +
      geom_spatvector(data = spv_all_sts_proj, aes(color = (cell_REVEALS - cell_True)),
                      alpha = alph, size = point_siz) +
      xlim(NA_lim[1:2]) +
      ylim(NA_lim[3:4]) +
      scale_color_continuous(palette = 'RdBu', limits = scal_lim) +
      theme(legend.position = 'none',
            axis.text.y = element_blank(),
            axis.ticks.y = element_blank(),
            axis.text.x = element_blank(),
            axis.ticks.x = element_blank(),
            text = element_text(family = curr_font, size = curr_font_size))
    
    ML_sts_plot = ggplot() +
      geom_spatvector(data = politic_proj, fill = NA) +
      geom_spatvector(data = spv_all_sts_proj, aes(color = (cell_ML - cell_True)),
                      alpha = alph, size = point_siz)  +
      xlim(NA_lim[1:2]) +
      ylim(NA_lim[3:4]) +
      scale_color_continuous(palette = 'RdBu', limits = scal_lim) +
      labs(color = paste0('Difference')) +
      theme(axis.text.y = element_blank(),
            axis.ticks.y = element_blank(),
            axis.text.x = element_blank(),
            axis.ticks.x = element_blank(),
            legend.position = 'none',
            text = element_text(family = curr_font, size = curr_font_size))
    
    ML_REVEALS_sts_plot = ggplot() +
      geom_spatvector(data = politic_proj, fill = NA) +
      geom_spatvector(data = spv_all_sts_proj, aes(color = (cell_REVEALS - cell_ML)),
                      alpha = alph, size = point_siz)  +
      xlim(NA_lim[1:2]) +
      ylim(NA_lim[3:4]) +
      scale_color_continuous(palette = 'RdBu', limits = scal_lim) +
      theme(axis.text.x = element_blank(),
            axis.ticks.x = element_blank(),
            legend.position = 'none',
            text = element_text(family = curr_font, size = curr_font_size))
    
    # export 
    plot_out = 
      ML_REVEALS_ets_scttr + ML_REVEALS_ets_plot + REVEALS_ets_plot + ML_ets_plot + 
      ML_REVEALS_sts_scttr + ML_REVEALS_sts_plot + REVEALS_sts_plot + ML_sts_plot +
      ML_REVEALS_ovl_scttr + ML_REVEALS_ovl_plot + REVEALS_ovl_plot + ML_ovl_plot + 
        plot_layout(ncol = 4, nrow = 3)
    
    ggsave(plot = plot_out,  width = 10.5, height = 8, units = 'in', filename ='Fig04_ML_REVEALS_comparison.png')
    
    # now export a plot that retains a legend, to be placed separately
      # reason for doing this here is so presence of legend doesn't force plot_layout
      # to make the map areas smaller than the scatterplot areas
      ML_sts_plot_legend = ML_sts_plot +
                            theme(legend.position = 'bottom')
      
      ggsave(plot = ML_sts_plot_legend,  width = 5.5, height = 3, units = 'in', filename ='Fig04_reference_legend.png')
    
  # numbers for caption:
    length(unique(all_cell_pred$cell_id)) # number of cells
    nrow(all_site_pred)/3 # number of sites
    
  # the equations to transcribe on scatterplots in Inkscape  
    print(fact_annos)
    