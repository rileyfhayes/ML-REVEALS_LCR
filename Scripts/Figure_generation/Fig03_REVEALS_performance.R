# script for generating REVEALS performance scatterplots

### ------------------------------------------------------------------------------------------------------ ###
### ----------------------------------------------- CONFIG ----------------------------------------------- ###
### ------------------------------------------------------------------------------------------------------ ###
# call packages
  library(sp)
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

# path for inputs
  in_path_pol = './Data/ML_inputs/pollen/'
  in_path_pol_REVEALS = './Data/REVEALS/'
  in_path_cover = paste0('./Data/ML_inputs/buff ', r, 'm/')
  
# use projected or unprojected grid to aggregate predictions?
  grid_proj = TRUE

# read list of assemblages for which cover data were irrecoverable
  badCover = readRDS(paste0(in_path_cover, list.files(in_path_cover, pattern = 'badCover')))
  
# read the full suite of pollen data used for ML, including assemblages in depositional environments excluded from REVEALS
  # this is relevant because it ensures that ML and REVEALS results are being aggregated to the same grid

  # read REVEALS data
  pol_dat_lakes_all = readRDS(paste0(in_path_pol_REVEALS, list.files(in_path_pol_REVEALS, pattern = '^REVEALS_input_all')))
  pol_dat_all = pol_dat_lakes_all
  
  pol_dat_lakes_big = readRDS(paste0(in_path_pol_REVEALS, list.files(in_path_pol_REVEALS, pattern = '^REVEALS_input_big')))
  pol_dat_big = pol_dat_lakes_big
  
  covr_dat = readRDS(paste0(in_path_cover, list.files(in_path_cover, pattern = paste0(rastr_source, '_coverData')) ))
  covr_dat = as.data.table(covr_dat)

# assemblages for which cover could not be calculated from pollen data
  pol_dat_all = inner_join(pol_dat_all, covr_dat[,c('long', 'lat'), with = FALSE], by = c('long', 'lat'))
  pol_dat_big = inner_join(pol_dat_big, covr_dat[,c('long', 'lat'), with = FALSE], by = c('long', 'lat'))
  #covr_dat = left_join(pol_dat[,c('long', 'lat'), with = FALSE], covr_dat, by = c('long', 'lat'))
  
  if(rastr_source == 'Copernicus'){
    covr_dat[,Tree:=NULL]
    covr_dat[,MossLichen:=NULL]
    covr_dat[,Bare:=NULL] 
    covr_dat[,Shrub:=NULL]
  }

  covr_types = colnames(covr_dat[,!c('long', 'lat'), with = FALSE]) # make an object containing cover types you've retained 
  
# here's grid for spatial aggregation of results
  if(grid_proj == FALSE){
    grid_NA = readRDS(paste0('./Data/aggregation_grid/', list.files('./Data/aggregation_grid/', pattern = 'grid_NA_epsg4326') ))
  } else {
    grid_NA = readRDS(paste0('./Data/aggregation_grid/', list.files('./Data/aggregation_grid/', pattern = 'grid_NA_epsg102008') ))
  }
  
# read REVEALS predictions
  REVEALS_lctPred_all =  readRDS(paste0(in_path_pol_REVEALS, 'REVEALS_outputs/',
                                 list.files(paste0(in_path_pol_REVEALS,'REVEALS_outputs/'),
                                            pattern = 'REVEALS_lctPred_all')))
  
  REVEALS_lctPred_big =  readRDS(paste0(in_path_pol_REVEALS, 'REVEALS_outputs/',
                                        list.files(paste0(in_path_pol_REVEALS,'REVEALS_outputs/'),
                                                   pattern = 'REVEALS_lctPred_big')))
  
  # change OVL to grass for consistency with cover data
    REVEALS_lctPred_all$LCT[which(REVEALS_lctPred_all$LCT == 'OVL')] = 'Grass'
    REVEALS_lctPred_big$LCT[which(REVEALS_lctPred_big$LCT == 'OVL')] = 'Grass'
  
# reformat cover data and bind to REVEALS lct predictions
  plot_covr_dat = as.data.frame( covr_dat[, c('long', 'lat', 'Grass', 'ETS', 'STS')] )
  
  plot_covr_dat[, covr_types ] = plot_covr_dat[, covr_types ] / rowSums(plot_covr_dat[, covr_types ])
  
  plot_covr_dat = reshape2::melt(plot_covr_dat,
                                 measure.vars = covr_types)
  colnames(plot_covr_dat) = c('long', 'lat', 'LCT', 'true')
  
  lct_all = left_join(REVEALS_lctPred_all, plot_covr_dat, by = c('long', 'lat', 'LCT'))
  lct_big = left_join(REVEALS_lctPred_big, plot_covr_dat, by = c('long', 'lat', 'LCT'))
  
# aggregate to grid
  if(grid_proj == FALSE){
    cell_id_all = raster::extract(grid_NA, lct_all[,c('long', 'lat')])
    cell_id_big = raster::extract(grid_NA, lct_big[,c('long', 'lat')])
  } else {
    lct_all_coords = lct_all [,c('long', 'lat')]
    lct_all_coords_proj =  sf::st_transform(sf::st_as_sf(lct_all_coords, coords = c('long', 'lat'), crs = 4326), 102008)
    
    lct_big_coords = lct_big [,c('long', 'lat')]
    lct_big_coords_proj =  sf::st_transform(sf::st_as_sf(lct_big_coords, coords = c('long', 'lat'), crs = 4326), 102008)
    
    cell_id_all = raster::extract(grid_NA, lct_all_coords_proj)
    cell_id_all = cell_id_all$lyr.1
    
    cell_id_big = raster::extract(grid_NA, lct_big_coords_proj)
    cell_id_big = cell_id_big$lyr.1
  }
  
  lct_all = cbind(cell_id = cell_id_all, lct_all)
  lct_big = cbind(cell_id = cell_id_big, lct_big)
  
  lct_all_plotdat = lct_all %>% summarise(meansim = mean(meansim),
                                            true = mean(true),
                                            .by = c(cell_id, LCT))
  
  lct_big_plotdat = lct_big %>% summarise(meansim = mean(meansim),
                                          true = mean(true),
                                          .by = c(cell_id, LCT))
  
# for plotting purposes, change cover class labels to Evergreen, Summergreen, and Herbaceous, displayed in that order
  print(unique(lct_all_plotdat$LCT))
  
  lct_all$LCT[which(lct_all$LCT == 'ETS')] = 'Evergreen'
  lct_big$LCT[which(lct_big$LCT == 'ETS')] = 'Evergreen'
  lct_all$LCT[which(lct_all$LCT == 'STS')] = 'Summergreen'
  lct_big$LCT[which(lct_big$LCT == 'STS')] = 'Summergreen'
  lct_all$LCT[which(lct_all$LCT == 'Grass')] = 'Herbaceous'
  lct_big$LCT[which(lct_big$LCT == 'Grass')] = 'Herbaceous'
  
  lct_all_plotdat$LCT[which(lct_all_plotdat$LCT == 'ETS')] = 'Evergreen'
  lct_big_plotdat$LCT[which(lct_big_plotdat$LCT == 'ETS')] = 'Evergreen'
  lct_all_plotdat$LCT[which(lct_all_plotdat$LCT == 'STS')] = 'Summergreen'
  lct_big_plotdat$LCT[which(lct_big_plotdat$LCT == 'STS')] = 'Summergreen'
  lct_all_plotdat$LCT[which(lct_all_plotdat$LCT == 'Grass')] = 'Herbaceous'
  lct_big_plotdat$LCT[which(lct_big_plotdat$LCT == 'Grass')] = 'Herbaceous'
  
  fact_ordr = c('Evergreen', 'Summergreen', 'Herbaceous') 
  
# get aggregation of site-level predictions for caption
  len_big_cells = length(unique(lct_big_plotdat$cell_id))
  len_site_big_preds = nrow(REVEALS_lctPred_big)/3
  
  len_all_cells = length(unique(lct_all_plotdat$cell_id))
  len_site_all_preds = nrow(REVEALS_lctPred_all)/3
  
### ------------------------------------------------------------------------------------------------------ ###
### ------------------------------------------------ PLOT ------------------------------------------------ ###
### ------------------------------------------------------------------------------------------------------ ###
  agg_dat = list(lct_all_plotdat, lct_big_plotdat)
  site_dat = list(lct_all, lct_big)
  
  scttr_out = rep(list(NA), 2)
  scttr_dat = list(site_dat, agg_dat)
  
for(gh in 1:length(scttr_dat)){

  # come up with linear stats for plots
  fact_annos = rep(list(NA), 2)
  
  #fact_annos = lapply( list(lct_all_plotdat, lct_big_plotdat),
  fact_annos = lapply( scttr_dat[[gh]],
                       function(rv){
                                    cv_lms = lapply(unique(rv$LCT), function(b){ now_lct = rv %>% dplyr::filter(LCT == b);
                                                                                                   go = lm(now_lct$meansim ~ now_lct$true);
                                                                                                   return(go) });
                                    r_sqs = lapply(cv_lms, function(c){ bn = summary(c); return(bn$r.squared)});
                                    
                                    r_sq_perCvr = unlist(r_sqs);
                                    r_sq = mean(unlist(r_sqs));
                                    
                                    ms = lapply(cv_lms, function(d){ d$coefficients[2]});
                                    bs = lapply(cv_lms, function(d){ d$coefficients[1]});
      
                                    f_a = data.frame(LCT = unique(rv$LCT),
                                                     label_expr = paste0("atop('", unique(rv$LCT), "', ",
                                                                         "italic(r)^2 == ", round(unlist(r_sq_perCvr), digits = 3),
                                                                         " * ';' ~ italic(y) == ", round(unlist(ms), digits = 3),
                                                                         " * italic(x) + ", round(unlist(bs), digits = 3), ")" ))
                                    
                                    return(f_a)
                                  })
  
  add_eq_all = setNames(fact_annos[[1]]$label_expr, fact_annos[[1]]$LCT)
  add_eq_big = setNames(fact_annos[[2]]$label_expr, fact_annos[[2]]$LCT)
  
   all_scatter =  ggplot( scttr_dat[[gh]][[1]], aes(x = true, y = meansim)) +
                    geom_point(alpha = 0.5) +
                    geom_abline() +
                    geom_smooth(method = 'lm', formula = y ~ x, se = FALSE) +
                    facet_wrap(~factor(LCT, levels = fact_ordr), labeller = as_labeller(add_eq_all, default = label_parsed)) +
                    ylim(0, 1) +
                    xlim(0,1) +
                    xlab('NA-LC100-6 cover') +
                    ylab('REVEALS cover prediction') +
                    theme(text = element_text(family = curr_font, size = curr_font_size))
   
   big_scatter =  ggplot( scttr_dat[[gh]][[2]], aes(x = true, y = meansim)) +
                   geom_point(alpha = 0.5) +
                   geom_abline() +
                   geom_smooth(method = 'lm', formula = y ~ x, se = FALSE) +
                   facet_wrap(~factor(LCT, levels = fact_ordr), labeller = as_labeller(add_eq_big, default = label_parsed)) +
                   ylim(0, 1) +
                   xlim(0,1) +
                   xlab('NA-LC100-6 cover') +
                   ylab('REVEALS cover prediction') +
                   theme(text = element_text(family = curr_font, size = curr_font_size))

   scttr_out[[gh]] = list(big_scatter, all_scatter)
}  
  
  out_plot = scttr_out[[2]][[1]] + scttr_out[[1]][[1]] + scttr_out[[2]][[2]] + scttr_out[[1]][[2]] + plot_layout(nrow = 4, axis_titles = 'collect')
  out_plot
  
  ggsave(plot = out_plot, width = 8.5, height = 11, units = 'in', filename ='Fig03_REVEALS_performance.png')
  