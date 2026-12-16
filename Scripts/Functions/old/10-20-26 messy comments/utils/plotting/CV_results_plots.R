# some functions to make plots for ML model after CV
# look at some scatterplots of true vs predicted on holdout

# map of just the buffer defining pollen source area
  # I think this looks a little nicer to represent assemblages than just black dots
  # unlike overlap function, which is applied to preexisting buff object during cv, you can just pass this all the pollen data
  # if highlight is not NULL, a select assemblage will be indicated in red
  # use add_buff1 and add_buff2 to add more buffers with different shading to map
  # poli_bounds is a spatvector providing political boundaries to be drawn on map. Transform to correct crs and whatnot BEFORE passing here
  # map_lim holds plotting limits for map, formatted as c(xmin, xmax, ymin, ymax)
buff_map = function(pl_buff, add_buff1 = NULL, add_buff2 = NULL, poli_bounds = NULL, highlight = NULL, map_lim = NULL){
  
  # merge geometries t
    mrg_pl_buff = terra::aggregate(pl_buff) 
    
    if(is.null(poli_bounds) == FALSE){
      buff_map = ggplot() +
        geom_spatvector(data = poli_bounds, fill = NA) +
        geom_spatvector(data = mrg_pl_buff, fill = 'white')
    } else {
      buff_map = ggplot() +
        geom_spatvector(data = mrg_pl_buff)
    }

    
  if(is.null(add_buff1) == FALSE){
    mrg_add_buff1 = terra::aggregate(add_buff1) 
    buff_map = buff_map + geom_spatvector(data = mrg_add_buff1, fill = 'darkgrey')
  }
    
  if(is.null(add_buff2) == FALSE){
    mrg_add_buff2 = terra::aggregate(add_buff2) 
    buff_map = buff_map + geom_spatvector(data = mrg_add_buff2, fill = 'black')
  }  
  
  if(is.null(highlight) == FALSE){
    buff_hlght = pl_buff[highlight]
    buff_map = buff_map + geom_spatvector(data = buff_hlght, fill = 'darkred')
  }
    
  if(is.null(map_lim) == FALSE){
    buff_map = buff_map + xlim(map_lim[1:2]) + ylim(map_lim[3:4])
  }  
    
  print(buff_map)
}

# map of overlap in pollen source area between validation and training partitions of a fold
# buff is pol_buffer
# holdout_num 

# SHOULD FIX: this relies on subsetting pol_dat in global, so it doesn't work for hyperparameter tuning where indexes don't align with pol_dat
overlap_map = function(buff, cv_i, flds,title = FALSE, map_lim = NULL,
                       poli_bounds = NULL,
                       yax = TRUE){
  
  cv_num = cv_i # just set an arbitary one for now
  cv_indx = flds$folds_list[[cv_num]][[2]] 
  
  # show overlap between holdout and cv sets
  # pol_buff belonging to validation & training folds
  pol_buff_vld = pol_buff[ cv_indx ] # pol_buff in holdout
  pol_buff_trn = pol_buff[which(c(1:nrow(pol_dat)) %in% cv_indx == FALSE)] # pol_buff in cv set
  
  # merge geometries to prevent over-counting when multiple source areas overlap with a given patch of land area
  mrg_pol_buff_vld = terra::aggregate(pol_buff_vld) 
  mrg_pol_buff_trn = terra::aggregate(pol_buff_trn) 
  
  # identify overlap
  ovrlp = terra::intersect(mrg_pol_buff_vld, mrg_pol_buff_trn) 
  ovrlp_area = sum(terra::expanse(ovrlp)) / sum(terra::expanse(mrg_pol_buff_vld))
  
  ovrlp_indx = which( terra::is.related(pol_buff_trn, pol_buff_vld, relation = 'intersects') )
  
  if(is.null(poli_bounds) == FALSE){
  Ovrlp_vld_map = ggplot() +
    geom_spatvector(data = poli_bounds, fill = NA) +
    geom_spatvector(data = mrg_pol_buff_trn, fill = 'white') +
    geom_spatvector(data = mrg_pol_buff_vld, fill = 'darkturquoise') +
    geom_spatvector(data = ovrlp, fill = 'deeppink2')
  } else {
    Ovrlp_vld_map = ggplot() +
      geom_spatvector(data = mrg_pol_buff_trn, fill = 'white') +
      geom_spatvector(data = mrg_pol_buff_vld, fill = 'darkturquoise') +
      geom_spatvector(data = ovrlp, fill = 'deeppink2')
  }
    if(title == TRUE){
    Ovrlp_vld_map = Ovrlp_vld_map + 
                    labs(title = paste0('Train-validation source area overlap'),
                         subtitle = paste0((100 * round(ovrlp_area, digits = 2)),
                                           '% of validation source area overlaps with train source area'))
    }
  
    if(yax == FALSE){
      Ovrlp_vld_map = Ovrlp_vld_map +
        theme(axis.text.y = element_blank())
    }
  
  if(is.null(map_lim) == FALSE){
    Ovrlp_vld_map = Ovrlp_vld_map +xlim(map_lim[1:2]) + ylim(map_lim[3:4])
  }  
  
  
  # remove offending samples
  OvrlpRmv_pol_buff_trn = pol_buff_trn[ -ovrlp_indx ]
  mrg_OvrlpRmv_pol_buff_trn = terra::aggregate(OvrlpRmv_pol_buff_trn)
  OvrlpRmv_ovrlp = terra::intersect(mrg_pol_buff_vld, mrg_OvrlpRmv_pol_buff_trn) # if this prints a warning, the removal worked!
  
  if(is.null(poli_bounds) == FALSE){
  OvrlpRmv_vld_map = ggplot() +
    geom_spatvector(data = poli_bounds, fill = NA) +
    geom_spatvector(data = mrg_OvrlpRmv_pol_buff_trn, fill = 'white') +
    geom_spatvector(data = mrg_pol_buff_vld, fill = 'darkturquoise') +
    geom_spatvector(data = OvrlpRmv_ovrlp, fill = 'deeppink2')
  } else {
    OvrlpRmv_vld_map = ggplot() +
      geom_spatvector(data = mrg_OvrlpRmv_pol_buff_trn, fill = 'white') +
      geom_spatvector(data = mrg_pol_buff_vld, fill = 'darkturquoise') +
      geom_spatvector(data = OvrlpRmv_ovrlp, fill = 'deeppink2') 
  }
  
  if(title == TRUE){
  OvrlpRmv_vld_map = OvrlpRmv_vld_map +
                    labs(title = paste0('Train-validation source area overlap removed'),
                         subtitle = paste0((100 * round((length(ovrlp_indx) / length(pol_buff_trn)), digits = 2)),
                                          '% of train samples removed to eliminate overlap'))
  } 
  
  if(yax == FALSE){
    OvrlpRmv_vld_map = OvrlpRmv_vld_map +
      theme(axis.text.y = element_blank())
  }
  
  if(is.null(map_lim) == FALSE){
    OvrlpRmv_vld_map = OvrlpRmv_vld_map + xlim(map_lim[1:2]) + ylim(map_lim[3:4])
  }  

  
  #grid.arrange(Ovrlp_vld_map, OvrlpRmv_vld_map, nrow = 1)

  return(list(Ovrlp_vld_map, OvrlpRmv_vld_map))
}

  
  #out_plot = arrangeGrob(Ovrlp_vld_map, OvrlpRmv_vld_map, nrow = 1)
  
  #grid::grid.draw(out_plot)

# a function for scatter plots of true vs. predicted cover during cv
# cvr_dat is covr_dat
# cvr_hat is aggregation of predictions during CV
# cvr_true is corresponding aggregation of true cover during CV
CV_scatter = function(cvr_dat, vld_df, fold_itr){
  cv_flds = fold_itr #max(unique(vld_df$fold)) 
  
  #cvr_hat = vld_df[, grep('hat', colnames(xgb_CV_vld_df_all)) ]
  #cvr_true = vld_df[, grep('true', colnames(xgb_CV_vld_df_all))]
  
  cvr_hat = vld_df[, grep('hat', colnames(vld_df)) ]
  cvr_true = vld_df[, grep('true', colnames(vld_df))]
    
  #cvr_hat = cvr_hat[,which(colnames(cvr_hat) != 'fold')]
  #cvr_true = cvr_true[,which(colnames(cvr_true) != 'fold')] 
    
  #scttr_df = as.data.frame(cbind(cvr_hat, cvr_true))
  colnames(cvr_hat) = colnames(cvr_dat[,!c('long', 'lat')])
  colnames(cvr_true) = colnames(cvr_dat[,!c('long', 'lat')])
  
  cvr_hat_scttr = as.data.frame(cvr_hat)
  cvr_hat_scttr_long = as.data.table(reshape2::melt(cvr_hat_scttr, measure.vars = colnames(cvr_hat)))
  
  cvr_true_scttr = as.data.frame(cvr_true)
  cvr_true_scttr_long = as.data.table(reshape2::melt(cvr_true_scttr, measure.vars = colnames(cvr_true)))
  
  #r_sq_cvrs = cv_err_by_cvr %>% group_by(cvr_type) %>% summarise(mean_r_sq = mean(r_sq_perCvr))
  #scttr_r_sq_perCvr = cv_err_by_cvr %>% group_by(cvr_type) %>% summarise(mean_r_sq = mean(r_sq_perCvr))
  
  #scttr_r_sq_perCvr = data.frame(name = colnames(y_hat), r_sq = round(r_sq_cvrs$mean_r_sq, digits = 4))
  
  cv_lms = lapply(c(1:ncol(cvr_true)), function(b){ go = lm(cvr_hat[,b] ~ cvr_true[,b]); return(go) })
  #r_sqs = lapply(lapply(cv_lms, '[[', 1), '[[', 2)
  r_sqs = lapply(cv_lms, function(c){ bn = summary(c); return(bn$r.squared)})
  
  r_sq_perCvr = unlist(r_sqs)
  r_sq = mean(unlist(r_sqs))
  
  ms = lapply(cv_lms, function(d){ d$coefficients[2]})
  bs = lapply(cv_lms, function(d){ d$coefficients[1]})
  
  scttr_plot_df = data.frame('variable' = cvr_true_scttr_long$variable,
                             'pred' = cvr_hat_scttr_long$value,
                             'true' = cvr_true_scttr_long$value)
  
  fact_annos = data.frame(variable = unique(colnames(cvr_true) ),
                          rr = paste0('r^2 = ', round(unlist(r_sq_perCvr), digits = 3)),
                          form = paste0('y = ', round(unlist(ms), digits = 3),
                                        'x + ', round(unlist(bs), digits = 3)))
  
  ggplot(scttr_plot_df, aes(x = true, y = pred)) +
    geom_point() +
    geom_abline() +
    geom_smooth(method = 'lm', formula = y ~ x, se = FALSE) +
    facet_wrap(~factor(variable, levels = colnames(cvr_true))) +
    ylim(0, 1) +
    xlim(0, 1) +
    xlab('Satellite cover') +
    ylab('ML prediction') +
    labs(title = paste0('Satellite vs. ML-predicted cover, ', cv_flds, '-fold cross validation'),
         subtitle = paste0('nrounds = ', 100, '; max_depth = ', xgb_params$max_depth,
                           '; plot based on ', nrow(cvr_true), ' grid cells aggregating ', nrow(cvr_dat), ' assemblages')) +
    geom_text(data = fact_annos, aes(x = 1, y = 0.05, label = rr, hjust = 1)) +
    geom_text(data = fact_annos, aes(x = 1, y = 0, label = form, hjust = 1)) 
}

# plot for CV results within a given region
regional_CV_scatter = function(cvr_dat, vld_df, reg_nam, reg_ext){
  # same initial setup as CV_spatial_accuPlot()
  cv_flds = max(unique(vld_df$fold))
  geo_cols = match(c('cell_id', 'long', 'lat'), colnames(vld_df))
  
  cvr_hat = vld_df[, c(geo_cols, grep('hat', colnames(xgb_CV_vld_df_all))) ]
  cvr_true = vld_df[, c(geo_cols, grep('true', colnames(xgb_CV_vld_df_all))) ] 
  
  #scttr_df = as.data.frame(cbind(cvr_hat, cvr_true))
  cvrs = colnames(cvr_dat[,!c('long', 'lat')])
  colnames(cvr_hat) = c('cell_id', 'long', 'lat', cvrs )
  colnames(cvr_true) = c('cell_id', 'long', 'lat', cvrs )
  
  cvr_dat = cvr_dat[which(cvr_dat$lat < reg_ext[4] & cvr_dat$lat > reg_ext[3] &
                            cvr_dat$long < reg_ext[2] & cvr_dat$long > reg_ext[1]), ]
  
  cvr_hat = cvr_hat[which(cvr_hat$lat < reg_ext[4] & cvr_hat$lat > reg_ext[3] &
                            cvr_hat$long < reg_ext[2] & cvr_hat$long > reg_ext[1]), ]
  
  cvr_true = cvr_true[which(cvr_true$lat < reg_ext[4] & cvr_true$lat > reg_ext[3] &
                            cvr_true$long < reg_ext[2] & cvr_true$long > reg_ext[1]), ]
  
  cvr_hat_scttr = as.data.frame(cvr_hat)
  cvr_hat_scttr_long = as.data.table(reshape2::melt(cvr_hat_scttr, measure.vars = cvrs))
  
  cvr_true_scttr = as.data.frame(cvr_true)
  cvr_true_scttr_long = as.data.table(reshape2::melt(cvr_true_scttr, measure.vars = cvrs))
  
  cv_lms = lapply(which(colnames(cvr_true) %in% cvrs), function(b){ go = lm(cvr_hat[,b] ~ cvr_true[,b]); return(go) })
  #r_sqs = lapply(lapply(cv_lms, '[[', 1), '[[', 2)
  r_sqs = lapply(cv_lms, function(c){ bn = summary(c); return(bn$r.squared)})
  
  r_sq_perCvr = unlist(r_sqs)
  r_sq = mean(unlist(r_sqs))
  
  ms = lapply(cv_lms, function(d){ d$coefficients[2]})
  bs = lapply(cv_lms, function(d){ d$coefficients[1]})
  
  scttr_plot_df = data.frame('variable' = cvr_true_scttr_long$variable,
                             'pred' = cvr_hat_scttr_long$value,
                             'true' = cvr_true_scttr_long$value)
  
  fact_annos = data.frame(variable = cvrs ,
                          rr = paste0('r^2 = ', round(unlist(r_sq_perCvr), digits = 3)),
                          form = paste0('y = ', round(unlist(ms), digits = 3),
                                        'x + ', round(unlist(bs), digits = 3)))

  ggplot(scttr_plot_df, aes(x = true, y = pred)) +
    geom_point() +
    geom_abline() +
    geom_smooth(method = 'lm', formula = y ~ x, se = FALSE) +
    facet_wrap(~factor(variable, levels = cvrs)) +
    ylim(0, 1) +
    labs(title = paste0('True vs. predicted cover in ', reg_nam, ' during ' , cv_flds, '-fold cross validation'),
         subtitle = paste0('nrounds = ', 100, '; max_depth = ', xgb_params$max_depth,
                           '; plot based on ', nrow(cvr_true), ' grid cells aggregating ', nrow(cvr_dat), ' assemblages')) +
    geom_text(data = fact_annos, aes(x = 1, y = 0.05, label = rr, hjust = 1)) +
    geom_text(data = fact_annos, aes(x = 1, y = 0, label = form, hjust = 1)) 
}

# plot for continental-scale accuracy by cover type
# if return_True == TRUE, a second plot will be returned showing true values for each cover tyep
CV_spatial_accuPlot = function(cvr_dat, vld_df, return_True){
  # same initial setup as CV_scatter()
  cv_flds = max(unique(vld_df$fold))
  geo_cols = match(c('cell_id', 'long', 'lat'), colnames(vld_df))
  
  cvr_hat = vld_df[, c(geo_cols, grep('hat', colnames(xgb_CV_vld_df_all))) ]
  cvr_true = vld_df[, c(geo_cols, grep('true', colnames(xgb_CV_vld_df_all))) ] 
  
  #scttr_df = as.data.frame(cbind(cvr_hat, cvr_true))
  cvrs = colnames(cvr_dat[,!c('long', 'lat')])
  colnames(cvr_hat) = c('cell_id', 'long', 'lat', cvrs )
  colnames(cvr_true) = c('cell_id', 'long', 'lat', cvrs )
  
  cvr_hat_scttr = as.data.frame(cvr_hat)
  cvr_hat_scttr_long = as.data.table(reshape2::melt(cvr_hat_scttr, measure.vars = cvrs))
  
  cvr_true_scttr = as.data.frame(cvr_true)
  cvr_true_scttr_long = as.data.table(reshape2::melt(cvr_true_scttr, measure.vars = cvrs))
  
  spatial_scttr = data.frame('cell_id' = cvr_true_scttr_long$cell_id,
                             'long' = cvr_true_scttr_long$long,
                             'lat' = cvr_true_scttr_long$lat,
                             'variable' = cvr_true_scttr_long$variable,
                             'pred' = cvr_hat_scttr_long$value,
                             'true' = cvr_true_scttr_long$value)
  
  
  #y_diff_long = as.data.table(reshape2::melt(y_diff, measure.vars = colnames(y_hout)))
  spatial_scttr$y_diff = abs(spatial_scttr$pred - spatial_scttr$true)
  
  #y_diff_sqr_long = as.data.table(reshape2::melt(y_diff_sqr, measure.vars = colnames(y_hout)))
  spatial_scttr$y_diff_sqr = spatial_scttr$y_diff^2
  
  # hmm, plots would be more expressive if y_diff were rescaled for each cover type
  spatial_scttr = spatial_scttr %>% group_by(variable) %>% mutate(y_diff_scaled = (y_diff - min(y_diff)) / ( max(y_diff) - min(y_diff) ),
                                                                  y_diff_sqr_scaled = (y_diff_sqr - min(y_diff_sqr)) / (max(y_diff_sqr) - min(y_diff_sqr)) )
  
  # make a new spatvect object
  spatial_scttr_vect = terra::vect(spatial_scttr, c('long', 'lat'), crs = 'epsg:4326')
  #spatial_scttr_vect_proj = terra::project(spatial_scttr_vect, 'epsg:102008')
  spatial_scttr_vect_proj = st_transform(sf::st_as_sf(spatial_scttr_vect), 102008)
  spatial_scttr_vect_proj = terra::vect(spatial_scttr_vect_proj)
  
  accu_plot = ggplot() +
                geom_spatvector(data = spatial_scttr_vect_proj, aes(color = spatial_scttr_vect_proj$y_diff_scaled), size = 2 ) +
                scale_color_viridis_c() +
                #geom_spatvector(data = mrg_OvrlpRmv_pol_buff_cv) +
                facet_wrap(~factor(variable, levels = cvrs)) +
                theme(panel.background = element_rect(fill = 'darkgrey')) +
                labs(title = paste0('Prediction absolute error by cover type, ', cv_flds, '-fold cross validation'),
                     #subtitle = paste0('Mean absolute error of predictions across cover types: ', round(mae, digits = 3)),
                     color = paste0('Class', '\n', 'prediction', '\n',  'error'))
  if(return_True == FALSE){
    print(accu_plot)
    }
  
  if(return_True == TRUE){
    tru_plot = ggplot() +
                geom_spatvector(data = spatial_scttr_vect_proj, aes(color = spatial_scttr_vect_proj$true), size = 2 ) +
                scale_color_viridis_c() +
                #geom_spatvector(data = mrg_OvrlpRmv_pol_buff_cv) +
                facet_wrap(~factor(variable, levels = cvrs)) +
                theme(panel.background = element_rect(fill = 'darkgrey')) +
                labs(title = paste0('True cover by cover type'),
                     #subtitle = paste0('Mean absolute error of predictions across cover types: ', round(mae, digits = 3)),
                     color = paste0('Cover', '\n', 'fraction'))
    print(accu_plot)
    print(tru_plot)
  }
}