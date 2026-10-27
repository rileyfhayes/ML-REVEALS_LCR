# some functions to make plots of SHAP scores for ML land cover model
# all these are expect a Shapley$results object from iml package as input

# shap_list is a list of Shapley$results, with one item per CV fold
# covr_fram is covr_dat
# plot cut is the percentile of SHAP value to use as cutoff for plotting
# curr_cvr a cover class of interest

SHAP_beeswarm = function(shap_list, covr_fram, plot_cut,
                         curr_cvr = NULL, global_color = TRUE,
                         alph = 1, jttr = 0.2,
                         shorten_names = FALSE){
# set up for plotting
  cvrs = colnames(covr_fram[,!c('long', 'lat')])
    
  if('list' %in% class(shap_list)){
    shap_plot_df = rbindlist(shap_list)
  } else if('data.frame' %in% class(shap_list)){ # this should catch data.tables
    shap_plot_df = as.data.table(shap_list)
  }
  
  shap_plot_df = shap_plot_df %>% group_by(class, feature) %>% mutate(Mean_phi = mean(abs(phi)))
  levels(shap_plot_df$class) = cvrs
  shap_plot_df$feature = as.factor(shap_plot_df$feature)
  feat_vals = as.numeric(sapply(strsplit(shap_plot_df$feature.value, '='), '[[',2 ))
  shap_plot_df$feature.value = feat_vals
  
  if(shorten_names == TRUE){
    shap_plot_df$feature = factor(paste0(substr(shap_plot_df$feature, 1, 10), '.'))
  }
  
# if a specific cover class of interest is provided, just output that    
if(is.null(curr_cvr) == FALSE){
  curr_bees_df = shap_plot_df %>% filter(class == curr_cvr) 
  curr_bees_df = curr_bees_df[curr_bees_df$Mean_phi >= quantile(curr_bees_df$Mean_phi, plot_cut),] # idk why putting this filter in line above doesn't work
  curr_bees_df = curr_bees_df %>% group_by(feature) %>% mutate(feature.value.scaled = (feature.value - min(feature.value)) / (max(feature.value) - min(feature.value)) )

  out_plot = ggplot(curr_bees_df, aes(y = forcats::fct_reorder(feature, Mean_phi), x = phi, color = log(feature.value.scaled))) +
              geom_jitter(height = jttr, alpha = alph) +
              scale_color_viridis_c(option = 'inferno') +
              geom_vline(xintercept = 0) +
              ylab('taxon') +
              xlab('SHAP score (prediction modification relative to mean)') +
              labs(title = paste0('Taxon impact on predictions, cover class: ', curr_cvr)) +
              theme(panel.background = element_rect(fill = 'grey80')) 
  return(out_plot)
}
  
# if no class of interest is provided, create separate plots for each class
if(is.null(curr_cvr) == TRUE){
  
# set a universal lower bound to color scale 
  # to maximize expressiveness of plots, this should consider only what remains AFTER plot_cut
  if(global_color == TRUE){
    color_end = lapply(cvrs, function(cv){
      cb_df = shap_plot_df %>% filter(class == cv);
      cb_df = cb_df[cb_df$Mean_phi >= quantile(cb_df$Mean_phi, plot_cut),]
      min_feat = min(cb_df$feature.value[which(cb_df$feature.value > 0)])
      return(min_feat)
    })
    
    color_end = min(unlist(color_end))
  } 
  
plts = rep(list(NA), length(cvrs))  
  
  for(cc in c(1:length(cvrs)) ){
    curr_bees_df = shap_plot_df %>% filter(class == cvrs[cc])
    curr_bees_df = curr_bees_df[curr_bees_df$Mean_phi >= quantile(curr_bees_df$Mean_phi, plot_cut),]
    
    if(global_color == FALSE){
      curr_bees_df = curr_bees_df %>% group_by(feature) %>% mutate(feature.value.scaled = (feature.value - min(feature.value)) / (max(feature.value) - min(feature.value)) )
    } else {
      curr_bees_df = curr_bees_df %>% group_by(feature) %>% mutate(feature.value.scaled = (feature.value - color_end) / (max(feature.value) - color_end) )
    }
    
    plts[[cc]] = ggplot(curr_bees_df, aes(y = forcats::fct_reorder(feature, Mean_phi), x = phi, color = log(feature.value.scaled))) +
                  geom_jitter(height = jttr, alpha = alph) +
                  scale_color_viridis_c(option = 'inferno') +
                  geom_vline(xintercept = 0) +
                  ylab('taxon') +
                  xlab('SHAP score') +
                  labs(title = paste0(cvrs[cc]),
                       color = paste0('log', '\n', 'relative', '\n', 'abundance')) +
                  theme(panel.background = element_rect(fill = 'gray80')) 
    }
  
  return(plts)
  }  
}

# here's a function to make a dependence plot between abundance of a pollen type and its SHAP scores
# you can enter another taxon name to color points by abundance of that taxon - useful for evaluating interactions
SHAP_depend = function(shap_list, covr_fram, focal_txn, curr_cvr = NULL, intr_txn = NULL, point_alpha = 1){
# set up for plotting
  cvrs = colnames(covr_fram[,!c('long', 'lat')])
  
  if('list' %in% class(shap_list)){
    shap_plot_df = rbindlist(shap_list)
  } else {
    shap_plot_df = shap_list
  }
  
  shap_plot_df = shap_plot_df %>% group_by(class, feature) %>% mutate(Mean_phi = mean(abs(phi)))
  levels(shap_plot_df$class) = cvrs
  shap_plot_df$feature = as.factor(shap_plot_df$feature)
  feat_vals = as.numeric(sapply(strsplit(shap_plot_df$feature.value, '='), '[[',2 ))
  shap_plot_df$feature.value = feat_vals
  
  # case #1: examine all cover types at once and do not color points
    if(is.null(curr_cvr) == TRUE & is.null(intr_txn) == TRUE){
      plts = rep(list(NA), length(cvrs))  
      
      for(cc in c(1:length(cvrs)) ){
        curr_dep_df = shap_plot_df %>% filter(feature == focal_txn, class == cvrs[cc])

        plts[[cc]] = ggplot(curr_dep_df, aes(y = phi, x = feature.value)) +
          geom_point(alpha = point_alpha) +
          geom_hline(yintercept = 0) +
          ylab('SHAP score') +
          xlab('Abundance') +
          labs(title = paste0(cvrs[cc])) +
          theme(panel.background = element_rect(fill = 'gray80')) 
      }
      
      focal_txn_titl = stringr::str_to_title(focal_txn)
      nCol = floor(sqrt( length(cvrs) ))
      do.call('grid.arrange', c(plts, ncol = nCol, top = paste0(focal_txn_titl, ' abundance vs. SHAP score') ))
  
    }
  
  # case #2: examine all cover types at once and color points by another taxon's abundance
    if(is.null(curr_cvr) == TRUE & is.null(intr_txn) == FALSE){
      plts = rep(list(NA), length(cvrs))  
      
      for(cc in c(1:length(cvrs)) ){
        curr_dep_df = shap_plot_df %>% filter(feature == focal_txn, class == cvrs[cc])
        intr_dep_df = shap_plot_df %>% filter(feature == intr_txn, class == cvrs[cc])
        curr_dep_df = curr_dep_df %>% mutate(intr_feature_val = intr_dep_df$feature.value)
        
        plts[[cc]] = ggplot(curr_dep_df, aes(y = phi, x = feature.value, color = log(intr_feature_val))) +
          geom_point(alpha = point_alpha) +
          scale_color_viridis_c(option = 'plasma') +
          geom_hline(yintercept = 0) +
          ylab('SHAP score') +
          xlab('Abundance') +
          labs(title = paste0(cvrs[cc]),
               color = paste0('Log(', '\n', intr_txn, '\n', 'abundance)')) +
          theme(panel.background = element_rect(fill = 'gray80')) 
      }
      
      focal_txn_titl = stringr::str_to_title(focal_txn)
      nCol = floor(sqrt( length(cvrs) ))
      do.call('grid.arrange', c(plts, ncol = nCol, top = paste0(focal_txn_titl, ' abundance vs. SHAP score') ))
    }
}

# plot of SHAP values throughout space for a taxon
# 08/17/26 UPDATE: this is very slow for making many plots at once due to the string split operation
  # operation is necessary to create an abundance column in shap_list object
  # solution is to add a setting indicating whether string split has already been performed on shap_list
    # if shap_strsplit == FALSE, function will not perform the string split internally

  spatial_SHAP = function(shap_list, covr_fram, vld_df,
                          focal_txn, focal_cvr,
                          shap_strsplit = FALSE,
                          alph = 1){
    
    if('list' %in% class(shap_list)){
      shap_plot_df = rbindlist(shap_list)
      txns = unique(shap_list[[1]]$feature)
    } else if('data.frame' %in% class(shap_list)){ # this should catch data.tables
      shap_plot_df = as.data.table(shap_list)
      shap_list = c()
      txns = unique(shap_plot_df$feature)
    }
    
    # set up for plotting
    cvrs = colnames(covr_fram[,!c('long', 'lat')])
    focal_txn_titl = stringr::str_to_title(focal_txn)
    
    shap_plot_df = shap_plot_df %>% group_by(class, feature) %>% mutate(Mean_phi = mean(abs(phi)))
    levels(shap_plot_df$class) = cvrs
    shap_plot_df$feature = as.factor(shap_plot_df$feature)
    
    if(shap_strsplit == TRUE){
      feat_vals = as.numeric(sapply(strsplit(shap_plot_df$feature.value, '='), '[[',2 ))
      shap_plot_df$feature.value = feat_vals
    }
    
    # log abundance color scale will break for a 'singleton' taxon (i.e. nonzero abundance at only one site)
     # to fix this, get minimum nonzero abundance among all taxa in entire dataset, and use that as lower scale bound
    singletons = nrow(unique(shap_plot_df[(shap_plot_df$feature.value) > 0 & shap_plot_df$feature == focal_txn, c('long','lat')]))
    
    if(singletons == 1){
      singleton_min = log(min(shap_plot_df$feature.value[(shap_plot_df$feature.value) > 0] ))
    }
    
    tmp = left_join(shap_plot_df, vld_df, join_by('long', 'lat'))
    tru_col = grep(paste0(focal_cvr, '_true'), colnames(tmp))
    hat_col = grep(paste0(focal_cvr, '_hat'), colnames(tmp))

    shap_plot_df$true = tmp[[tru_col]] 
    shap_plot_df$pred = tmp[[hat_col]]
    
    tmp = c()
    
    shap_plot_df$err = abs(shap_plot_df$true - shap_plot_df$pred)
    shap_plot_df$sqr_err = abs(shap_plot_df$err)^2
    
    shap_plot_df = shap_plot_df %>% filter(feature == focal_txn, class == focal_cvr)
    
    # make a new spatvect object
    spatial_shap_vect = terra::vect(shap_plot_df, c('long', 'lat'), crs = 'epsg:4326')
    
    spatial_shap_vect_proj = st_transform(sf::st_as_sf(spatial_shap_vect), 102008)
    spatial_shap_vect_proj = terra::vect(spatial_shap_vect_proj)
    spatial_shap_vect = c()
    
    # make plots
    focal_cvr_title = focal_cvr
    
    if(focal_cvr == 'ETS'){
      focal_cvr_title = 'Evergreen'
    }
    
    if(focal_cvr == 'STS'){
      focal_cvr_title = 'Summergreen'
    }
    
    # first plot w/ colors as SHAP score
    scal_bound = max(c(abs(min(spatial_shap_vect_proj$phi)), abs(max(spatial_shap_vect_proj$phi)) ))
    scal_limit = c(-scal_bound, scal_bound)
    
    spatial_dir_plot = ggplot() +
      geom_spatvector(data = spatial_shap_vect_proj, aes(color = spatial_shap_vect_proj$phi,
                                                         size = abs(spatial_shap_vect_proj$phi)),
                      alpha = alph) +
      scale_color_continuous(palette = 'BrBG', limits = scal_limit) +
      labs(title = paste0(focal_txn_titl, ' SHAP score for ', focal_cvr),
           subtitle = paste0('Points sized by ', focal_txn_titl, ' SHAP score for ', focal_cvr_title),
           size = paste0('abs(SHAP', '\n', 'score)'),
           color = paste0('SHAP', '\n', 'score'))
    
    
    # second plot w/ colors as taxon abundance  
    spatial_abund_plot = ggplot() +
      geom_spatvector(data = spatial_shap_vect_proj, aes(color = log(spatial_shap_vect_proj$feature.value),
                                                         size = abs(spatial_shap_vect_proj$phi)),
                      alpha = alph) +
      scale_color_viridis_c(option = 'inferno') +
      {if(singletons == 1) scale_color_viridis_c(option = 'inferno', limits = c(singleton_min, max(log(spatial_shap_vect_proj$feature.value))) )} +
      labs(title = paste0(focal_txn_titl, ' abundance'),
           subtitle = paste0('Points sized by ', focal_txn_titl, ' SHAP score for ', focal_cvr_title),
           size = paste0('abs(SHAP', '\n', 'score)'),
           color = paste0('log abundance'))
    
    
    # third plot w/ colors as cover prediction
    spatial_pred_plot = ggplot() +
      geom_spatvector(data = spatial_shap_vect_proj, aes(color = spatial_shap_vect_proj$pred,
                                                         size = abs(spatial_shap_vect_proj$phi)),
                      alpha = alph) +
      scale_color_viridis_c() +
      labs(title = paste0('Predicted ', focal_cvr, ' cover'),
           subtitle = paste0('Points sized by ', focal_txn_titl, ' SHAP score for ', focal_cvr_title),
           size = paste0('abs(SHAP', '\n', 'score)'),
           color = paste0('Cover', '\n', 'fraction'))
    
    # fourth plot w/ colors as cover prediction error
    spatial_err_plot = ggplot() +
      geom_spatvector(data = spatial_shap_vect_proj, aes(color = spatial_shap_vect_proj$err,
                                                         size = abs(spatial_shap_vect_proj$phi)),
                      alpha = alph) +
      scale_color_continuous(palette = 'Reds') +
      labs(title = paste0(focal_cvr, ' prediction error'),
           subtitle = paste0('Points sized by ', focal_txn_titl, ' SHAP score for ', focal_cvr_title),
           size = paste0('abs(SHAP', '\n', 'score)'),
           color = paste0('Prediction', '\n', 'error'))
    
    # return plots
    plots = list(spatial_abund_plot, spatial_dir_plot, spatial_pred_plot, spatial_err_plot)
    return(plots)
    
  }