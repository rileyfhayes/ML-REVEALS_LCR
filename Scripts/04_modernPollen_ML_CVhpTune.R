# perform XGBoost hyperparamter tuning & CV

### ------------------------------------------------------------------------------------------------------ ###
### ----------------------------------------------- CONFIG ----------------------------------------------- ###
### ------------------------------------------------------------------------------------------------------ ###
# call packages
  library(xgboost)

  library(terra)
  library(blockCV)
  library(sp)
  
  library(tidyterra)
  library(gridExtra)

# Load configuration
  source('./Scripts/00_modernPollen_config.R')  
  source('./Scripts/Functions/utils/make_grid.R')
  source('./Scripts/Functions/utils/XGB_covrScale.R')
  source('./Scripts/Functions/utils/plotting/CV_results_plots.R')
  source('./Scripts/Functions/utils/plotting/SHAP_plots.R')

# set seed
  set.seed(9006)

# perform a new instance of CV? Do so if true, or load previous results if false
  perform_CV = TRUE
  
# construct new CV splits for CV?
  # this must be done any time there's a change to ID of pollen records at hand
  # e.g. a new filtering operation removes an assemblage
  new_folds = FALSE
  
# aggregate results of validation to grid rather than site-level?
  gridAgg_results = TRUE
  
# use projected or unprojected grid to aggregate predictions?
  grid_proj = TRUE
  
# perform hyperparameter tuning during CV?
  hp_tune = TRUE
  
# create overlap plots?
  overlap_plt = TRUE
  
# rescale XGBoost predictions so all are bound between 0 and 1?
  rescale_pred = TRUE
  
# define grid for hyperparameter tuning
  # total iterations is product of length of grid elements * CV outer loop folds * CV inner loop folds
  hp_grid = list(max_depth = c(3, 4, 5, 6),
                 gamma = c(0, 0.4, 0.8),
                 eta = c(0.05, 0.15, 0.3, 0.45),
                 min_child_weight = c(1, 3, 5),
                 subsample = c(0.5, 0.75, 1),
                 colsample_bytree = c(0.5, 0.75, 1))
  hp_grid_expand = expand.grid(hp_grid)

# input for political boundaries
  in_path_politic = paste0('./Data/plot_elements/', list.files('./Data/plot_elements/', pattern = 'lat_long'))  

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

# create spatial objects and project
# convert data to spatial object
  pol_dat_vect = terra::vect(pol_dat, c('long', 'lat'), crs = 'epsg:4326')

# project the data
  pol_dat_vect_proj = sf::st_transform(sf::st_as_sf(pol_dat_vect), 102008)
  pol_dat_vect_proj = terra::vect(pol_dat_vect_proj)
  
  pol_buff = terra::buffer(pol_dat_vect_proj, width = r )
  
  # here's grid for spatial aggregation of results
    if(grid_proj == FALSE){
      grid_NA = readRDS(paste0('./Data/aggregation_grid/', list.files('./Data/aggregation_grid/', pattern = 'grid_NA_epsg4326') ))
    } else {
      grid_NA = readRDS(paste0('./Data/aggregation_grid/', list.files('./Data/aggregation_grid/', pattern = 'grid_NA_epsg102008') ))
    }
    
# turn off holdout stuff
  block_size = 200000 # in meters; I liked 200 or 250 km blocks from my exploration script
  
  fold_num = 10 # how many folds you'd like for CV
  
  if(new_folds == FALSE){
    cv_folds = readRDS(paste0('./Data/ML_outputs/', list.files('./Data/ML_outputs/', pattern = 'CV_folds')) )
  } else {
    cv_folds = cv_spatial(x = sf::st_as_sf(pol_dat_vect_proj),
                          k = fold_num, # number of folds
                          hexagon = FALSE, # shape of blocks
                          size = block_size, # use same block size as before
                          iteration = 50, # find evenly dispersed folds
                          progress = FALSE,
                          biomod2 = FALSE,
                          report = TRUE,
                          plot = TRUE)
    
    saveRDS(cv_folds, file = paste0('./Data/ML_outputs/xgb_CV_folds_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
  } 
  
# define features and target
  X = pol_dat[,!c('long', 'lat'), with = FALSE]
  y = covr_dat[,!c('long', 'lat'), with = FALSE]
  
# define ML parameters  
  xgb_params = xgb.params(objective = 'reg:squarederror',
                          multi_strategy = 'multi_output_tree')
  
# set up parallel computing for SHAP calculations during CV
  if(hp_tune == TRUE){
    #n.cores = parallel::detectCores() - 1
    n.cores = 8
    my.cluster = parallel::makeCluster(n.cores, type = "PSOCK", outfile = 'parallog.txt')
    print(my.cluster)
    
    # register your cluster
    doParallel::registerDoParallel(cl = my.cluster)
    foreach::getDoParRegistered() #check registration
    foreach::getDoParWorkers() #check available registered cores  
  }

### ------------------------------------------------------------------------------------------------------ ###
### ------------------------------------------ CROSS-VALIDATION ------------------------------------------ ###
### ------------------------------------------------------------------------------------------------------ ### 
if(perform_CV == TRUE){
# PREALLOCATE ----------------------------------------------------
# preallocate error container for CV
    xgb_CV_vld_df = rep(list(NA, cv_folds$k))
    
  # make one for site-level too. 
    # if aggregation is FALSE, this will just be NAs
    # if aggregation is TRUE, it will preserve site-level predictions
    xgb_CV_vld_site_df = rep(list(NA, cv_folds$k))
  
  # make one for mean error over ALL cover types
    xgb_CV_err =  data.frame(mae = rep(NA, cv_folds$k),
                             rmse = rep(NA, cv_folds$k),
                             r_sq = rep(NA, cv_folds$k))
  
  # make one for mean error OF EACH cover type
    xgb_CV_err_perCvr = rep(list(NA), cv_folds$k)
    
  # make one for best hyperparameters from each CV fold
    # i.e. mean of best hyperparameters discovered across 10 folds of inner loop within each fold
    xgb_best_hyperparams = rep(list(NA), cv_folds$k)
    
# preallocate container for dropMap
    dropMap = rep(list(NA), cv_folds$k)
  
# PERFORM CV ----------------------------------------------------
  cat(paste0('testing CV using block size ', block_size, '\n'))
  
  # create container for xgboost model for each CV fold
    folds = cv_folds
    
    xgb_fold_err = rep(list(NA),  length(folds$folds_list))
    xgb_fold_err_perCvr = rep(list(NA),  length(folds$folds_list))
  
  for(i in 1:length(folds$folds_list)){
    cat(paste0('fitting fold ', i, '\n'))
    
    # ELIMINATE OVERLAP ----------------------------------------------------
      fold_trn_pol = as.matrix( X[ sort(unlist(folds$folds_list[[i]][1]), decreasing = FALSE), ] )
      fold_trn_cvr = as.matrix( y[ sort(unlist(folds$folds_list[[i]][1]), decreasing = FALSE), ] ) 

      fold_vld_pol = X[ sort(unlist(folds$folds_list[[i]][2]), decreasing = FALSE), ]
      fold_vld_cvr = y[ sort(unlist(folds$folds_list[[i]][2]), decreasing = FALSE), ]
      
      fold_trn_buff = pol_buff[ sort(unlist(folds$folds_list[[i]][1]), decreasing = FALSE) ]
      fold_vld_buff = pol_buff[ sort(unlist(folds$folds_list[[i]][2]), decreasing = FALSE) ]
      
      fold_ovrlp_indx = which( terra::is.related(fold_trn_buff, fold_vld_buff, relation = 'intersects') )
    
    # drop the overlapping samples
      reducd_fold_trn_pol = fold_trn_pol[-fold_ovrlp_indx,]
      reducd_fold_trn_cvr = fold_trn_cvr[-fold_ovrlp_indx,]
      
    # make a map
      if(overlap_plt == TRUE){
        ovrlp_map = overlap_map(pol_buff, i, folds)
        
        spat_trn_pol = pol_dat_vect_proj[ sort(unlist(folds$folds_list[[i]][1]), decreasing = FALSE) ]
        spat_DROPtrn_pol = spat_trn_pol[fold_ovrlp_indx]
        
        dropMap[[i]] = ovrlp_map[[2]] +
          geom_spatvector(data = spat_trn_pol[-fold_ovrlp_indx], col = 'black') +
          geom_spatvector(data = spat_DROPtrn_pol, col = 'red') +
          ggtitle('Train/validation overlap eliminated',
                  subtitle = ' Blue = validation.; black w/ white buffer = retained train; red = dropped train')
      }
      
      
    # HYPERPARAMETER TUNING ----------------------------------------------------
          # we here create a new 10-fold split of assemblages within train partition, and apply same overlap-dropping procedure
      if(hp_tune == TRUE){
          tune_locs = pol_dat_vect[ sort(unlist(folds$folds_list[[i]][1]), decreasing = FALSE),] # NOTE: apparently these spatVectors can't be exported to foreach
          tune_locs = tune_locs[-fold_ovrlp_indx,]
          
          tune_locs_proj = pol_dat_vect_proj[ sort(unlist(folds$folds_list[[i]][1]), decreasing = FALSE),]
          tune_locs_proj = tune_locs_proj[-fold_ovrlp_indx,]
          
          tune_folds = cv_spatial(x = sf::st_as_sf(tune_locs_proj),
                                k = fold_num, # number of folds
                                hexagon = FALSE, # shape of blocks
                                size = block_size, # use same block size as before
                                iteration = 50, # find evenly dispersed folds
                                progress = FALSE,
                                biomod2 = FALSE,
                                report = FALSE,
                                plot = FALSE)
          
          # for consistency of notation, define analogous terms for X & y in inner loop
            V = fold_trn_pol # this is equivalent of X in outer loop
            w = fold_trn_cvr # this is equivalent of y in outer loop
            
          # create new buff object
            tune_buff = fold_trn_buff[-fold_ovrlp_indx]  
          
            best_hp_jj = rep(NA, length(tune_folds$folds_list)) # preallocate for row index of best hyperparam combo on each inner fold
            
          # descend into inner loop
          for(jj in 1:length(tune_folds$folds_list)){
            cat(paste0('starting hyperparameter search in inner loop, inner fold ', jj, '\n'))

            # eliminate overlap
              tune_trn_pol = V[ sort(unlist(tune_folds$folds_list[[jj]][1]), decreasing = FALSE), ] 
              tune_trn_cvr = w[ sort(unlist(tune_folds$folds_list[[jj]][1]), decreasing = FALSE), ]  
              
              tune_vld_pol = V[ sort(unlist(tune_folds$folds_list[[jj]][2]), decreasing = FALSE), ]
              tune_vld_cvr = w[ sort(unlist(tune_folds$folds_list[[jj]][2]), decreasing = FALSE), ]
              
              tune_trn_buff = tune_buff[ sort(unlist(tune_folds$folds_list[[jj]][1]), decreasing = FALSE) ]
              tune_vld_buff = tune_buff[ sort(unlist(tune_folds$folds_list[[jj]][2]), decreasing = FALSE) ]
              
              tune_ovrlp_indx = which( terra::is.related(tune_trn_buff, tune_vld_buff, relation = 'intersects') )
            
            # drop overlapping samples
              reducd_tune_trn_pol = tune_trn_pol[-tune_ovrlp_indx,]
              reducd_tune_trn_cvr = tune_trn_cvr[-tune_ovrlp_indx,]
              
            # identify coordinates of assemblages being used for validation during iteration jj
              # needed if gridAgg_results == TRUE, and cannot do it within foreach() because tune_locs (a spatVector) cannot be exported to workers
              tune_vld_coords = as.data.frame(terra::crds(tune_locs[ sort(unlist(tune_folds$folds_list[[jj]][2]), decreasing = FALSE) ] ) )
              colnames(tune_vld_coords) = c('long', 'lat')
              
            # pack grid_NA
              grid_NA_jj = terra::wrap(grid_NA)
              
              jj_hp_sqrerr = foreach(lo = 1:nrow(hp_grid_expand), .packages = c('dplyr', 'xgboost', 'terra', 'sf', 'raster')) %dopar% { 
            
                # prep classifier input INSIDE foreach iteration                       
                  xgb_data_tune = xgboost::xgb.DMatrix(data = reducd_tune_trn_pol,
                                                       label = reducd_tune_trn_cvr)                         
                                       
                # select hyperparameter combination
                  xgb_params_lo = xgboost::xgb.params(objective = 'reg:squarederror',
                                                      multi_strategy = 'multi_output_tree',
                                                      max_depth = hp_grid_expand$max_depth[lo],
                                                      gamma = hp_grid_expand$gamma[lo],
                                                      eta = hp_grid_expand$eta[lo],
                                                      min_child_weight = hp_grid_expand$min_child_weight[lo],
                                                      subsample = hp_grid_expand$subsample[lo],
                                                      colsample_bytree = hp_grid_expand$colsample_bytree[lo])

                # fit a model
                  xgb_model_lo = xgboost::xgb.train(data = xgb_data_tune,
                                                    params = xgb_params_lo,
                                                    nrounds = 100 # just do 100 for now and try early stopping in outer loop
                                                    )
                  
                # predict on validation partition
                  tune_hat = predict(xgb_model_lo, tune_vld_pol)
                  tune_true = as.matrix(tune_vld_cvr)
                  
                # rescale predictions to make minimum prediction zero while maintaining sum-to-one property
                  if(rescale_pred == TRUE){
                    tune_hat_rs = t(apply(tune_hat, MARGIN = 1, XGB_covrScale))
                    tune_hat = tune_hat_rs
                  }
    
                  colnames(tune_hat) = colnames(tune_true)
    
                  # get grid metrics if aggregating results during CV
                    # this is much more concise in inner loop, as less information needs to be saved
                    if(gridAgg_results == TRUE){  
                      grid_NA_jj = terra::unwrap(grid_NA_jj)
                      
                      # need to read in grid_NA here, as it's a non-exportable spatRaster
                      if(grid_proj == FALSE){
                        cell_id = raster::extract(grid_NA_jj, tune_vld_coords)
                        
                      } else {
                        tune_vld_coords_proj =  sf::st_transform(sf::st_as_sf(tune_vld_coords, coords = c('long', 'lat'), crs = 4326), 102008)
                        
                        cell_id = raster::extract(grid_NA_jj, tune_vld_coords_proj)
                        cell_id = cell_id$lyr.1
                      }
                      
                      tune_cvrcols = colnames(tune_true)
                      
                      tune_hat = data.table::as.data.table(cbind(cell_id, tune_hat))
                      tune_true = data.table::as.data.table(cbind(cell_id, tune_true))
                      
                      tune_hat_agg = tune_hat %>% group_by(cell_id) %>% mutate(across(tune_cvrcols[1]:tune_cvrcols[length(tune_cvrcols)], mean))
                      tune_hat_agg = tune_hat_agg %>% group_by_at(c('cell_id', tune_cvrcols)) %>% summarise(.groups = 'drop_last')
                      
                      tune_true_agg = tune_true %>% group_by(cell_id) %>% mutate(across(tune_cvrcols[1]:tune_cvrcols[length(tune_cvrcols)], mean))
                      tune_true_agg = tune_true_agg %>% group_by_at(c('cell_id', tune_cvrcols)) %>% summarise(.groups = 'drop_last')
                      
                      tune_hat = as.matrix( tune_hat_agg[, tune_cvrcols] )
                      tune_true = as.matrix( tune_true_agg[, tune_cvrcols] )
                    }
                  
                  # calculate error metrics 
                    tune_diff = abs(tune_hat - tune_true)
                    tune_diff_sqr = abs(tune_hat - tune_true)^2
                 
                    tune_mse_perCvr = apply(tune_diff_sqr, MARGIN = 2, mean)
                    tune_mse = mean(tune_mse_perCvr) # this is mean across cover types per assemblage. 
                    
                    tune_mse
              }
              
              tune_hp_jj = unlist(jj_hp_sqrerr)
              best_hp_jj[jj] = which(tune_hp_jj == min(tune_hp_jj))
          } 
        # save hyperparameter info from iteration i
          saveRDS(tune_folds, file = paste0('./Data/ML_outputs/hyperparameter_tuning/fold',i,'_tuning_grid_',format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds') )
          saveRDS(best_hp_jj, file = paste0('./Data/ML_outputs/hyperparameter_tuning/fold',i,'_optimal_hyperparms_',format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))    
      }
      
  # FIT WITH BEST FOLD HYPERPARAMETERS ----------------------------------------------------  
    # identify average of best hyperparameters from inner loop
      if(hp_tune == TRUE){
        xgb_fold_best_hp = c(xgb_params, colMeans(hp_grid_expand[ best_hp_jj, ]) ) # best_hp_jj should be the 10 best hyperparameter combinations from inner loop
          # round the means
            xgb_fold_best_hp$max_depth = as.integer(round(xgb_fold_best_hp$max_depth, digits = 0))
            xgb_fold_best_hp$gamma = round(xgb_fold_best_hp$gamma, digits = 1)
            xgb_fold_best_hp$eta = round(xgb_fold_best_hp$eta, digits = 2)
            xgb_fold_best_hp$min_child_weight = as.integer(round(xgb_fold_best_hp$min_child_weight, digits = 0))
            xgb_fold_best_hp$subsample = round(xgb_fold_best_hp$subsample, digits = 2)
            xgb_fold_best_hp$colsample_bytree = round(xgb_fold_best_hp$colsample_bytree, digits = 2)
      } else {
        xgb_fold_best_hp =   xgb_params
      }
      
    # prep classifier input
      xgb_data_k = xgb.DMatrix(data = reducd_fold_trn_pol,
                               label = reducd_fold_trn_cvr)  
    # fit a model
      xgb_model_k = xgb.train(data = xgb_data_k,
                              params = xgb_fold_best_hp,
                              nrounds = 100,
                              print_every_n = 1)
      
    # predict on validation partition
      y_hat = predict(xgb_model_k, fold_vld_pol)
      y_true = as.matrix(fold_vld_cvr)
      
    # rescale predictions to make minimum prediction zero while maintaining sum-to-one property
      if(rescale_pred == TRUE){
        y_hat_rs = t(apply(y_hat, MARGIN = 1, XGB_covrScale))
        y_hat = y_hat_rs
      }

    # create object for outputs
        vld_coords = covr_dat[ sort(unlist(folds$folds_list[[i]][2]), decreasing = FALSE), c('long', 'lat'), with = FALSE ]
        colnames(y_hat) = paste0(colnames(y_true), '_hat')
        colnames(y_true) = paste0(colnames(y_true), '_true')
        vld_df = cbind(vld_coords, y_true, y_hat)
        
      if(gridAgg_results == TRUE){        
        
        if(grid_proj == FALSE){
          cell_id = raster::extract(grid_NA, vld_coords)
        } else {
          vld_coords_proj =  sf::st_transform(sf::st_as_sf(vld_coords, coords = c('long', 'lat'), crs = 4326), 102008)
          
          cell_id = raster::extract(grid_NA, vld_coords_proj)
          cell_id = cell_id$lyr.1
        }

        vld_df = cbind(cell_id, vld_df)
        
        vld_df_cvrCols = colnames(vld_df) [!(colnames(vld_df) %in% c('cell_id', 'long', 'lat')) ]
        vld_df_cvrCols = colnames(vld_df) [!(colnames(vld_df) %in% c('cell_id')) ]
      
        vld_df_agg = vld_df %>% group_by(cell_id) %>% mutate(across(vld_df_cvrCols[1]:vld_df_cvrCols[length(vld_df_cvrCols)], mean))
        vld_df_agg = vld_df_agg %>% group_by_at(c('cell_id', vld_df_cvrCols)) %>% summarise(.groups = 'drop_last')
      
        y_hat = as.matrix( vld_df_agg[, vld_df_cvrCols[ grep('hat', vld_df_cvrCols)] ] )
        y_true = as.matrix( vld_df_agg[, vld_df_cvrCols[ grep('true', vld_df_cvrCols)] ] )
        vld_df_out = vld_df_agg
        vld_df_site = vld_df
      } else {
      vld_df_out = as.data.frame(NA)
      vld_df_site = vld_df
    }
        
    # calculate error metrics at site-level  
      y_diff = abs(y_hat - y_true)
      y_diff_sqr = abs(y_hat - y_true)^2
      
      mae_perCvr = apply(y_diff, MARGIN = 2, mean)
      mae = mean(mae_perCvr)
      
      mse_perCvr = apply(y_diff_sqr, MARGIN = 2, mean)
      mse = mean(mse_perCvr)
      
      rmse_perCvr = sqrt(mse_perCvr)
      rmse = sqrt(mse)
    
      cv_lms = lapply(c(1:ncol(y_hat)), function(b){ go = lm(y_hat[,b] ~ y_true[,b]); return(go) })
      r_sqs = lapply(cv_lms, function(c){ bn = summary(c); return(bn$r.squared)})
    
      r_sq_perCvr = unlist(r_sqs)
      r_sq = mean(unlist(r_sqs))
      
      # save outputs
      errs = as.data.frame(cbind(mae, rmse, r_sq))
      errs_perCvr = as.data.frame(cbind(mae_perCvr, rmse_perCvr, r_sq_perCvr))
      errs_perCvr$cvr_type = names(covr_dat[,!c('long','lat')])
      
      xgb_best_hyperparams[[i]] = xgb_fold_best_hp
      
      xgb_CV_vld_df[[i]] = vld_df_out
      xgb_CV_vld_site_df[[i]] = vld_df_site
    
      xgb_CV_err[i, c('mae', 'rmse', 'r_sq')] = errs
      xgb_CV_err_perCvr[[i]] = errs_perCvr
  }
    
  # shut down cluster
    if(hp_tune == TRUE){
      parallel::stopCluster(cl = my.cluster) 
    }
 
  # aggregate results
    xgb_CV_vld_df_all = as.data.frame(rbindlist(xgb_CV_vld_df))
    xgb_CV_vld_df_all$fold = sort( rep( c(1:length(folds$folds_list)), times = unlist(lapply(xgb_CV_vld_df, nrow)) ) )
    
      # get means of cell-level spatially-aggregated predictions across CV folds (recall that grid_NA != h-block grid defined by cv_spatial function)
        # note that this filtering is done AFTER error metrics have been captured for each CV fold
        xgb_CV_vld_df_all = xgb_CV_vld_df_all %>% group_by(cell_id) %>% summarise(across(Bare_true:STS_hat, ~mean(.)))
     
    xgb_CV_vld_site_df_all = as.data.frame(rbindlist(xgb_CV_vld_site_df))
    xgb_CV_vld_site_df_all$fold = sort( rep( c(1:length(folds$folds_list)), times = unlist(lapply(xgb_CV_vld_site_df, nrow)) ) )
    
    xgb_CV_err$fold = c(1:length(folds$folds_list))
    
    xgb_best_hyperparams_all = rbindlist(xgb_best_hyperparams)
    
    xgb_CV_err_perCvr = as.data.frame(rbindlist(xgb_CV_err_perCvr))
    xgb_CV_err_perCvr$fold = sort( rep( c(1:length(folds$folds_list)), times = length(names(covr_dat[,!c('long','lat')]))) )
    
  # save ML outputs for later use 
    saveRDS(xgb_CV_vld_df_all, file = paste0('./Data/ML_outputs/xgb_CV_vld_df_all_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
    saveRDS(xgb_CV_vld_site_df_all, file = paste0('./Data/ML_outputs/xgb_CV_vld_site_df_all_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
    saveRDS(xgb_CV_err, file = paste0('./Data/ML_outputs/xgb_CV_err_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
    saveRDS(xgb_CV_err_perCvr, file = paste0('./Data/ML_outputs/xgb_CV_err_perCvr_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
   
    
    if(hp_tune == TRUE){
      saveRDS(xgb_best_hyperparams, file = paste0('./Data/ML_outputs/xgb_best_hyperparams', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
    }
    
    if(overlap_plt == TRUE){
      saveRDS(dropMap, file = paste0('./Data/ML_outputs/xgb_CV_dropMap_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
    }
    
}
  
### ------------------------------------------------------------------------------------------------------ ###
### -------------------------------------------- FINAL MODEL --------------------------------------------- ###
### ------------------------------------------------------------------------------------------------------ ###  
# now that cross validation has finished, fit a final model to all the data using the optimal hyperparameters (if found)
# this is the model to be deployed when reconstructing past land cover
  
  xgb_data_final = xgb.DMatrix(data = as.matrix(X),
                               label = as.matrix(y))  
  
# determine average hyperparameters across cv to be used for fitting of final model
  xgb_best_hyperparams_all_avg = colMeans(xgb_best_hyperparams_all[,max_depth:colsample_bytree])
  
  xgb_best_hyperparams_all_avg['max_depth'] = as.integer(round(xgb_best_hyperparams_all_avg['max_depth'], digits = 0))
  xgb_best_hyperparams_all_avg['gamma'] = round(xgb_best_hyperparams_all_avg['gamma'], digits = 1)
  xgb_best_hyperparams_all_avg['eta'] = round(xgb_best_hyperparams_all_avg['eta'], digits = 2)
  xgb_best_hyperparams_all_avg['min_child_weight'] = as.integer(round(xgb_best_hyperparams_all_avg['min_child_weight'], digits = 0))
  xgb_best_hyperparams_all_avg['subsample'] = round(xgb_best_hyperparams_all_avg['subsample'], digits = 2)
  xgb_best_hyperparams_all_avg['colsample_bytree'] = round(xgb_best_hyperparams_all_avg['colsample_bytree'], digits = 2)
  xgb_best_hyperparams_all_avg = c(xgb_params, xgb_best_hyperparams_all_avg)
  
  if(hp_tune == TRUE){
    saveRDS(xgb_best_hyperparams_all_avg, file = paste0('./Data/ML_outputs/xgb_final_fit_hyperparams_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
  }
  
# fit the final model  
  xgb_model_final = xgb.train(data = xgb_data_final,
                              #params = xgb_fold_best_hp, 07/03/26: DON'T just use the most recent
                              params = xgb_best_hyperparams_all_avg,
                              nrounds = 100,
                              print_every_n = 1)  
  
  saveRDS(xgb_model_final, file = paste0('./Data/ML_outputs/xgb_fit_model_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
  