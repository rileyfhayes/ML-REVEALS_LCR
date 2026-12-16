# new script for calculating SHAP values of final model on modern assemblages

### ------------------------------------------------------------------------------------------------------ ###
### ----------------------------------------------- CONFIG ----------------------------------------------- ###
### ------------------------------------------------------------------------------------------------------ ###
# call packages
  library(xgboost)
  library(iml)

# Load configuration
  source('./Scripts/00_modernPollen_config.R')  
  source('./Scripts/Functions/utils/XGB_covrScale.R')

# set seed
  set.seed(9006)
  
# calculate SHAP values?
  calculate_SHAP = TRUE
  
# path for inputs
  in_path_pol = './Data/ML_inputs/pollen/'
  in_path_cover = paste0('./Data/ML_inputs/buff ', r, 'm/')
  in_path_ML = './Data/ML_outputs/'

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
  
# read final model
  XGB_model_final = readRDS(paste0(in_path_ML, list.files(in_path_ML, pattern = 'xgb_fit_model')))
  
# define features and target
  X = pol_dat[,!c('long', 'lat'), with = FALSE]
  y = covr_dat[,!c('long', 'lat'), with = FALSE]
  
# set up parallel computing for SHAP calculations
  if(calculate_SHAP == TRUE){
    n.cores = parallel::detectCores() - 1
    my.cluster = parallel::makeCluster(n.cores, type = "PSOCK", outfile = 'parallog.txt')
    print(my.cluster)
    
    # register your cluster
    doParallel::registerDoParallel(cl = my.cluster)
    foreach::getDoParRegistered() #check registration
    foreach::getDoParWorkers() #check available registered cores  
  }

### ------------------------------------------------------------------------------------------------------ ###
### ------------------------------------------------ SHAP ------------------------------------------------ ###
### ------------------------------------------------------------------------------------------------------ ### 
# calculate SHAP values
   if(calculate_SHAP == TRUE){
  # this is using package iml
     
     #hmm, try defining this inside parallel oop instead
    #predictor = Predictor$new(XGB_model_final,
     #                         data = as.data.frame(X),
      #                           y = as.data.frame(y),
       #           predict.function = function(model, newdata){
        #                                        preds = predict(model, newdata)
         #                                       preds_rs = t(apply(preds, MARGIN = 1, XGB_covrScale))
          #                           return( preds_rs ) })
    
    shap_len = nrow(X) 
  
  # sample.size = 1000 appears to yield convergent results across independent repeats of calculation
    shap_out = foreach(io = 1:shap_len, .packages = 'iml') %dopar% {
                set.seed(9006) # set seed within each worker
      
                predictor = iml::Predictor$new(XGB_model_final,
                                            data = as.data.frame(X),
                                               y = as.data.frame(y),
                                predict.function = function(model, newdata){
                                                              preds = predict(model, newdata)
                                                              preds_rs = t(apply(preds, MARGIN = 1, XGB_covrScale))
                                                        return( preds_rs ) })
      
                 shapley_io = iml::Shapley$new(predictor, x.interest = as.data.frame(X[io,]), sample.size = 1000)
            
                 long_lat = pol_dat[,c('long', 'lat')][io]
                 long_lat_full = long_lat[rep(seq_len(nrow(long_lat)), (ncol(X) * ncol(y)) ), ]
                 
                 return(cbind(long_lat_full, shapley_io$results))
                }
  shaps = rbindlist(shap_out)
  }
  
# shut down cluster
  if(calculate_SHAP == TRUE){
    parallel::stopCluster(cl = my.cluster) 
  }
  
# save outputs
  if(calculate_SHAP == TRUE){
    saveRDS(shaps, file = paste0('./Data/ML_outputs/xgb_fitmodel_SHAP_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
  }