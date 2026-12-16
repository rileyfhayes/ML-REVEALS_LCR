# question here: how does rank-ordering of taxa differ between empirical and independent calculation of SHAP scores?
  # can't directly compare to previous shap values calculated with iml, b/c those involved no grouping
# remember, upper hard limit of groups is ~50

### ------------------------------------------------------------------------------------------------------ ###
### ----------------------------------------------- CONFIG ----------------------------------------------- ###
### ------------------------------------------------------------------------------------------------------ ###
# call packages
  library(xgboost)
  library(shapr)

# Load configuration
  source('./Scripts/00_modernPollen_config.R')  
  source('./Scripts/Functions/utils/XGB_covrScale.R')
  source('./Scripts/Functions/utils/plotting/SHAP_plots.R')

# set seed
  set.seed(9006)
  
# calculate SHAP values?
  calculate_SHAP = TRUE
    
# path for inputs
  in_path_pol = './Data/ML_inputs/pollen/'
  in_path_cover = paste0('./Data/ML_inputs/buff ', r, 'm/')
  in_path_ML = './Data/ML_outputs/'
  in_path_politic = paste0('./Data/plot_elements/', list.files('./Data/plot_elements/', pattern = 'lat_long'))
  
# path for shapr outputs
  out_dir = './Data/ML_outputs/shapr_SHAP/'
  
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
  covrs = c('Bare', 'Herbaceous', 'MossLichen', 'Shrub', 'Evergreen', 'Summergreen') # same order as ml model outputs
    
# remove assemblages from pollen data for which cover calculations failed
  pol_dat = right_join(pol_dat, covr_dat[,c('long', 'lat'), with = FALSE], by = c('long', 'lat'))
    
# read your PFTs
  shapr_groups = read.csv('./Data/surface_pollen/shapr_groups.csv')
  shapr_groups = split(x = shapr_groups$taxon, f = shapr_groups$group_for_SHAP)

# read final model
  XGB_model_final = readRDS(paste0(in_path_ML, list.files(in_path_ML, pattern = 'xgb_fit_model')))
    
# define features and target
  # note that these MUST be data frames for shapr::explain()
  X = as.data.frame(pol_dat[,!c('long', 'lat'), with = FALSE])
  y = as.data.frame(covr_dat[,!c('long', 'lat'), with = FALSE])
    
# split data into chunks
    chunkr = (seq_len(nrow(X)) - 1) %/% 100
    X_chunks = split(X, chunkr)
    X_locs = split(pol_dat, chunkr)
    
# set up parallel shap calculations
  if(calculate_SHAP == TRUE){
      n.cores = 8
      my.cluster = parallel::makeCluster(n.cores, type = "PSOCK", outfile = 'parallog.txt')
      print(my.cluster)
        
    # register your cluster
      doParallel::registerDoParallel(cl = my.cluster)
      foreach::getDoParRegistered() #check registration
      foreach::getDoParWorkers() #check available registered cores  
    }
      
### ------------------------------------------------------------------------------------------ ###
### ------------------------------------------ SHAP ------------------------------------------ ###
### ------------------------------------------------------------------------------------------ ### 
if(calculate_SHAP == TRUE){
  for(mo in 1:length(X_chunks)){
    
    X_to_explain = X_chunks[[mo]]
    Xlocs_to_explain = X_locs[[mo]]
    
    # calculate SHAPs
    all_shaps_out = foreach(i = 1:length(covrs), .packages = c('shapr', 'dplyr', 'tidyr', 'data.table')) %dopar% { 
          set.seed(9006) # set seed within each worker
      
        # prediction function for SHAP calculations
          my_predict = function(model, newdata) {
            
            preds = predict(model, newdata)
            preds_rs = t(apply(preds, MARGIN = 1, XGB_covrScale)) # rescale to sum to 1
            
            return( preds_rs[, i] )
          }
        
        focal_phi = colMeans(y)[i]
        covr_name = covrs[i] # note: order of covrs matches order of colMeans(y)
        n_samps = nrow(X_to_explain)
        
        target_shap = shapr::explain(
                            model = XGB_model_final,
                            x_train = X, 
                            x_explain = X_to_explain,
                            approach = "empirical",
                            predict_model = my_predict,
                            iterative = TRUE,
                            group = shapr_groups,
                            phi0 = focal_phi
                          )
        
        #format outputs to match those from iml
              #coords = left_join(X_to_explain, Xlocs_to_explain, by = colnames(X_to_explain)) %>%
                 #       select(long, lat)
              
              locs = data.frame(explain_id = c(1:n_samps),
                                long = Xlocs_to_explain$long,
                                lat = Xlocs_to_explain$lat)
  
          # shap values & sd 
              phi = target_shap$shapley_values_est %>%
                        select(!none) %>%
                        pivot_longer(cols = names(shapr_groups),
                                     names_to = 'feature',
                                     values_to = 'phi')
              
              phi.var = target_shap$shapley_values_sd %>%
                          select(!none) %>%
                          pivot_longer(cols = names(shapr_groups),
                                       names_to = 'feature',
                                       values_to = 'phi.var')
              
          # sample abundances, aggregated to grouping list
              samp_abund_list = lapply(shapr_groups,
                                   function(io){ if(is.null( ncol(X_to_explain[1:n_samps,io]) )){
                                                    samp_sums = X_to_explain[1:n_samps,io]
                                                   } else {
                                                    samp_sums = rowSums(X_to_explain[1:n_samps,io]) }
                                                  return(samp_sums)
                                                })
              
            # for consistency with iml outputs, make this a character with feature name and '='
              samp_abund = as.data.frame(do.call(cbind, samp_abund_list))
              samp_abund$explain_id = c(1:n_samps)
              samp_abund = samp_abund %>%
                                  pivot_longer(cols = names(shapr_groups),
                                                       names_to = 'feature',
                                                       values_to = 'feature.value') %>%
                                  mutate(feature.value = paste0(feature, '=', feature.value) )
        
        
         # assemble output object
          shap_out = locs %>%
                      left_join(., phi, by = 'explain_id' ) %>%
                      left_join(phi.var, by = c('explain_id', 'feature')) %>%
                      left_join(samp_abund, by = c('explain_id', 'feature')) %>%
                      mutate(class = covr_name) %>%
                      select(long, lat, feature, class, phi, phi.var, feature.value)
          
          shap_out = data.table(shap_out)
          
      # save raw shapr output in output object    
        list_shap_out = list(target_shap, shap_out)
        names(list_shap_out) = c('raw_shapr_out', 'shapr_out_table')
        
        list_shap_out
    }
    
    saveRDS(all_shaps_out, file = paste0(out_dir, 'shaprSHAPs_polChunk_', mo, '_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
  }
}  
    
# shut down cluster
  if(calculate_SHAP == TRUE){
      parallel::stopCluster(cl = my.cluster) 
    }
      