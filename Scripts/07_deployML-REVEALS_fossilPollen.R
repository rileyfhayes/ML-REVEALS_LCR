# here's a script for deploying on fossil pollen records both REVEALS and an XGBoost model previously fit to surface pollen data
# this one is SPECIFICALLY for Crystal Lake / Kylen Lake comparison. See other directory for full North American fossil pollen deployment

### ------------------------------------------------------------------------------------------------------ ###
### ------------------------------------------------ CONFIG ---------------------------------------------- ###
### ------------------------------------------------------------------------------------------------------ ###
# call packages
  library(xgboost)

  library(ggplot2)
  library(dplyr)
  library(reshape2)
  library(data.table)
  
# Load configuration
  source('./Scripts/00_modernPollen_config.R') 
  source('./Scripts/Functions/REVEALS/REVEALSinR_main.R')
  source('./Scripts/Functions/utils/XGB_covrScale.R')

# save ML predictions?
  save_ML_pred = FALSE
  
# save REVEALS predictions?
  save_REVEALS_pred = FALSE

# path for inputs
  in_path_fossil_pol = './Data/Fossil_Pollen/'
  in_path_ML = './Data/ML_outputs/'
  
# read the fossil pollen data
  fpol_REVEALS_counts = readRDS(paste0(in_path_fossil_pol, list.files(in_path_fossil_pol, pattern = 'fossilPolDat_REVEALS')))
  fpol_ML_counts = readRDS(paste0(in_path_fossil_pol, list.files(in_path_fossil_pol, pattern = 'fossilPolDat_ML')))
  fpol_metadata = readRDS(paste0(in_path_fossil_pol, list.files(in_path_fossil_pol, pattern = 'fossilPolDat_metadata')))
  fpol_ages = readRDS(paste0(in_path_fossil_pol, list.files(in_path_fossil_pol, pattern = 'fossilPolDat_sampleAges')))
  
### ------------------------------------------------------------------------------------------------------ ###
### ------------------------------------------------ XGBOOST --------------------------------------------- ###
### ------------------------------------------------------------------------------------------------------ ###  
# read the pollen data on which ML classifier was trained
  trainML_pol_dat = readRDS(paste0('./Data/ML_inputs/pollen/', list.files('./Data/ML_inputs/pollen/', pattern = 'surfPolData_ML')))  
  trainML_covr_dat = readRDS(paste0('./Data/ML_inputs/buff ', r, 'm/', list.files(paste0('./Data/ML_inputs/buff ', r, 'm/'), pattern = 'coverData')))
  
  ML_covr_types = colnames(trainML_covr_dat %>% select(!c(long, lat, Tree)))
  
# identify taxa in training data not present in each pollen record, and add occurrences at abundance of 0 to all assemblages
  fpol_ML_alignd = lapply(fpol_ML_counts,
                      function(gh){ fb = setdiff(colnames(trainML_pol_dat), colnames(gh));
                      fb = fb[(fb %in% c('long', 'lat')) == F];
                      fc = as.data.frame(matrix(0,
                                                nrow = nrow(gh),
                                                ncol = length(fb)));
                      colnames(fc) = fb;
                      fd = cbind(gh, fc);
                      fd = fd[, colnames(trainML_pol_dat %>% select(!c('long', 'lat'))) ];
                      return(fd)} )
  
# read the fit classifier
  XGB_model_final = readRDS(paste0(in_path_ML, list.files(in_path_ML, pattern = 'xgb_fit_model')))
  
# preallocate results object as a list of dataframes with one row for each sample
  ML_predictions = lapply(fpol_ML_counts,
                          function(hg) { oj = as.data.frame(matrix(nrow = nrow(hg), ncol = (length(ML_covr_types) + 12)));
                                         colnames(oj) = c(colnames(fpol_ages[,1:5]), colnames(fpol_metadata[,2:8]), ML_covr_types); return(oj)})
  
# apply classifier to fossil pollen data
# way of doing it adds sample_id, depth, age, upper age, and lower age to predictions, but adjust structure as necessary  
  for(yu in 1:length(fpol_ML_counts)){
      curr_pred = predict(XGB_model_final, fpol_ML_alignd[[yu]])
      curr_pred_rs = t(apply(curr_pred, MARGIN = 1, XGB_covrScale)) # rescale predictions
      
      match_age = left_join((fpol_ML_counts[[yu]] %>% select(sample_id)), fpol_ages %>% select(sample_id, depth, age, upper, lower), by = 'sample_id')
      #match_meta = left_join((fpol_ML_counts[[yu]] %>% select(sample_id)), fpol_metadata) #hmm, may not actually want to join this now
      match_age = left_join(match_age, fpol_metadata, by = 'sample_id' )
      
      curr_pred_out = cbind(match_age, curr_pred_rs)
       
      ML_predictions[[yu]][1:nrow(ML_predictions[[yu]]), ] = curr_pred_out
  }
  
  if(save_ML_pred == TRUE){
    saveRDS(ML_predictions, file = paste0('./Data/Fossil_pollen/XGBoost_prediction_fossilPol_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
  }
  
### ------------------------------------------------------------------------------------------------------ ###
### ------------------------------------------------ REVEALS --------------------------------------------- ###
### ------------------------------------------------------------------------------------------------------ ###
###--- Setup ---###
# depositional environment table
  # this is stored in Surface_pollen directory, but applies equally here
  # note that cover_big_r, ML_include, REVEALS_type, and REVEALS_include have been manually rather than programmatically set
    depEnv_approved = read.csv('./Data/Surface_pollen/depEnvs_table.csv')  
  
# REVEALS parameters
  # value for regionCutoff
    regionCut = 1000000
    
  # taxon-specific parameters  
    pol_params = read.csv('./Data/REVEALS/Andria_REVEALS_input_table.csv', header = T, check.names = F)
    
  # also create taxon to land cover conversion table
    tax_LCT = pol_params[,c('Whitmore_TaxonLatin', 'LCT')]
    
  # trim pol_params  
    pol_params = pol_params[,c('Whitmore_TaxonLatin', 'PPE (unitless)', 'PPE SE', 'FS (cm/s)')] 
    colnames(pol_params) = c('species', 'PPEs', 'PPE.errors', 'fallspeed')
    
  # read in lake size data
    Neotoma_lake_area = read.csv('./Data/REVEALS/Neotoma_full_lakeparameters.csv', header = T, check.names = FALSE)
    Neotoma_lake_area = Neotoma_lake_area[,c('siteid', 'Surface area (ha)')]
    colnames(Neotoma_lake_area) = c('siteid', 'lake_area_ha')
    
    # also add lake areas compiled for Dawson et al. (2025) Climates of the Past paper
      Dawson25_lake_area = read.csv('./Data/REVEALS/area_lakes_1.4.csv', header = T)
      Dawson25_NA_lakes = read.csv('./Data/REVEALS/lakes-NA-sites.csv', header = T, check.names = F)
      
      # note: as shown below, both Dawson tables hold effectively the same information, but Dawson25_lake_area is slightly more complete
        allDawson_lake_area = left_join(Dawson25_NA_lakes, (Dawson25_lake_area %>% select(stid, area)), join_by('stid'=='stid'))
        allDawson_lake_area = allDawson_lake_area[,c('stid', 'lake_size [ha]', 'area')]
      
    # bind lake data from Dawson compilation with the Neotoma values
      all_lake_area = left_join(Neotoma_lake_area, (Dawson25_lake_area %>% select(stid, area)), join_by('siteid'=='stid'))
      colnames(all_lake_area) = c('siteid', 'Neotoma_area', 'Dawson_area')
      
# intersect fossil records with lakes
    fpol_metadata$siteid = as.integer(fpol_metadata$siteid) # forece siteid to be an integer if it isn't already
    fpol_metadata$sample_id = as.integer(fpol_metadata$sample_id) # forece siteid to be an integer if it isn't already    
    fpol_metadata_lakes = left_join(fpol_metadata, all_lake_area, join_by('siteid' == 'siteid'))
    
  # to establish final area, apply Dawson area where available, then Neotoma value if Dawson does not report a size for that size
    fpol_metadata_lakes$final_area = fpol_metadata_lakes$Dawson_area
    fpol_metadata_lakes$final_area[which(is.na(fpol_metadata_lakes$final_area)==TRUE)] = fpol_metadata_lakes$Neotoma_area[which(is.na(fpol_metadata_lakes$final_area)==TRUE)]
    
    # calculate lake radii from sizes, and as previously, assume surface area of 50 ha for missing sizes
      fpol_metadata_lakes$radius_m = sqrt(fpol_metadata_lakes$final_area*0.01 / pi)*1000
      fpol_metadata_lakes$radius_m[ which(is.na(fpol_metadata_lakes$radius_m)==TRUE) ] = (sqrt(50 * 0.01 / pi)*1000)
   
  # filter fossil pollen assemblages on depositional environments approved for REVEALS, and add type
    fpol_metadata_lakes = fpol_metadata_lakes %>% dplyr::filter(depEnv %in% (depEnv_approved %>% dplyr::filter(REVEALS_include == TRUE) %>% pull(depositionalenvironment)) )
    fpol_metadata_lakes = left_join(fpol_metadata_lakes, (depEnv_approved %>% select(depositionalenvironment, REVEALS_type)), join_by('depEnv'=='depositionalenvironment'))
    
    fpol_ages$sample_id = as.integer(fpol_ages$sample_id)
    fpol_metadata_lakes = left_join(fpol_metadata_lakes, fpol_ages %>% select(sample_id, depth, age, upper, lower), by = 'sample_id')

# write data for REVEALS        
  write_dir = ('./Data/REVEALS/fossil_lakes/')
  
  # check if any datasets from count data were filtered from metadata object; if not, proceed
    print(setdiff(unique(fpol_metadata$dataset_id), unique(fpol_metadata_lakes$dataset_id)))

  # remove taxa without REVEALS parameters & lake data columns (except site id)
    fpol_REVEALS_in = lapply(fpol_REVEALS_counts, FUN = as.data.frame)
    fpol_REVEALS_in = lapply(fpol_REVEALS_in, function(oh){ moh = oh[, colnames(oh) %in% c('sample_id', pol_params$species)]; return(moh) })
  
  # make sure that taxa appear in same order in count and parameter files
    pol_params = pol_params[order(pol_params$species),]
    fpol_REVEALS_in = lapply(fpol_REVEALS_in, function(so){ yso = so[, c('sample_id', pol_params$species)[ match(colnames(so), c('sample_id', pol_params$species))] ]; return(yso) })
  
  # note: fpol_REVEALS_in is equivalent to object write_counts in 05_cf_REVEALS.R  
    write_counts = fpol_REVEALS_in
    
  # create object with containing parameters for each site  
    write_params = rep(list(NA), length(write_counts))
    
    write_params = lapply(1:length(write_params), function(pn){ poc = pol_params[pol_params$species %in% colnames(write_counts[[pn]]), ];
                                                                return(poc)} )
    
  # CHECK: make sure that the identity and order of taxa in counts and params for each site MATCH EXACTLY
  order_check = lapply(1:length(write_counts), function(q) {
    hj = colnames(write_counts[[q]][-1]) == write_params[[q]]$species 
    
    if(sum(hj) != length(hj)){
      ot = 'WARNING: identify or order of taxa in count and parameter files does not match'
    }
    
    if(sum(hj) == length(hj)){
      ot = 'identity and order of taxa matches between count and parameter files'
    }
    return(ot)
  })
  
  print(unique(unlist(order_check))) # this should return "identity and order of taxa matches between count and parameter files"
  
  # make a list of dataset ids corresponding to each element of write_counts
    write_datasetids = lapply(write_counts, function(er){ xc = unique(fpol_metadata_lakes$dataset_id[match(er[,'sample_id'], fpol_metadata_lakes$sample_id)]); return(xc) })
  
  # REVEALSinR needs to read data from .csv files, so write those
  lapply(c(1:length(write_counts)), function(i){ write.csv(write_counts[[i]],
                                                           file = paste0(write_dir, 'counts/', write_datasetids[[i]], '_REVEALS_COUNT.csv'),
                                                           row.names = F)})
  
  lapply(c(1:length(write_params)), function(i){ write.csv(write_params[[i]],
                                                           file = paste0(write_dir, 'params/', write_datasetids[[i]], '_REVEALS_PARAMS.csv'),
                                                           row.names = F)})
###--- REVEALS ---###    
  # get ready to run REVEALS
  # create your cluster
    n.cores = parallel::detectCores() - 1
    my.cluster = parallel::makeCluster(n.cores, type = "PSOCK")
    print(my.cluster)
    
    # register your cluster
    doParallel::registerDoParallel(cl = my.cluster)
    foreach::getDoParRegistered() #check registration
    foreach::getDoParWorkers() #check available registered cores
  
  # basin attributes
    fpol_sites =  fpol_metadata_lakes %>% select(dataset_id, REVEALS_type, radius_m)
    fpol_sites = unique(fpol_sites)
    
    fpol_sites$REVEALS_type[fpol_sites$REVEALS_type == 'Palu'] = 'peatland'
    fpol_sites$REVEALS_type[fpol_sites$REVEALS_type == 'Lacu'] = 'lake'
  
  # execute REVEALS! due to large number of sites, let's do this in parallel
    site_veg_out = foreach(w = 1:nrow(fpol_sites)) %dopar% {

      REVEALSinR(pollenFile = paste0(write_dir, 'counts/',
                                     list.files(paste0(write_dir, 'counts/'),
                                                pattern = paste0('^', as.character(fpol_sites$dataset_id[w]), '_'))),
                 pf         = paste0(write_dir, 'params/',
                                     list.files(paste0(write_dir, 'params/'),
                                                pattern = paste0('^', as.character(fpol_sites$dataset_id[w]), '_'))),
                 filetype   = "csv",
                 dwm        = "gpm neutral",
                 tBasin     = fpol_sites$REVEALS_type[w],
                 dBasin     = 2*round(fpol_sites$radius_m[w]), # diameter
                 regionCutoff = regionCut,
                 repeats      = 1000)
 
    }
    
  # shut down cluster
    parallel::stopCluster(cl = my.cluster)
  
  # save raw REVEALS predictions prior to any formatting
  if(save_REVEALS_pred == TRUE){
    saveRDS(site_veg_out, paste0('./Data/REVEALS/REVEALS_outputs/raw_REVEALS_predictions_fossilLakes_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
  }

###--- Process output ---###   
  # format REVEALS outputs
  # drop any sites that made REVEALS fail
    REVEALS_faild = which(unlist(lapply(site_veg_out, length)) == 1)
    print(REVEALS_faild)
    
    if(length(REVEALS_faild) > 1){
      site_veg_out = site_veg_out[-REVEALS_faild]
    }
    
  # name of first column in count files
    grp = 'sample_id'
    
    # note: if you do it like this, resulting data frame will have rows for each taxon, so taxa not observed at a site will have values of NA for those samples
    site_veg_frame = bind_rows(site_veg_out)
    
    veg = reshape2::melt(site_veg_frame, 
                         id.vars=c('Pollen.file', 'Parameter.file', 'Distance.weighting', 'Basin.type', grp))
    
    veg$taxon = unlist(lapply(veg$variable, function(x) unlist(strsplit(as.character(x), ".", fixed=TRUE))[1])) # this just makes taxon names a column by splitting REVEALS value before period
    veg$type  = unlist(lapply(veg$variable, function(x) unlist(strsplit(as.character(x), ".", fixed=TRUE))[2])) # this makes REVEALS prediction a column by splitting REVEALS value after period
    
    veg_cast = reshape2::dcast(veg, sample_id + taxon ~ type)
    veg_pred = inner_join(fpol_metadata_lakes, veg_cast, by = grp) 
    
    # place predictions on same 0-1 scale as cover data  
    veg_pred$meansim = veg_pred$meansim/100
    veg_pred$mediansim = veg_pred$mediansim/100
    veg_pred$q10sim = veg_pred$q10sim/100
    veg_pred$q90sim = veg_pred$q90sim/100
    veg_pred$sdsim = veg_pred$sdsim/100
    
    # bind LCT to taxa
    veg_pred$LCT = tax_LCT$LCT[match(veg_pred$taxon, tax_LCT$Whitmore_TaxonLatin)]
    
    # save formatted REVEALS taxon-level predictions
    if(save_REVEALS_pred == TRUE){
      saveRDS(veg_pred, paste0('./Data/REVEALS/REVEALS_outputs/REVEALS_taxonPred_fossilLakes_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
    }
    
    # collapse taxa into LCTs
    LCT_pred = aggregate(veg_pred, meansim ~ sample_id + depth + age + upper + lower + dataset_id + handle + siteid + sitename + long + lat + depEnv + LCT, sum)
    
    # note: some sites may not have a REVEALS prediction for all three cover classes because they may not have the associated taxa
    # identify those sites and manually set predictions to zero
    # note: whereas surface pollen data iterated over SITE ID, this needs to iterate over SAMPLE ID
      LCT_REVEALS_sites = LCT_pred %>% group_by(sample_id) %>% mutate(n_site_lct = length(unique(LCT)))
      LCT_REVEALS_incomplete_sites = unique( LCT_REVEALS_sites %>% dplyr::filter(n_site_lct < 3) %>% select(sample_id, n_site_lct) )
      
      if(nrow(LCT_REVEALS_incomplete_sites) > 0){
        len_incompletes = sum(3-(LCT_REVEALS_incomplete_sites$n_site_lct))
        
        incompletes = data.frame(sample_id = rep(NA, len_incompletes), 
                                 sitename = rep(NA, len_incompletes),
                                 long = rep(NA, len_incompletes),
                                 lat = rep(NA, len_incompletes),
                                 LCT = rep(NA, len_incompletes),
                                 meansim = rep(NA, len_incompletes))
        r_indx = 1
        
        for(vb in 1:length(LCT_REVEALS_incomplete_sites$sample_id)){
          vbb = LCT_REVEALS_incomplete_sites$sample_id[vb]
          curr_sit = LCT_pred %>% filter(sample_id == vbb)
          missin = setdiff(c(1,2,3), (which(c('OVL', 'ETS', 'STS') %in% curr_sit$LCT)) )
          
          if(length(missin) == 1){
            add_sit = curr_sit[1,]
          } else{
            add_sit = rbind(curr_sit, curr_sit)
          }
          
          add_sit$LCT = c('OVL', 'ETS', 'STS')[missin]
          add_sit$meansim = rep(0, length(missin))
          
          incompletes[(r_indx):(r_indx+(nrow(add_sit)-1)),] = add_sit
          r_indx = (r_indx)+(nrow(add_sit)-1)+1
        }
        
        LCT_pred = rbind(LCT_pred, incompletes)  
      }
      
  # save formatted REVEALS LCT-level predictions
    if(save_REVEALS_pred == TRUE){
      saveRDS(LCT_pred, paste0('./Data/REVEALS/REVEALS_outputs/REVEALS_lctPred_fossilLakes_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
    }
