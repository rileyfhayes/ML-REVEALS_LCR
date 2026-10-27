# this script is an accuracy test of REVEALS that assumes an area of 50 ha for lakes of unknown size (vast majority in surface pollen dataset)
# THEN aggregates REVEALS estimates & associated cover for individual lakes based on a 50 km grid
# each point in final prediction vs. true cover plot is thus a grid cell, not an indivdiual REVEALS prediction

# I've copied this script from Riley_REVEALS directory in order to have everything for Paper0 associated with a single working directory and Rproj

### ------------------------------------------------------------------------------------------------------ ###
### ------------------------------------------------ CONFIG ---------------------------------------------- ###
### ------------------------------------------------------------------------------------------------------ ###
# call packages
  library(dplyr)
  library(data.table)
  library(terra)
  library(sf)
  
  library(foreach)
  
  library(ggplot2) 
  library(tidyterra)
  
# source the REVEALSinR function from Andria's repo
  source('./Scripts/Functions/REVEALS/REVEALSinR_main.R')
  source('./Scripts/00_modernPollen_config.R')  
  source('./Scripts/Functions/utils/make_grid.R') # Andria's grid-making function
  
# run REVEALS again?
  run_REVEALS = TRUE
  
# decide whether REVEALS should be run only for known large sites (surface area > 48 ha),
# OR for all lacustrine/palustrine sites, with surface area assumed to be 50 ha where unknown
  large_sites_only = TRUE
  
# paths to pollen and cover data
  in_path_pol = './Data/ML_inputs/pollen/'
  in_path_cover = paste0('./Data/ML_inputs/buff ', r, 'm/')
  
# read the depositional environments table created in 02_modernPollen_assemblagePrep.R
  pol_depEnv = readRDS(paste0(in_path_pol, list.files(in_path_pol, pattern = 'surfPolData_depEnvs')))
         
# read prepared pollen data
  pol_dat = readRDS(paste0(in_path_pol, list.files(in_path_pol, pattern = 'surfPolData_REVEALS'))) # this has ABSOLUTE NUMBER of grains, not proportions!
  
  # get taxon names
    taxa = colnames(pol_dat[,!c('long', 'lat'), with = FALSE])

# read prepared cover data
  # set input directory
    #in_path_cover = paste0(ML_dir, 'ML_inputs/buff ', r, 'm/')
    in_path_cover = paste0('./Data/ML_inputs/buff ', r, 'm/')
    
  # read list of assemblages for which cover data were irrecoverable
    badCover = readRDS(paste0(in_path_cover, list.files(in_path_cover, pattern = 'badCover'))) 
    
  # read cover  
    # note: this is necessary in order to exclude assemblages for which cover could not be calculated
    covr_dat = readRDS(paste0(in_path_cover, list.files(in_path_cover, pattern = paste0(rastr_source, '_coverData')) ))
    covr_dat = as.data.table(covr_dat)
    
    # remove badCover from pollen data, which should eliminate any difference in dimensions between pollen and cover
    pol_dat = right_join(pol_dat, covr_dat[,c('long', 'lat'), with = FALSE], by = c('long', 'lat'))
    
  # drop any cover types you don't care about
    # because this script is running REVEALS, exclude MossLichen, Bare, and Shrub in addition to Tree
    if(rastr_source == 'Copernicus'){
      covr_dat[,MossLichen:=NULL]
      covr_dat[,Tree:=NULL]
      covr_dat[,Shrub:=NULL]
      covr_dat[,Bare:=NULL]
    }
    
    covr_types = colnames(covr_dat[,!c('long', 'lat'), with = FALSE])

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
    
# lakes
  lake_area = read.csv('./Data/REVEALS/Neotoma_full_lakeparameters.csv', header = T, check.names = FALSE)
  lake_area = lake_area[,c('siteid', 'Surface area (ha)')]
  colnames(lake_area) = c('siteid', 'lake_area_ha')
  
# intersect surface assemblages with lakes -------------------------------------
    pol_depEnv_lakes = left_join(pol_depEnv, lake_area, join_by('siteid' == 'siteid'))
  
    if(large_sites_only == TRUE){
      pol_depEnv_lakes = pol_depEnv_lakes[which(pol_depEnv_lakes$lake_area_ha > 48),]
    }
  
    pol_depEnv_lakes$radius_m = sqrt(pol_depEnv_lakes$lake_area_ha*0.01 / pi)*1000
    pol_depEnv_lakes$radius_m[ which(is.na(pol_depEnv_lakes$radius_m)==TRUE) ] = (sqrt(50 * 0.01 / pi)*1000) # assume area of 50 ha for sites w/o known area
    
    pol_dat_lakes = left_join(pol_dat, pol_depEnv_lakes, join_by('long' == 'long', 'lat'=='lat'))
    pol_dat_lakes = pol_dat_lakes[which(duplicated(pol_dat_lakes[,c('long', 'lat')]) == FALSE), ]
    # ^ necessary b/c some sites have multiple dep environments for different collection units; this just arbitrarily picks the first 
    pol_dat_lakes = pol_dat_lakes[which(pol_dat_lakes$REVEALS_include == TRUE), ] # kick out anything with unapproved depEnv
    
    
    print(ggplot() +
      geom_spatvector(data = terra::vect(pol_dat, c('long', 'lat'), crs = 'epsg:4326'), color = 'black') +
      geom_spatvector( data = terra::vect(pol_dat_lakes, c('long', 'lat'), crs = 'epsg:4326'), color = 'red', size = 1) +
      labs(title = 'Lacustrine & palustrine modern pollen assemblages',
           subtitle = 'Assuming surface area of 50 ha where unknown'))
    
  # get metadata for samples - really just a subset of pol_dat_intrsect
    metadata_by_sample = data.frame( siteid = pol_dat_lakes$siteid,
                                     sitename = pol_dat_lakes$sitename,
                                     long = pol_dat_lakes$long,
                                     lat = pol_dat_lakes$lat,
                                     type = pol_dat_lakes$REVEALS_type,
                                     radius_m = pol_dat_lakes$radius_m)
    
  # save pol_dat_lakes for purposes of plotting (in separate scripts)  
    if(run_REVEALS == TRUE & large_sites_only == TRUE){
      saveRDS(pol_dat_lakes, paste0('./Data/REVEALS/REVEALS_input_bigLacuPalu_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
    } else if(run_REVEALS == TRUE & large_sites_only == FALSE){
      saveRDS(pol_dat_lakes, paste0('./Data/REVEALS/REVEALS_input_allLacuPalu_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
    }
    
    
### ------------------------------------------------------------------------------------------------------ ###
### ------------------------------------------------ REVEALS --------------------------------------------- ###
### ------------------------------------------------------------------------------------------------------ ###
if(run_REVEALS == TRUE){
        
# write data to file for REVEALS -----------------------------------------------
  # directory for outputs  
    if(large_sites_only == TRUE){
      write_dir = ('./Data/REVEALS/big_LacuPalu/')
    } else {
      write_dir = ('./Data/REVEALS/all_LacuPalu/')
    }
    
  # remove taxa without REVEALS parameters & lake data columns (except site id)
    REVEALS_intrsect = as.data.frame(pol_dat_lakes)
    REVEALS_intrsect = REVEALS_intrsect[, c('siteid', pol_params$species)]
    
  # make sure that taxa appear in same order in count and parameter files
    pol_params = pol_params[order(pol_params$species),]
    REVEALS_intrsect = REVEALS_intrsect[, c('siteid', pol_params$species)]

  # filter df to just a leading column (where depth/bin goes) and the counts
    write_counts = rep(list(NA), nrow(pol_dat_lakes))
    
    write_counts = lapply(1:length(write_counts), function(bn){ boc = REVEALS_intrsect[bn,];
                                                                bocx = boc[,colSums(boc) > 0];
                                                              return(bocx)} )
    
    write_params = rep(list(NA), nrow(pol_dat_lakes))
    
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
                              
  # REVEALSinR needs to read data from .csv files, so write those
    lapply(c(1:length(write_counts)), function(i){ write.csv(write_counts[[i]],
                                                           file = paste0(write_dir, 'counts/', write_counts[[i]]$siteid, '_REVEALS_COUNT.csv'),
                                                           row.names = F)})
    
    lapply(c(1:length(write_params)), function(i){ write.csv(write_params[[i]],
                                                                file = paste0(write_dir, 'params/', write_counts[[i]]$siteid, '_REVEALS_PARAMS.csv'),
                                                                row.names = F)})
    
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
    basin_type = metadata_by_sample$type
    basin_type[basin_type == 'Palu'] = 'peatland'
    basin_type[basin_type == 'Lacu'] = 'lake'
    
    basin_radius = metadata_by_sample$radius_m
  
# execute REVEALS
  site_veg_out = foreach(w = 1:nrow(REVEALS_intrsect)) %dopar% {
    
      REVEALSinR(pollenFile = paste0(write_dir, 'counts/',
                                     list.files(paste0(write_dir, 'counts/'),
                                                pattern = paste0('^', as.character(pol_dat_lakes$siteid[w]), '_'))),
                 pf         = paste0(write_dir, 'params/',
                                     list.files(paste0(write_dir, 'params/'),
                                                pattern = paste0('^', as.character(pol_dat_lakes$siteid[w]), '_'))),
                 filetype   = "csv",
                 dwm        = "gpm neutral",
                 tBasin     = basin_type[w],
                 dBasin     = 2*round(basin_radius[w]), # diameter
                 regionCutoff = regionCut,
                 repeats      = 1000)
  }
  
  # shut down cluster
    parallel::stopCluster(cl = my.cluster)
  
  # save raw REVEALS predictions prior to any formatting
    if(run_REVEALS == TRUE & large_sites_only == TRUE){
      saveRDS(site_veg_out, paste0('./Data/REVEALS/REVEALS_outputs/raw_REVEALS_predictions_bigLacuPalu_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
    } else if(run_REVEALS == TRUE & large_sites_only == FALSE){
      saveRDS(site_veg_out, paste0('./Data/REVEALS/REVEALS_outputs/raw_REVEALS_predictions_allLacuPalu_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
    }
  
# format REVEALS outputs
  # drop any sites that made REVEALS fail
    REVEALS_faild = which(unlist(lapply(site_veg_out, length)) == 1)
    print(REVEALS_faild)
    
    if(length(REVEALS_faild) > 1){
      site_veg_out = site_veg_out[-REVEALS_faild]
    }

  # name of first column in count files
    grp = 'siteid'
  
  # note: if you do it like this, resulting data frame will have rows for each taxon, so taxa not observed at a site will have values of NA for those samples
    site_veg_frame = bind_rows(site_veg_out)
    
    veg = reshape2::melt(site_veg_frame, 
                         id.vars=c('Pollen.file', 'Parameter.file', 'Distance.weighting', 'Basin.type', grp))
    
    veg$taxon = unlist(lapply(veg$variable, function(x) unlist(strsplit(as.character(x), ".", fixed=TRUE))[1])) # this just makes taxon names a column by splitting REVEALS value before period
    veg$type  = unlist(lapply(veg$variable, function(x) unlist(strsplit(as.character(x), ".", fixed=TRUE))[2])) # this makes REVEALS prediction a column by splitting REVEALS value after period
    
    veg_cast = reshape2::dcast(veg, siteid + taxon ~ type)
    veg_pred = inner_join(metadata_by_sample, veg_cast, by = 'siteid') 
    
  # place predictions on same 0-1 scale as cover data  
    veg_pred$meansim = veg_pred$meansim/100
    veg_pred$mediansim = veg_pred$mediansim/100
    veg_pred$q10sim = veg_pred$q10sim/100
    veg_pred$q90sim = veg_pred$q90sim/100
    veg_pred$sdsim = veg_pred$sdsim/100
    
  # bind LCT to taxa
    veg_pred$LCT = tax_LCT$LCT[match(veg_pred$taxon, tax_LCT$Whitmore_TaxonLatin)]
      
  # save formatted REVEALS taxon-level predictions
    if(run_REVEALS == TRUE & large_sites_only == TRUE){
      saveRDS(veg_pred, paste0('./Data/REVEALS/REVEALS_outputs/REVEALS_taxonPred_bigLacuPalu_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
    } else if(run_REVEALS == TRUE & large_sites_only == FALSE){
      saveRDS(veg_pred, paste0('./Data/REVEALS/REVEALS_outputs/REVEALS_taxonPred_allLacuPalu_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
    }
      
  # collapse taxa into LCTs
    LCT_pred = aggregate(veg_pred, meansim ~ siteid + sitename + long + lat + LCT, sum)
    LCT_pred = LCT_pred[order(LCT_pred$siteid),]
      
    # note: some sites do not have a REVEALS prediction for all three cover classes because they may not have the associated taxa
    # identify those sites and manually set predictions to zero
      LCT_REVEALS_sites = LCT_pred %>% group_by(siteid) %>% mutate(n_site_lct = length(unique(LCT)))
      LCT_REVEALS_incomplete_sites = unique( LCT_REVEALS_sites %>% dplyr::filter(n_site_lct < 3) %>% select(siteid, n_site_lct) )
      
      len_incompletes = sum(3-(LCT_REVEALS_incomplete_sites$n_site_lct))
      
      incompletes = data.frame(siteid = rep(NA, len_incompletes), 
                               sitename = rep(NA, len_incompletes),
                               long = rep(NA, len_incompletes),
                               lat = rep(NA, len_incompletes),
                               LCT = rep(NA, len_incompletes),
                               meansim = rep(NA, len_incompletes))
      r_indx = 1
      
      for(vb in 1:length(LCT_REVEALS_incomplete_sites$siteid)){
        vbb = LCT_REVEALS_incomplete_sites$siteid[vb]
        curr_sit = LCT_pred %>% dplyr::filter(siteid == vbb)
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
      
  # save formatted REVEALS LCT-level predictions
    if(run_REVEALS == TRUE & large_sites_only == TRUE){
      saveRDS(LCT_pred, paste0('./Data/REVEALS/REVEALS_outputs/REVEALS_lctPred_bigLacuPalu_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
    } else if(run_REVEALS == TRUE & large_sites_only == FALSE){
      saveRDS(LCT_pred, paste0('./Data/REVEALS/REVEALS_outputs/REVEALS_lctPred_allLacuPalu_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
    }
}