# purpose of this script is to prepare fossil pollen data for ML and REVEALS, for use once evaluation is complete

### ------------------------------------------------------------------------------------------------------ ###
### ------------------------------------------------ SETUP ----------------------------------------------- ###
### ------------------------------------------------------------------------------------------------------ ###
# Load configuration
  source('./Scripts/00_modernPollen_config.R')
  
# save new fossil pollen data?
  save_pol = TRUE
  
# save downloaded taxa to .csv? (good for creating new harmonization table)
  tax_csv = FALSE
  
# aggregate samples into temporal bins?
  timeBin_agg = FALSE

  # read data prepared with fossilPol
  # note: because these data were prepared with fossilpol rather than neotoma2 R package, they differ structurally from the surface pollen data 
  # e.g. depositional environments have already been associated with records, and samples have associated age estimates 
  # so, this script adopts a somewhat different form compared to the other assemblagePrep script
  fpol_dir = './Data/Fossil_pollen/'
  
    fossilPol_dat = readRDS( paste0(fpol_dir, list.files(fpol_dir, pattern = 'data_assembly')) )
    fossilAge_dat = readRDS( paste0(fpol_dir, list.files(fpol_dir, pattern = 'predicted_ages')) )
    
### ------------------------------------------------------------------------------------------------------ ###    
### ----------------------------------------------- POLLEN ----------------------------------------------- ###
### ------------------------------------------------------------------------------------------------------ ###  
  # get harmonized count data into a data frame
  # REVEALSinR permits only a single, first non-count column, so this dataframe doesn't have room for full metadata
    all_pol_counts = bind_rows(fossilPol_dat$counts_harmonised)
    pol_counts = fossilPol_dat$counts_harmonised    
    
  # get age data from fossil_pol into a dataframe and save for later
    levels_df = bind_rows(fossilAge_dat$levels)
    
    # filter to only include sample ages corresponding to assemblages you've kept (e.g. those with count above minimum)
    # recall: this is necessary because data assembly of predicted ages gets exported by fossilpol BEFORE main filtering stage
      levels_reject = levels_df[!(levels_df$sample_id %in% all_pol_counts$sample_id),] # let's first keep a record of what gets rejected
      levels_df = levels_df[levels_df$sample_id %in% all_pol_counts$sample_id,]
    
    
    # for data join purposes, it's useful to have a dataframe that associates sample ids with site ids
      metadata_by_sample = data.frame(sample_id = all_pol_counts$sample_id,
                                      dataset_id = rep(fossilPol_dat$dataset_id, unlist(lapply(fossilPol_dat$levels, nrow))),
                                      handle = rep(fossilPol_dat$handle, unlist(lapply(fossilPol_dat$levels, nrow))),
                                      siteid = rep(fossilPol_dat$siteid, unlist(lapply(fossilPol_dat$levels, nrow))),
                                      sitename = rep(fossilPol_dat$sitename, unlist(lapply(fossilPol_dat$levels, nrow))),
                                      long = rep(fossilPol_dat$long, unlist(lapply(fossilPol_dat$levels, nrow))),
                                      lat = rep(fossilPol_dat$lat, unlist(lapply(fossilPol_dat$levels, nrow))),
                                      depEnv = rep(fossilPol_dat$depositionalenvironment, unlist(lapply(fossilPol_dat$levels, nrow))) ) 
      
    # modify pol_counts list
      # check if any taxon names contain a period, and if so, replace with underscore
      # occasionally a period may be used to represent a two-genus designation
        pol_counts = lapply(pol_counts, function(yuo){ colnames(yuo) = gsub('\\.', '_', colnames(yuo)); return(yuo) })
        #pol_params$species = gsub('\\.', '_', pol_params$species)
        colnames(all_pol_counts) = gsub('\\.', '_', colnames(all_pol_counts))
      
      # check for NAs
      anyNA(pol_counts)
      
    # for ML, create a version of pol_counts with abundances placed on 0-1 scale
      pol_counts_noNA = lapply(pol_counts, function(gh){ gh %>% replace(is.na(.), 0); return(gh) })
      
      pol_counts_scaled = lapply(pol_counts_noNA, function(jh){ scald = (jh %>% select(!c(sample_id))   / rowSums(jh %>% select(!c(sample_id))));
                                                                out_scald = cbind(sample_id = jh %>% select(sample_id), scald); return(out_scald)})

    # aggregate samples into time bins, if desired
      if(timeBin_agg == TRUE){
        time_bins = c(-76, 50, 200, 500, seq(1000, 22000, by = 1000))
        
        levels_df$bin = cut(levels_df$age, time_bins, labels = F)
        metadata_by_sample$bin = cut(metadata_by_sample$age, time_bins, labels = F)
        all_pol_counts$bin = metadata_by_sample$bin # these are in the sample order
      
      # create a list that is pol_counts but with bins
        count_bin = lapply(pol_counts, transform, bin = metadata_by_sample$bin[match(sample_id, metadata_by_sample$sample_id)] )
      
      # replace sample_id with bin in count_bin
        count_bin = lapply(count_bin, function(m) { m[ , c('bin', colnames(m)[colnames(m) %in% taxa])] } )
      
      # aggregate samples within time bins (i.e. colSum on time bin)
      # structure here is that lapply applies function(r), the ddply call containing colSums-by-bin function(s), to each element of count_bin
        count_bin_agg = lapply(count_bin, function(r){
          ddply(r, c('bin'), function(s){
            colSums(s[,colnames(s)[colnames(s) %in% taxa]]) })
                                                    })
      # create new metadata df that drops sample_id and replaces exact ages with bin ages
        metadata_noSample = distinct(metadata_by_sample[,!(colnames(metadata_by_sample) %in% c('age','sample_id'))]) 
        metadata_noSample$age = time_bins[metadata_noSample$bin]
      }
      
# write outputs
  if(save_pol == TRUE){
    saveRDS(pol_counts, file = paste0(fpol_dir, 'fossilPolDat_REVEALS_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
    saveRDS(pol_counts_scaled, file = paste0(fpol_dir, 'fossilPolDat_ML_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
    saveRDS(levels_df, file = paste0(fpol_dir, 'fossilPolDat_sampleAges_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
    saveRDS(metadata_by_sample, file = paste0(fpol_dir, 'fossilPolDat_metadata_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
  }
    