# purpose of this script is to prepare modern pollen data for ML

### ------------------------------------------------------------------------------------------------------ ###
### ------------------------------------------------ SETUP ----------------------------------------------- ###
### ------------------------------------------------------------------------------------------------------ ###
# Load configuration
  source('./Scripts/00_modernPollen_config.R')
  
# save new pollen data?
  save_pol = FALSE
  
# save new pollen data for input to REVEALS?
  save_REVEALS_pol = FALSE
  
# save new depositional environments object?
  save_depEnvs = FALSE
  
# save downloaded taxa to .csv? (good for creating new harmonization table)
  tax_csv = FALSE

# read necessary data
  # downloaded neotoma data
  # a list with elements corresponding to spatial polygons + dataset type used for Neotoma download
    surf_pol = readRDS(paste0('./Data/Surface_pollen/Neotoma_downloads/',
                   list.files('./Data/Surface_pollen/Neotoma_downloads/',
                              pattern = 'NeotomaDL pollen surface sample 25')))
    
  # harmonization table
    harmony = read.csv('./Data/Harmonization/Neotoma_WhitmoreHarmonize.csv')
    colnames(harmony)[2] = 'neotoma_name' # Neotoma names MUST be second column
    colnames(harmony)[4] = 'harmonized_name' # Whitmore names MUST be fourth column
    
  # depositional environment table
    # note that cover_big_r, ML_include, REVEALS_type, and REVEALS_include have been manually rather than programmatically set
    depEnv_approved = read.csv('./Data/Surface_pollen/depEnvs_table.csv')
    
### ------------------------------------------------------------------------------------------------------ ###    
### -------------------------------------- DEPOSITIONAL ENVIRONMENTS ------------------------------------- ###
### ------------------------------------------------------------------------------------------------------ ###
# extract count data
  samps_extr = lapply(surf_pol, function(ui){ lapply(ui, neotoma2::samples) }) # warning: takes a while!
  samps = bind_rows(lapply(samps_extr, bind_rows))
    
# extract depositional environments from surf_pol
  collunits_extr = lapply(surf_pol, function(wi) { lapply(wi, neotoma2::collunits)})
    
  # preallocate output object & loop       
    pol_depEnv = rep(list(NA), length(collunits_extr))       
    
    for(i in 1:length(pol_depEnv)){
      curr_pol_depEnv = lapply(collunits_extr[[i]], function(bv){ 
        vnb = data.frame( collunitid = unlist( bv@collunits %>% purrr::map('collectionunitid') ),
                          handle = unlist( bv@collunits %>% purrr::map('handle') ),
                          collunitname = unlist( bv@collunits %>% purrr::map('collectionunitname') ),
                          depEnv = unlist( bv@collunits %>% purrr::map('depositionalenvironment') ) )
        return(vnb)} )
      
      pol_depEnv[[i]] = rbindlist(curr_pol_depEnv)
    }   
    
    pol_depEnv = rbindlist(pol_depEnv)
    
    # join depEnv on samps
    # join depositional environments on collunitid of samps
    samps = left_join(samps, pol_depEnv, by = 'collunitid')
    
    # join approved depositional environments on samps
    # palustrine + lacustrine are acceptable here, because we're testing large lakes + mires

    samps = left_join(samps, depEnv_approved, join_by('depEnv' == 'depositionalenvironment'))
    
    depEnv_samps = unique(samps[,c('siteid', 'sitename', 'long', 'lat', 'depEnv', 'cover_big_r', 'ML_include', 'REVEALS_include', 'REVEALS_type')])
    
    if(save_depEnvs == TRUE){
      saveRDS(depEnv_samps, file = paste0(out_path_pol, 'surfPolData_depEnvs_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
    }
    
### ------------------------------------------------------------------------------------------------------ ###    
### ----------------------------------------------- POLLEN ----------------------------------------------- ###
### ------------------------------------------------------------------------------------------------------ ###        
# perform pollen data transformations & cleaning  
  # note columns of interest in neotoma dump
    cols = c('value', 'units', 'taxonid', 'taxongroup', 'elementtype', 'variablename', 'ecologicalgroup',
             'sampleid', 'samplename', 'datasetid', 'database', 'datasettype', 'datasetnotes',
             'siteid', 'sitename', 'lat', 'long', 'area', 'sitenotes', 'description', 'elev', 'collunitid')
  
  samps = samps[,(colnames(samps) %in% cols)]
  
  #DL_tax = unique(samps$variablename)
  DL_tax = unique(samps[,c('variablename', 'ecologicalgroup')])
  
  if(tax_csv == TRUE){
    write.csv(DL_tax,
              file = 'Neotoma_DL_taxa.csv',
              row.names = F)
  }

# clean count data      
  # filter for desired ecological categories
    samps = samps[samps$ecologicalgroup %in% eco_grps,]
    
  # filter for taxa in harmonization table and switch names
    samps = samps[samps$variablename %in% harmony$neotoma_name,]
    samps$harmonized_taxon = harmony$harmonized_name[match(samps$variablename, harmony$neotoma_name)]
    samps = samps[!(samps$harmonized_taxon == 'delete'),]
    
  # filter for records in units of number of identified specimens (NISP)
    samps = samps[samps$units == 'NISP',]
    
    # create new pollen data.frame arranged with rows as samples and columns as taxon observations
      # in long format, selecting only the most relevant site info, the taxa, and the counts
        pol_long = as.data.table(reshape2::melt(samps, id.vars = c('sampleid', 'siteid', 'collunitid', 'long', 'lat', 'harmonized_taxon'), measure.vars = c('value')))
      
      # in short format (i.e. taxa as columns), aggregating multiple observations of same taxon at a given location (long + lat combination)
        pol_df = dcast(pol_long,  long + lat ~ harmonized_taxon, value.var = 'value', fun.aggregate = sum)
        
# view pollen data and filter out unwanted regions
  # Mexico and Hawaii can be excluded, as these areas lack cover products to distinguish between evergreen and summergreen trees      
    pol_dat_vect = terra::vect(pol_df, c('long', 'lat'), crs = 'epsg:4326') 
    politic_latlong = readRDS(in_path_politic)
    
    ggplot() +
      geom_spatvector(data = sf::st_as_sf(politic_latlong), fill = NA) +
      geom_spatvector(data = pol_dat_vect, color = 'black') +
      labs(title = 'Pollen data BEFORE spatial filter')
    
    # Mexico
      Mexico_poly_path = paste0(geojson_in, '/inactive/', list.files(paste0(geojson_in, '/inactive/'), pattern = 'MEX'))
      Mexico_poly_contnt = readChar(Mexico_poly_path, nchars = file.info(Mexico_poly_path)$size)
      Mexico_poly_vect = terra::vect(Mexico_poly_contnt)
      
      Mexico_pol = terra::is.related(pol_dat_vect, Mexico_poly_vect, relation = 'intersects')
      
      pol_df_spatFiltr = pol_df[-which(Mexico_pol == TRUE),]
        
    # Hawaii
      Hawaii_pol = pol_df_spatFiltr[pol_df_spatFiltr$lat < 30 &
                                      pol_df_spatFiltr$long < -150,]
      
      pol_df_spatFiltr = dplyr::anti_join(pol_df_spatFiltr, Hawaii_pol, by = c('long', 'lat'))  
      
      
    # plot again  
      pol_dat_spatFiltr_vect = terra::vect(pol_df_spatFiltr, c('long', 'lat'), crs = 'epsg:4326') 
      
      ggplot() +
        geom_spatvector(data = sf::st_as_sf(politic_latlong), fill = NA) +
        geom_spatvector(data = pol_dat_spatFiltr_vect, color = 'black') +
        #geom_spatvector(data = Mexico_poly_sk) +
        labs(title = 'Pollen data AFTER spatial filter')
           
# filter for locations > minimum pollen threshold
    pol_df_quorum = pol_df_spatFiltr[rowSums( pol_df_spatFiltr[,-c('long', 'lat')] ) > min_grain, ] # wait the max rowSums here is >25000? What's up with that sample? 
                                                                                  # also min is 12 grains. May want to think more seriously about min.
# convert NISP at each site to percentages
    pol_df_scaled = cbind(pol_df_quorum[,c('long', 'lat')], (pol_df_quorum[,-c('long', 'lat')]  / rowSums(pol_df_quorum[,-c('long', 'lat')])) )
      
# you now have the pollen data
  if(save_pol == TRUE){
      saveRDS(pol_df_scaled, file = paste0(out_path_pol, 'surfPolData_ML_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
  }
      
# ALSO: write a pollen file WITHOUT rescaling to percentages, suitable for use as REVEALS input
  # note: this file includes occurrences from depositional environments unsuitable for REVEALS. Those are filtered out later, in the script implementing REVEALS itself
  if(save_REVEALS_pol == TRUE){
    saveRDS(pol_df_quorum, file = paste0(out_path_pol, 'surfPolData_REVEALS_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
  }
      