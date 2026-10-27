# purpose of this script is to prepare remote sensing land cover data for ML
# run this after assemblage prep is set, as it requires locations of those assemblages as input

### ------------------------------------------------------------------------------------------------------ ###
### ----------------------------------------------- CONFIG ----------------------------------------------- ###
### ------------------------------------------------------------------------------------------------------ ###
# define raster source
  rastr_source = 'Copernicus'

# Load configuration
  source('./Scripts/00_modernPollen_config.R')

# read necessary data
  # pollen data
    pol_dat = readRDS(paste0(out_path_pol, list.files(out_path_pol, pattern = 'surfPolData_ML')))
    
  # spatial data
    fract_path_rast = list.files(fract_spatial_dir, pattern = filFormat)
    fract_path_rast = paste0(fract_spatial_dir, fract_path_rast)
    
### ------------------------------------------------------------------------------------------------------ ###
### ----------------------------------------------- COVER ------------------------------------------------ ###
### ------------------------------------------------------------------------------------------------------ ###
# subset pollen data to grab locations
  # note: it may be covenient for labels to have same dimensions as ML_pol, but that creates A LOT of redundant spatial operations,
  # which require serious time and memory. Just subset to unique locations, then go back once calculations are done
    pol_locs = unique(pol_dat[,c('long', 'lat')])
    
  # designate buffer arranged into chunks
    #Sugita (2007) defines 'regional' vegetation as that within 10^4-10^5 km^2 of a basin. 
      # this corresponds to a buffer between 56.42 km (10^4 km^2 area) and 178.41 km (10^5 km^2 area)
      chunkr = (seq_len(nrow(pol_dat)) - 1) %/% chunk_size
      
      pol_loc_chunks = split(pol_locs, chunkr)
        
      pol_locs_vect = lapply(pol_loc_chunks, terra::vect, crs = 'epsg:4326') # terra:buffer auto-coverts to m if using a latlong crs (like WGS 84 here)
                                                                             
      pol_buffer = lapply(pol_locs_vect, terra::buffer, width = r)
      
  if(cover_cal == T){
    
        all_cover = rep(list(NA), length(pol_buffer))
        forest_cover = rep(list(NA), length(pol_buffer))
        
        for(w in 1:length(all_cover)){
          cat(paste0('current iteration: ', w, ' out of ', length(all_cover)))
          
            # note: cover types should be in same order as in directory storing rasters
          all_cover[[w]] = extract_allComp(buff = pol_buffer[[w]], rast_path = fract_path_rast, type = sort(cover_types))
          gc(verbose = FALSE) 
          
          forest_cover[[w]] = extractForest_Ensemble(buff = pol_buffer[[w]], geojson_in = geojson_in)
          gc(verbose = FALSE)
        }
        
        # save all_cover & forest_cover in case of mishaps
          saveRDS(all_cover, file = paste0(out_path_cover, rastr_source, '_rawCover_', r, 'm_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
          saveRDS(forest_cover, file = paste0(out_path_cover, rastr_source, '_rawForest_', r, 'm_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
        
          all_cover_cvr = lapply(all_cover, '[[', 1)
          all_cover_badPx = lapply(all_cover, '[[', 2)
          
          # join coordinates 
            all_cover_cvrCoords = lapply(c(1:length(all_cover_cvr)),
                                         function(co){ nd = unlist(all_cover_badPx[[co]]);
                                                       if( identical(nd, integer(0)) == F ){
                                                         ck = cbind( pol_loc_chunks[[co]][-nd,], all_cover_cvr[[co]] );
                                                       } else {
                                                         ck = cbind( pol_loc_chunks[[co]], all_cover_cvr[[co]] );
                                                       }
                                                      return(ck)
                                                     })
            
            forest_cover_cvrCoords = lapply(c(1:length(forest_cover)),
                                             function(co){ nd = unlist(all_cover_badPx[[co]]);
                                                           if( identical(nd, integer(0)) == F ){
                                                             ck = cbind( pol_loc_chunks[[co]][-nd,], forest_cover[[co]][-nd,] );
                                                           } else {
                                                             ck = cbind( pol_loc_chunks[[co]], forest_cover[[co]] );
                                                           }
                                                          return(ck)
                                                         })
          
          all_cover_df = bind_rows(all_cover_cvrCoords)
          forest_cover_df = bind_rows(forest_cover_cvrCoords)
        
          all_cover_df = replace(all_cover_df, is.na(all_cover_df), 0)
          forest_cover_df = replace(forest_cover_df, is.na(forest_cover_df), 0)
        
      if(drop_nuisance_cover == F){
        #note: often times rowSums(other_cover) < 100 for a given assemblage, because in all rasters, the ocean has value of NA
          # rescale such that rowSums = 100 to compensate (and eliminate small, <1% discrepancies for rows very close to 100%)

        all_cover_scaled_df = all_cover_df %>% select(!c(long, lat)) / rowSums(full_cover_labels %>% select(!c(long, lat)) )
          
      } else{ # drop nuisance cover types
        all_cover_scaled_df = all_cover_df
        
        if( sum(nuisance_cover %in% colnames(all_cover_scaled_df)) > 0 ){
          all_cover_scaled_df[ nuisance_cover[nuisance_cover %in% colnames(all_cover_scaled_df)] ] = NULL
        }
        
        all_cover_scaled_df = all_cover_scaled_df %>% select(!c(long, lat)) / rowSums(all_cover_scaled_df %>% select(!c(long, lat)) )
        all_cover_scaled_df = replace(all_cover_scaled_df, is.na(all_cover_scaled_df), 0) # necessary because above will return NaN if denominator is 0
        all_cover_scaled_df = data.frame(long = all_cover_df$long, lat = all_cover_df$lat, all_cover_scaled_df)
      }
  }
        
    # drop anything in full_cover_labels with rowSums == 0 (may result because only cover data retrieved was for nuisance classes, or similar)
      no_cvr_dat = which( rowSums( all_cover_scaled_df %>% select(!c(long, lat)) ) == 0)
    
      if(identical(no_cvr_dat, integer(0)) == F ){ # need conditional b/c action below will delete full_cover_labels if no_cvr_dat is interger(0)
        all_cover_scaled_df = all_cover_scaled_df[-no_cvr_dat, ] 
        forest_cover_df = forest_cover_df[-no_cvr_dat,] # need to do this up here if joining coordinates up top
      }

  # bind cover types to prep for ML
    full_cover_labels = full_join(all_cover_scaled_df, forest_cover_df, by = c('long', 'lat'))
      
    # rescale ETS & STS columns to be proportionate to total tree cover from Copernicus data
      full_cover_labels$ETS = full_cover_labels$ETS * full_cover_labels$Tree
      full_cover_labels$STS = full_cover_labels$STS * full_cover_labels$Tree
      
    # perfom final rescale, excluding Tree so it is not treated as coequal to its subcategories
      full_cover_labels_scaled = full_cover_labels %>% select(!c(long, lat, Tree)) / rowSums(full_cover_labels %>% select(!c(long, lat, Tree)))
      full_cover_labels_scaled = data.frame(long = full_cover_labels$long, lat = full_cover_labels$lat,
                                            full_cover_labels_scaled, Tree = full_cover_labels$Tree)
  # save cover data for ML
    saveRDS(full_cover_labels_scaled, file = paste0(out_path_cover, rastr_source, '_coverData_ML_', r, 'm_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
    saveRDS(no_cvr_dat, file = paste0(out_path_cover, rastr_source, '_badCover_', r, 'm_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
    