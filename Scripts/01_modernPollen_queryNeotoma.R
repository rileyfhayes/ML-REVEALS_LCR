# purpose of this script is to prepare modern pollen data for ML

### ------------------------------------------------------------------------------------------------------ ###
### ------------------------------------------------ SETUP ----------------------------------------------- ###
### ------------------------------------------------------------------------------------------------------ ###

# Load configuration
  source('./Scripts/00_modernPollen_config.R')

# set up a focal area, either using prepared geojsons or a manually-drawn polygon  
  if(manual_poly == FALSE){
    # create a list of all relevant geojsons you'd like to use for focal area
    pol = lapply( c(1:length(list.files(geojson_in))), function(gj){
                                fil = paste0(geojson_in, '/', list.files(geojson_in)[gj]);
                                fil_contnt = readChar(fil,
                                                      nchars = file.info(fil)$size);
                                return(fil_contnt)})
    pol = unlist(pol)
    
  } else
  if(manual_poly == TRUE){
    # format manually-drawn polygon in geojson format
      pol = paste0('{"type": "Polygon",
                    "coordinates": [[
                    [', long_max, ', ', lat_min, '],
                    [', long_min, ', ', lat_min, '],
                    [', long_min, ', ', lat_max, '],
                    [', long_max, ', ', lat_max, '],
                    [', long_max, ', ', lat_min, ']]]}'
      )
      
      # if a new download is being performed, save this polygon to file
        if(new_dl == T){
          poly_name = paste0('poly_long_', long_min, '_', long_max, '_lat_', lat_min, '_', lat_max, '.geojson')
          pol_sf = geojsonsf::geojson_sf(pol)
          pol_sf = st_cast(pol_sf, to = 'POLYGON')
          
          st_write(pol_sf, paste0('./Data/LCR_calibration/Query_polygons/', poly_name)) 
        }
  }
    
# reformat as sf and break multipolygons into polygons. List has one element per input .geojson
  pol_sf = lapply(pol, function(rg){ pl_sf = geojsonsf::geojson_sf(rg);
                                      pl_sk = st_cast(pl_sf, to = 'POLYGON');
                                      return(pl_sk)
                                    })
  
# create a list containing all the multipolygons that have been broken into individual polygons
  poly_count = sapply(1:length(pol_sf), function(ct){ length(pol_sf[[ct]]$geometry) } )
  pol_sf_final = list()
    
  for(hb in 1:length(pol_sf)){
    pol_sf_final[[hb]] = lapply(1:poly_count[hb], function(ls){ pol_sf[[hb]][ls,] })
  }

### ------------------------------------------------------------------------------------------------------ ###
### ------------------------------------------- QUERY  NEOTOMA ------------------------------------------- ###
### ------------------------------------------------------------------------------------------------------ ###
  
# grab neotoma records corresponding to your region of interest
  modPol_datasets = rep(list(NA), times = length(pol_sf_final))
  modPol_downloads = rep(list(NA), times = length(pol_sf_final))
  
  if(new_dl == T){
    for(d in 1:length(pol_sf_final)){ # loop over list slots
      cat(paste0('Querying Neotoma, current polygon: ', unique(pol_sf[[d]]$name)))
      
        # get data
          modPol_datasets[[d]] = lapply(1:length(pol_sf_final[[d]]),
                                        function(xh){ get_datasets(datasettype = dataset_type,
                                                                           loc = pol_sf_final[[d]][[xh]],
                                                                      all_data = T)})
      
        # identify polygons for which data were successfully recovered
          dat_exist = which(sapply(modPol_datasets[[d]], function(xs){ is.null(xs) == FALSE } ))
         
        # complete download
          modPol_downloads[[d]] = lapply(dat_exist, function(ji){ get_downloads(modPol_datasets[[d]][[ji]] ) })
        }

    # save your downloaded data
      filname = paste0('./Data/Surface_pollen/Neotoma_downloads/NeotomaDL ', dataset_type, ' ', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds')
      saveRDS(modPol_downloads, file = filname)
    } 