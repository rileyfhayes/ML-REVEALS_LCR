# goal here is to automatically detect which forest cover datasets intersect with
# a pollen source area, then call functions to extract from those data sets and weight
# the outputs according to how much area the source region shares with each data set
# e.g. a source area exactly straddling US-Canada border should extract from TreeMap & SCANFI, 
# then multiply each output by 0.5 and add them together

# buff is pollen buffer 
# geojson_in is path to shapefiles corresponding to cover products

extractForest_Ensemble = function(buff, geojson_in){
  
### --------------------- 1. Read in spatial polygons ---------------------- ###
# create a list of geojsons matching cover products
  poly = lapply( c(1:length(list.files(geojson_in, pattern = '\\.'))), function(gj){
    fil = paste0(geojson_in, '/', list.files(geojson_in)[gj]);
    fil_contnt = readChar(fil,
                          nchars = file.info(fil)$size);
    return(fil_contnt)})
  poly = unlist(poly)
    
# make it a spatVect
  poly_vect = lapply(poly, terra::vect)
  
  # collapse any internal division in geojsons (e.g. state lines)
    dslv_indx = sapply(poly_vect, nrow)
    
    for(gu in which(dslv_indx > 1)){
      poly_vect[[gu]] = terra::aggregate(poly_vect[[gu]])
    }
    
# get index of geojson for each polity
  poly_indxs = unlist(lapply(poly_vect, '[[', 1))
  
  indx_CAN = grep('CAN', poly_indxs)
  indx_AK = grep('AK', poly_indxs)
  indx_US = setdiff(c(1:length(poly_vect)), c(indx_CAN, indx_AK))
  # ^ note: this assumes that there will only be 3 geojsons in directory,
          # and that CAN & AK indices will be accurately determined first
  
### ----------- 2. Check overlap of buff with spatial polygons ------------- ###
# first project buff to common crs
  buffProj_CAN = terra::project(buff, crs(poly_vect[[indx_CAN]]) )
  buffProj_AK = terra::project(buff, crs(poly_vect[[indx_AK]]) )
  buffProj_US = terra::project(buff, crs(poly_vect[[indx_US]]) )
  
# check overlap; note that terra::intersect returns numeric(0) if no overlap, hence conditional
  intrscts_CAN = sapply(seq_along(buffProj_CAN),
                        FUN = function(fv){
                                       ruv = terra::is.related(buffProj_CAN[fv],
                                                               poly_vect[[indx_CAN]],
                                                               relation = 'intersects');
                                    if(ruv == TRUE){
                                       fuv = terra::intersect(buffProj_CAN[fv],
                                                              poly_vect[[indx_CAN]]);
                                       fuw = terra::expanse(fuv) / terra::expanse(buffProj_CAN[fv]);
                              } else { fuw = 0; }
                                return(fuw) })
  
  intrscts_AK = sapply(seq_along(buffProj_AK),
                       FUN = function(fv){
                                      ruv = terra::is.related(buffProj_AK[fv],
                                                              poly_vect[[indx_AK]],
                                                              relation = 'intersects');
                                   if(ruv == TRUE){
                                      fuv = terra::intersect(buffProj_AK[fv],
                                                                   poly_vect[[indx_AK]]);
                                      fuw = terra::expanse(fuv) / terra::expanse(buffProj_AK[fv]);
                             } else { fuw = 0; }
                               return(fuw)  })
  
  intrscts_US = sapply(seq_along(buffProj_US),
                       FUN = function(fv){ 
                                      ruv = terra::is.related(buffProj_US[fv],
                                                              poly_vect[[indx_US]],
                                                              relation = 'intersects');
                                   if(ruv == TRUE){
                                      fuv = terra::intersect(buffProj_US[fv],
                                                             poly_vect[[indx_US]]);
                                      fuw = terra::expanse(fuv) / terra::expanse(buffProj_US[fv]);
                             } else { fuw = 0; }
                               return(fuw)  })
  
# bind to data frame and normalize by rowSum  
# that's b/c ocean is outside country polygons, so intrscts objects may not all sum to 1
# normalizing by total intersected area throws out ocean while maintaining ratio across terrestrial area
  intrscts_df = data.frame(CAN = intrscts_CAN, AK = intrscts_AK, US = intrscts_US)
  intrscts_df = intrscts_df / rowSums(intrscts_df)
  
# preallocate for outputs and direct buffs to approporiate functions for cover calculations
  buff_CAN = buffProj_CAN[which( intrscts_df$CAN > 0)]
  buff_AK = buffProj_AK[which( intrscts_df$AK > 0)]
  buff_US = buffProj_US[which( intrscts_df$US > 0)]
  
  cov_df = data.frame( ETS_CAN = rep(0, nrow(intrscts_df)),
                       STS_CAN = rep(0, nrow(intrscts_df)),
                       ETS_AK = rep(0, nrow(intrscts_df)),
                       STS_AK = rep(0, nrow(intrscts_df)),
                       ETS_US = rep(0, nrow(intrscts_df)),
                       STS_US = rep(0, nrow(intrscts_df)))
  
  # rather than using else statement, just preallocate empty object then replace it if any buff match that polygon
  cov_CAN = data.frame(ETS = rep(0, nrow(intrscts_df)),
                       STS = rep(0, nrow(intrscts_df)))
  
  if(length(buff_CAN) > 0 ){ cov_CAN = extractForest_SCANFI(buff = buff_CAN,
                                                            fpath = in_path_SCANFI)}
  
  cov_AK = data.frame(ETS = rep(0, nrow(intrscts_df)),
                      STS = rep(0, nrow(intrscts_df)))
  
  if(length(buff_AK) > 0 ){ cov_AK = extractForest_AK(buff = buff_AK,
                                                      fpath = in_path_AK,
                                                      fcodes = AK_fcodes)}
  
  cov_US = data.frame(ETS = rep(0, nrow(intrscts_df)),
                      STS = rep(0, nrow(intrscts_df)))
  
  if(length(buff_US) > 0 ){ cov_US = extractForest_TreeMap(buff = buff_US,
                                                           fpath = in_path_US,
                                                           fcodes = TreeMap_fcodes,
                                                           f_trgt = 'FORTYPCD')}
  
 # combine outputs from each extraction, weighted by area of overlap
  cov_df$ETS_CAN[ which( intrscts_df$CAN > 0) ] = cov_CAN$ETS
  cov_df$STS_CAN[ which( intrscts_df$CAN > 0) ] = cov_CAN$STS
  cov_df$ETS_AK[ which( intrscts_df$AK > 0) ] = cov_AK$ETS
  cov_df$STS_AK[ which( intrscts_df$AK > 0) ] = cov_AK$STS
  cov_df$ETS_US[ which( intrscts_df$US > 0) ] = cov_US$ETS
  cov_df$STS_US[ which( intrscts_df$US > 0) ] = cov_US$STS
  
  intrscts_out = data.frame( ETS = rep(NA, nrow(intrscts_df)),
                             STS = rep(NA, nrow(intrscts_df)) )
  
  intrscts_out$ETS = (cov_df$ETS_CAN * intrscts_df$CAN) + (cov_df$ETS_AK * intrscts_df$AK)  + (cov_df$ETS_US * intrscts_df$US)
  intrscts_out$STS = (cov_df$STS_CAN * intrscts_df$CAN) + (cov_df$STS_AK * intrscts_df$AK)  + (cov_df$STS_US * intrscts_df$US)
  
  # rescale so ETS and STS sum to unity
    intrscts_out = intrscts_out / rowSums(intrscts_out)
    intrscts_out = replace(intrscts_out, is.na(intrscts_out), 0)
  
return(intrscts_out)
}