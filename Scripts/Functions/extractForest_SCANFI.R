# a script to extract proportional coverage of forest types within buffer around a surface pollen sample
# this one is for Canadian SCANFI dataset
# note that the overall approach here is more similar to extraction function for fractional coverage rastes than other forest type rasters
# that is because, of course, SCANFI gives fractional forest type coverage rather than discrete classification

# buff should be a spatVect object containing buffer area around pollen site(s)
  # can't be sf up-front anymore because spatVect may require projection
# tpath is a path to the fractional tree cover raster
# fpath is a path to the discrete forest type raster
# fcodes is a data.frame containing names of numeric forest type codes

extractForest_SCANFI = function(buff, fpath){

    frst_r = rast(fpath)
    
    names(frst_r) = c('ETS', 'STS')
    
  # transform buff objects from spatVect to sf polygons
    f_buff = sf::st_as_sf(buff)
    
  # project buff into crs of the tree & forest rasters, if they do not already match
    if(st_crs(f_buff) != st_crs(frst_r)){
      f_buff = st_transform(f_buff, crs = st_crs(frst_r))
    } else {
      f_buff = f_buff
    }
  
  # extract
    f_sbst = exact_extract(frst_r, f_buff, include_cell = F) 
    
    # replace any value of NA with 0 - if you don't do this, cells with NA for a cover type don't get counted towards mean
      f_sbst = lapply(f_sbst, function(ew){ ew = replace(ew, is.na(ew), 0); return(ew) })
    
    # if exact_extract() fails to return any data whatsoever for a location, manually substitute 0 for all cover types + coverage_fraction
      f_sbst = lapply(f_sbst, function(bp){
        if(nrow(bp)==0){
          col_names = colnames(bp);
          bb = as.data.frame(matrix(0, nrow = 1, ncol = ncol(bp)));
          colnames(bb) = col_names;
          bp = bb; # converts from logical to numeric
        }
        return(bp)
      })
      
    # multiply fractional cover of each pixel within buffer by proportional weight
      f_sbst = lapply(f_sbst, function(hb){ hb[,-(which(names(hb) == 'coverage_fraction'))] * hb[,which(names(hb) == 'coverage_fraction')] } )
      
      sb_m = lapply(f_sbst, colMeans, na.rm = TRUE)
      rm(f_sbst)
    
    frst_typ = lapply(sb_m, function(vh){ bo = data.frame(ETS = vh['ETS'], STS = vh['STS']); return(bo)})

  # if assemblages lack forest data, manually set ETS & STS to 0
    zeros = which(lapply(frst_typ, nrow) ==0)
    
    for(zo in zeros){
      frst_typ[[zo]] = data.frame( Type = c('ETS', 'STS'),
                                   total_typ = c(0, 0)) }
        
      df_frst_typ = rbindlist(frst_typ, fill = F) 
      df_frst_typ = (df_frst_typ / rowSums(df_frst_typ)) * 100 # for consistency with TreeMap & AK operations, scale df_frst_typ to percentages that sum to 100
      df_frst_typ = replace(df_frst_typ, is.na(df_frst_typ), 0) # replace NA with 0, as NAs result from rbindlist() fill for regions lacking any forests
      
      return(df_frst_typ) # rather than returning list of assemblages for which forest cover could not be retrieved, I've here instead manually set STS & ETS for those to 0
      #return(list(df_frst_typ, bad_asm)) # not sure if that's the correct approach, but it means output df has nrow == length of input pol_buffer
}
