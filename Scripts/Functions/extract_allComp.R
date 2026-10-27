# a function to extract coverage fraction of ALL fractional types within buffer around a surface pollen sample
# unlike forests, there is no need to perform additional calculations breaking down tree cover by forest type

# buff should be a sf object containing buffer area around pollen site(s)
# rasts is a list of paths to raster data
# type is a character vector containing the names of cover fractions to be extracted

extract_allComp = function(buff, rast_path, type){
  
    buff = sf::st_as_sf(buff) # TreeMap forest function requires that buff be passed in as spatVect; might as well do the same here
  
    ix_rst = terra::rast(rast_path)
    
    if(length(unique(names(ix_rst)))==1){
      names(ix_rst) = type
    }
    
    # extract
      ix_sbst = exactextractr::exact_extract(ix_rst, buff) 
        
    # replace any value of NA with 0 - if you don't do this, cells with NA for a cover type don't get counted towards mean
      sa = lapply(ix_sbst, function(ew){ ew = replace(ew, is.na(ew), 0); return(ew) })
      
    # if exact_extract() fails to return any data whatsoever for a location, drop it
      bad_px = which(lapply(sa, nrow) == 0)
      if(length(bad_px) > 0){
        sa[bad_px] = NULL
      }

    # multiply fractional cover of each pixel within buffer by proportional weight
       sb = lapply(sa, function(hb){ hb[,-(which(names(hb) == 'coverage_fraction'))] * hb[,which(names(hb) == 'coverage_fraction')] } )
      
      sb_m = lapply(sb, colMeans, na.rm = TRUE)

    # save results   
      cvr_out = bind_rows(sb_m)
      
      mo = sapply(type, grep, names(cvr_out), ignore.case = TRUE)
      colnames(cvr_out)[mo] = type
      
    return(list(cvr_out, bad_px))
}
