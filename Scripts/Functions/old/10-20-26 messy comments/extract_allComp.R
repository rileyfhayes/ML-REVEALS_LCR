# a function to extract coverage fraction of ALL fractional types within buffer around a surface pollen sample
# unlike forests, there is no need to perform additional calculations breaking down tree cover by forest type
# compared to function extract_nonforestComp(), this one eliminates inner loop so it can be applied in parallel across type input

# looks like best parallel architecture would be to assign a chunk of pollen data to each worker, NOT a different cover type
# so, let's retain the original loop here

# buff should be a sf object containing buffer area around pollen site(s)
# rasts is a list of paths to raster data. DO NOT PASS A RASTER
# type is a character vector containing the names of cover fractions to be extracted

extract_allComp = function(buff, rast_path, type){
  # note: might consider just passing the 'grep' argument to this function so use can choose what to extract
    #cvr_out = tibble::as_tibble(matrix(nrow = dim(buff)[1], ncol = length(type)), .name_repair = 'unique')
    #cvr_out = as.data.frame(matrix(nrow = dim(buff)[1], ncol = 1))
    #colnames(cvr_out) = tolower(type)
  
    buff = sf::st_as_sf(buff) # TreeMap forest function requires that buff be passed in as spatVect; might as well do the same here
  
    #for(vo in 1:length(type)){
    #ix_r = grep(type[vo], rast_path, ignore.case = T)
    
    #ix_rst = terra::rast(rast_path[ix_r])
    ix_rst = terra::rast(rast_path)
    
    if(length(unique(names(ix_rst)))==1){
      names(ix_rst) = type
    }
    
    # extract
      #cat(paste0('extracting fractional ', tolower(type[vo]), ' cover...'))
      ix_sbst = exactextractr::exact_extract(ix_rst, buff) 
        
    # replace any value of NA with 0 - if you don't do this, cells with NA for a cover type don't get counted towards mean
     # sa = lapply(ix_sbst, function(ew){ ew[,'value'] = replace(ew[,'value'], is.na(ew[,'value']), 0);
                          #  return(ew)})
      sa = lapply(ix_sbst, function(ew){ ew = replace(ew, is.na(ew), 0); return(ew) })
      
    # if exact_extract() fails to return any data whatsoever for a location, drop it
      bad_px = which(lapply(sa, nrow) == 0)
      if(length(bad_px) > 0){
        sa[bad_px] = NULL
      }

    # multiply fractional cover of each pixel within buffer by proportional weight
      #sb = lapply(sa, function(hb){ cbind(hb, 'weighted_value' = hb[,'value'] * hb[,'coverage_fraction']) } )
       sb = lapply(sa, function(hb){ hb[,-(which(names(hb) == 'coverage_fraction'))] * hb[,which(names(hb) == 'coverage_fraction')] } )
      
      #sb_m = lapply(sb, function(vb){ mean(vb[,3], na.rm = F) })
      sb_m = lapply(sb, colMeans, na.rm = TRUE)

    # save results   
      #cvr_out[,vo] = unlist(sb_m)
      cvr_out = bind_rows(sb_m)
      
      mo = sapply(type, grep, names(cvr_out), ignore.case = TRUE)
      colnames(cvr_out)[mo] = type
      
      #}
    return(list(cvr_out, bad_px))
}
