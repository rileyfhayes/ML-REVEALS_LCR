# a script to extract coverage fraction of non-forest types within buffer around a surface pollen sample
# unlike forests, there is no need to perform additional calculations breaking down tree cover by forest type

# buff should be a sf object containing buffer area around pollen site(s)
# rasts is a list of rasters, containing at minimum (1) a fractional woody cover raster and (2) a forest type raster\
# type is a character vector containing names of cover fractions to be extracted

extract_nonforestComp = function(buff, rasts, type){
  # note: might consider just passing the 'grep' argument to this function so use can choose what to extract
    cvr_out = as_tibble(matrix(nrow = dim(buff)[1], ncol = length(type)), .cols = type)
    colnames(cvr_out) = tolower(type)
  
    for(vo in 1:length(type)){
      ix_r = grep(type[vo], lapply(rasts, terra::names), ignore.case = T)
    
      # extract
        cat(paste0('extracting fractional ', tolower(type[vo]), ' cover...'))
        ix_sbst = exact_extract(rasts[[ix_r]], buff#,
                               # include_xy = T # NOTE: if you'd like to include long & lat in output, you need to restructure sb & sb_m
                                ) 
        
      # replace any value of NA with 0 - if you don't do this, cells with NA for a cover type don't get counted towards mean
        sa = lapply(ix_sbst, function(ew){ ew[,'value'] = replace(ew[,'value'], is.na(ew[,'value']), 0);
                               return(ew)})
      
      # multiply fractional cover of each pixel within buffer by proportional weight
        sb = lapply(sa, function(hb){ cbind(hb, 'weighted_value' = hb[,'value'] * hb[,'coverage_fraction']) } )
        sb_m = lapply(sb, function(vb){ mean(vb[,3], na.rm = F) }) # ACTUALLY, i don't know if you can simply use mean() here
                                                                   # UNLESS you replace NA with 0 for all values
        
        cvr_out[,vo] = unlist(sb_m)
      }
    return(cvr_out)
}
