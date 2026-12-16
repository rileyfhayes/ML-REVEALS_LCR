# a script to extract coverage of land cover types at individual points
# exact_extract thus unnecessary (and in fact doesn't work) because geometries are not polygons

extract_nonforestComp_points = function(points, rasts, type){
  # note: might consider just passing the 'grep' argument to this function so use can choose what to extract
    cvr_out = as_tibble(matrix(nrow = dim(points)[1], ncol = length(type)), .cols = type)
    colnames(cvr_out) = tolower(type)
  
    for(vo in 1:length(type)){
      ix_r = grep(type[vo], lapply(rasts, terra::names), ignore.case = T)
    
      # extract
        cat(paste0('extracting fractional ', tolower(type[vo]), ' cover...'))
        ix_sbst = terra::extract(rasts[[ix_r]], points) 
        
      # replace any value of NA with 0
        sa = replace(ix_sbst,is.na(ix_sbst), 0)
        
      # write
        cvr_out[,vo] = sa[,2]
      }
    return(cvr_out)
}
