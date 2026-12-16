# a function to extract coverage fraction of ALL fractional types within buffer around a surface pollen sample
# unlike forests, there is no need to perform additional calculations breaking down tree cover by forest type
# compared to function extract_nonforestComp(), this is designed for use with terra::app to make operation parallel

# OK, in order to get this parallel, I think I need to pass it raster *filenames*, not objects
# UPDATE: this approach isn't  worthwhile, as it's much faster to extract for all cover types simultaneously than to loop over them

# buff should be a sf object containing buffer area around pollen site(s)
# rasts is a list of rasters, containing at minimum (1) a fractional woody cover raster and (2) a forest type raster\
# type is a character vector of length 1 containing the name of cover fraction to be extracted

extract_allComp = function(pol_indx, rast_path, buff){
  # note: might consider just passing the 'grep' argument to this function so use can choose what to extract
    rst = rast(rast_path)
    #focal_area = ext(-170, -45, 10, 70) # testing indicates that cropping DOES NOT speed this up
    #rst_crop = crop(rst, focal_area)
    #cvr_out = as.data.frame(matrix(nrow = dim(buff)[1], ncol = 1))
    #cvr_out = as.data.frame(matrix(nrow = dim(buff)[1], ncol = 1))
    #colnames(cvr_out) = terra::names(rasts)
    
    
  
    #for(vo in 1:length(type)){
    #ix_r = grep(type[1], lapply(rasts, terra::names), ignore.case = T)
    
    # extract
      #cat(paste0('extracting fractional ', tolower(type[1]), ' cover...'))
      ix_sbst = exact_extract(x = rst, y = buff#, # size of this is 71.6 GB with 3243 assemblages!!!
                               # include_xy = T # NOTE: if you'd like to include long & lat in output, you need to restructure sb & sb_m
                              ) 
        
    # replace any value of NA with 0 - if you don't do this, cells with NA for a cover type don't get counted towards mean
      sa = lapply(ix_sbst, function(ew){ ew[,'value'] = replace(ew[,'value'], is.na(ew[,'value']), 0);
                            return(ew)})
      
    # multiply fractional cover of each pixel within buffer by proportional weight
      sb = lapply(sa, function(hb){ cbind(hb, 'weighted_value' = hb[,'value'] * hb[,'coverage_fraction']) } )
      sb_m = lapply(sb, function(vb){ mean(vb[,3], na.rm = F) }) # ACTUALLY, i don't know if you can simply use mean() here
                                                                   # UNLESS you replace NA with 0 for all values
        
      cvr_out[,1] = unlist(sb_m)
      #}
    return(cvr_out)
}
