# a function to extract coverage fraction of ALL fractional types within buffer around a surface pollen sample

# buff should be a sf object containing buffer area around pollen site(s)
# rasts is a raster, already loaded into environment, containing the cover data
# type is a character vector containing the names of cover fractions to be extracted

extract_allComp_MOD44B = function(buff, rast_path, type){
  
# load rasters
  ix_rst = terra::rast(rast_path)

# extract
    ix_sbst = exactextractr::exact_extract(ix_rst, buff)
        
  # replace any value of NA with 0 - if you don't do this, cells with NA for a cover type don't get counted towards mean
    sa = lapply(ix_sbst, function(ew){ ew = replace(ew, is.na(ew), 0); return(ew) })
      
  # MOD44B assigns a value of 200 to water pixels in each raster. Replace that with 0 for each class for purposes of this calculation
    # by changing this to 0 here, rowSums() of cvr_out WILL NOT be 100. Need to rescale function output later
      saa = lapply(ix_sbst, function(ew){ ew = replace(ew, ew == 200, 0); return(ew) })
      
  # if exact_extract() fails to return any data whatsoever for a location, drop it
    bad_px = which(lapply(saa, nrow) == 0)
    saa[bad_px] = NULL
      
  # multiply fractional cover of each pixel within buffer by proportional weight
    sb = lapply(saa, function(hb){ hb[,-(which(names(hb) == 'coverage_fraction'))] * hb[,which(names(hb) == 'coverage_fraction')] } )

    sb_m = lapply(sb, colMeans, na.rm = TRUE)

# save results   
  cvr_out = bind_rows(sb_m)
      
  mo = sapply(type, grep, names(cvr_out), ignore.case = TRUE)
  colnames(cvr_out)[mo] = type

return(list(cvr_out, bad_px))
}
