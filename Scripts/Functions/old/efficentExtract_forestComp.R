# a script to extract proportional coverage of forest types within buffer around a surface pollen sample
# sum of that coverage (proportionate_forest_coverage column of frst_cvr returned by this function) is identical to total woody tree fraction of tree raster
# unlike previous version of script, this is designed for use with chunked pollen data and attempts to more efficiently handle the raster data

# buff should be a sf object containing buffer area around pollen site(s)
# tpath is a path to the fractional tree cover raster
# fpath is a path to the discrete forest type raster
# fcodes is a data.frame containing names of numeric forest type codes
  # note: that data.frame MUST contain columns named 'values' (the codes) and 'shortname' (the brief names)

extract_forestComp = function(buff, tpath, fpath, fcodes){
  # read rasters
    tr_frst_r = rast(c(tpath, fpath))  
  
  # extract
    tr_frst_sbst = exact_extract(tr_frst_r, buff, include_cell = T) 

  # set column names
    xd = lapply(tr_frst_sbst, setNames, nm = c('tree_value', 'forest_type', 'cell', 'coverage_fraction'))
    
  # replace value for unforested cells with NA with 0
    xe = lapply(xd, function(ew){ ew = replace(ew, is.na(ew), 0); return(ew) }) #note: this will replace forest type NA with 0.
    
  # if exact_extract() fails to return any data whatsoever for a location, drop it
    bad_px = which(lapply(xe, nrow) ==0)
    xe[bad_px] = NULL
    
  # multiply tree fraction of each pixel within buffer by proportional weight
    vg = lapply(xe, function(hb){ cbind(hb, 'weighted_value' = hb[,'tree_value'] * hb[,'coverage_fraction']) } )
  
  # for each forest type, retrieve average tree fraction of pixels belonging to that forest type
  # note: following line requires dplyr
    frst_px = lapply(vg, function(y){ y %>% group_by(forest_type) %>% summarise(avg_pixel_fraction = mean(weighted_value), n = n()) })
      
  # drop the non-forest pixels (i.e. forest_type is NA) < - NO, don't do this, because otherwise values won't match total woody fraction
    # actually better approach (implemented) is to swap them with 0 earlier. At least in Copernicus type 0 is unknown, which gets dropped
    
  # for each forest type, multiply average pixel tree fraction by pixel count to get proportionate coverage of that type
    frst_cvr = lapply(frst_px, function(pl){ pl %>% select(forest_type, avg_pixel_fraction, n) %>% 
                                                    mutate(proportionate_forest_coverage = ((avg_pixel_fraction * n)/sum(n)) ) })
                                                                            # PROBLEM: dividing by n makes the denominator too big
                                                                            # e.g. if you have a large number of NA pixels, those get counted when they shouldn't
                                                                            # this number is supposed to be PROPORTIONATE COVERAGE OF FOREST TYPES WITHIN *FORESTED* PIXELS
                                                                            # might just want to drop all the NA pixels way earlier in this whole operation
      
    # transform frst_cover to a single data.frame with a row for each pollen assemblage and a column for each forest type
      t_frst_cvr = lapply(frst_cvr, function(g){ k = as.data.frame(t(g[,4]));
                                                                   colnames(k) = as.character(t(g[,1]));
                                                                   return(k)})
        
      df_frst_cvr = rbindlist(t_frst_cvr, fill = T) # need fill = T because not all assemblages have all forest types in surrounding region
      colnames(df_frst_cvr) = fcodes$shortName[match(colnames(df_frst_cvr), fcodes$value)]
      df_frst_cvr = replace(df_frst_cvr, is.na(df_frst_cvr), 0) # replace NA with 0, as NAs result from rbindlist() fill for regions lacking a forest type
      
      return(list(df_frst_cvr, bad_px)) # need to also return output identifying pixels from which cover data could not be successfully retrieved
}
