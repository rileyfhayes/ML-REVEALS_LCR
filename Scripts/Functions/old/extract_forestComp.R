# a script to extract proportional coverage of forest types within buffer around a surface pollen sample
# sum of that coverage (proportionate_forest_coverage column of frst_cvr returned by this function) is identical to total woody tree fraction of tree raster

# buff should be a sf object containing buffer area around pollen site(s)
# rasts is a list of rasters, containing at minimum (1) a fractional woody cover raster and (2) a forest type raster
# fcodes is a data.frame containing names of Copernicus numeric forest type codes
  # note: that data.frame MUST contain columns named 'values' (the codes) and 'shortname' (the brief names)

extract_forestComp = function(buff, rasts, fcodes){
  
  # determine which raster is tree cover and which is forest types
    tr_r = grep('Tree-CoverFraction-layer', lapply(rasts, terra::names))
    frst_r = grep('Forest-Type-layer', lapply(rasts, terra::names))
    
  # extract
    cat('extracting fractional tree cover...')
    tree_sbst = exact_extract(rasts[[tr_r]], buff, include_cell = T) 
    
    cat('extracting forest types...')
    forst_sbst = exact_extract(rasts[[frst_r]], buff, include_cell = T) 

  # UNECESSARY; using an inner_join on cell_id & coverage_fraction is beter approach
    # check if the pixels in tree_sbst and forst_sbst are in the same order
      # most straightforward check is to test whether proportional coverage column is identical for both 
      # if( all(unlist( lapply(c(1:dim(buff)[1]), function(yr){ all(tree_sbst[[yr]][,2] == forst_sbst[[yr]][,2]) } ))) == T ){
        #  xc = lapply(c(1:dim(buff)[1]), function(ds){ as.data.frame(cbind( 'value' = tree_sbst[[ds]][,1],
        #                                                                    'coverage_fraction' = tree_sbst[[ds]][,2],
        #                                                                    'forest_type' = forst_sbst[[ds]][,1])) })
       # } else { stop('ERROR: pixel identify mismatch during extraction from tree fraction and forest type rasters') }
      
    xc = lapply(c(1:dim(buff)[1]), function(ds){ as.data.frame(inner_join(tree_sbst[[ds]], forst_sbst[[ds]], by = c('cell', 'coverage_fraction')) ) } )
    xd = lapply(xc, setNames, nm = c('value', 'cell', 'coverage_fraction', 'forest_type'))
    
  # replace value for unforested cells with NA with 0
    xe = lapply(xd, function(ew){ ew[,'value'] = replace(ew[,'value'], is.na(ew[,'value']), 0);
                                  #ew[,'forest_type'] = replace(ew[,'forest_type'], is.na(ew[,'forest_type']), 6)
                           return(ew) })
    
  # multiply tree fraction of each pixel within buffer by proportional weight
    vg = lapply(xe, function(hb){ cbind(hb, 'weighted_value' = hb[,'value'] * hb[,'coverage_fraction']) } )
  
    #vg = lapply(tree_sbst, function(hb){ hb[,1] * hb[,2]} ) 
    #sm = lapply(vg, mean)
    
    
    #vg = lapply(vg, function(hb){ hb$forest_type[is.na(hb$forest_type)==T] = 6 } )
    #lapply(vg, function(hb){ hb[,'forest_type'] = replace_na(hb$forest_type, 6) } )
    
    # MAY BE NECESSARY; DON'T DELETE
      #vg = lapply(vg, function(x){ x[is.na(x) == T] = 6; return(x) }) # replace the forest type NA with numeric id 6
    
    #moo = aggregate(weighted_value ~ forest_type, hb, FUN = mean, na.rm = F)
    
    #boo = aggregate(weighted_value ~ forest_type, kn, FUN = function(x){ c(mn = mean(x), n = length(x)) })
    
    #boo = lapply(vg, function(y){  aggregate(weighted_value ~ forest_type, y, FUN = function(x){ c(mn = mean(x), n = length(x)) }) })
    
    
    #voo = kn %>% group_by(forest_type) %>% summarise(avg_weighted_coverage = mean(weighted_value), n = n())
    
    # for each forest type, retrieve average tree fraction of pixels belonging to that forest type
    # note: following line requires dplyr
      frst_px = lapply(vg, function(y){ y %>% group_by(forest_type) %>% summarise(avg_pixel_fraction = mean(weighted_value), n = n()) })
      
    # drop the non-forest pixels (i.e. forest_type is NA) < - NO, don't do this, because otherwise values won't match total woody fraction
      # actually better approach (implemented) is to swap them with 0 earlier
      #only_frst_px = lapply(frst_px, function(bv){ bv[-which(is.na(bv$forest_type==T)), ]})
      #only_frst_px = lapply(frst_px, function(bv){ bv[-which(bv$forest_type==6), ]})
    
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
      
      return(df_frst_cvr)
}
