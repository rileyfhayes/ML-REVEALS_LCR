# a script to extract coverage of forest types at individual points
# exact_extract thus unnecessary (and in fact doesn't work) because geometries are not polygons

extract_forestComp_points = function(points, rasts, fcodes){
  
  # determine which raster is tree cover and which is forest types
    tr_r = grep('Tree-CoverFraction-layer', lapply(rasts, terra::names))
    frst_r = grep('Forest-Type-layer', lapply(rasts, terra::names))
    
  # extract
    cat('extracting fractional tree cover...')
    tree_sbst = terra::extract(rasts[[tr_r]], points) 
    
    cat('extracting forest types...')
    forst_sbst = terra::extract(rasts[[frst_r]], points) 

    xc = inner_join(tree_sbst, forst_sbst, by = 'ID')
      
    #xc = lapply(c(1:dim(buff)[1]), function(ds){ as.data.frame(inner_join(tree_sbst[[ds]], forst_sbst[[ds]], by = c('cell', 'coverage_fraction')) ) } )
    xd = setNames(xc, nm = c('cell', 'tree_fraction', 'forest_type'))
    xd = tibble(xd)
    
  # replace value for unforested cells with NA with 0
    xd[,'tree_fraction'] = replace(xd[,'tree_fraction'], is.na(xd[,'tree_fraction']), 0)
    
  # reformat output to be tibble of sites x forest types    
    moo = as.data.table(reshape2::melt(xd, id.vars = c('cell', 'forest_type'), measure.vars = c('tree_fraction')))
    boo = dcast(moo,  cell ~ forest_type, value.var = 'value')
    boo = replace(boo, is.na(boo), 0) # replace NA values with 0
    
    boo = boo[,-(names(boo) %in% c('cell'))] # drop cell column for consistency w/ other functions
    colnames(boo) = suppressWarnings(as.integer(colnames(boo))) # match below only works if this is a true NA, NOT a character value of "NA"
        
    colnames(boo) = fcodes$shortName[match(colnames(boo), fcodes$value)]

    return(boo)
}
