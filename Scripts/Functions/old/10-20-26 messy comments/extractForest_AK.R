# a script to extract proportional coverage of forest types within buffer around a surface pollen sample
# unlike other ForestComp function, which is designed to rely upon Copernicus Forest Type raster, this one uses USFS TreeMap data product
# this one is for Alaskan FIA data, which are structurally similar to TreeMap data

# note: output of this function SHOULD NOT sum to unity. Leave that normalization to the Ensemble function that calls this function

extractForest_AK = function(buff, fpath, fcodes){
  # first, some definitions
  # leaving these here for now - they ought to be passed as arguments or smthng in future
  # UPDATE: now all these definitions are set in config file if forest_source == 'ensemble'
  # ---------------------------------------------------------------------------#
      #AK_dir = './Data/LCR_calibration/US FIA Forest Atlas/'
      #in_path_AK = paste0(AK_dir, list.files(AK_dir, pattern = '.tif$')) # $ in regexp marks end of string
      
      #fcodes = forest_codes
    
      # reduce full treemap scheme to major groups, retaining ETS/STS classification according to
      # whichever is most common among the subordinate codes
      #fcodes_reducd = fcodes %>% 
       #                 group_by(ForestTypeCode_Group, ForestType_Group, Type) %>%
        #                summarise(n = length((Type)), .groups = 'drop_last')
      
     # fcodes_reducd = fcodes_reducd %>%
            #            group_by(ForestTypeCode_Group) %>%
            #            slice(which.max(n)) %>%
              #          arrange(ForestTypeCode_Group, ForestType_Group, Type)
  
    # fcodes = fcodes_reducd
      
     # fpath = in_path_AK
  # ---------------------------------------------------------------------------# 
  # read rasters
    frst_r = rast(fpath)
    
    # for some reason it looks like the fir / spruce / mountain hemlock group has value == 270 in this raster
      # I think that ought to be 260; see code definitions in US FIADB User Guide Appendix D
      # see also online version of map: https://www.arcgis.com/apps/mapviewer/index.html?panel=gallery&layers=42318360cea941b3b26a353ae77f6581
      frst_r = terra::subst(frst_r, from = 270, to = 260)
    
    # transform buff objects from spatVect to sf polygons
      f_buff = sf::st_as_sf(buff)
      
    # project buff into crs of the tree & forest rasters, if they do not already match
      if(crs(f_buff) != crs(frst_r)){
        # f_buff = terra::project(buff, crs(frst_r)) # hmm, terra::project seems to be throwing weird errors
        f_buff = st_transform(f_buff, 3857) # AK raster uses WGS 84 / Pseudo-Mercator (EPSG:3857) 
      } else {
        f_buff = f_buff
      }

  # project buff into crs of the tree & forest rasters, if they do not already match
    #if(crs(buff) != crs(frst_r)){
      #f_buff = terra::project(buff, 'epsg:3857') # AK raster uses WGS 84 / Pseudo-Mercator (EPSG:3857) 
     # f_buff = terra::project(buff, crs(frst_r))
    #} else {
    #  f_buff = buff
   # }
    
  # transform buff objects from spatVect to sf polygons
    #f_buff = sf::st_as_sf(f_buff)
  
  # extract
    # I cannot figure out how to get exact_extract to extract desired forest codes rather than TM_ID
    # that's presumably because TM_ID is the values in the raster layer, whereas forest codes are only in the tree attribute table attached to the raster
    # that table is far smaller than full raster, b/c it's just the FIA plots, so I guess exact_extract cannot use it to intersect
    # terra::extract() does not have that problem so long as forest code is set to active using terra::activeCat(), but it is far(!) slower than exact_extract()
    # also: I'm fairly sure, but not positive, that pixels with value == NaN are those with woody fraction <10%. 
    f_sbst = exact_extract(frst_r, f_buff, include_cell = F) 
    
  # join forest categories on extracted TM_ID  
    #xc = lapply(f_sbst, left_join, tr_attrb, join_by('value' == 'TM_ID'))

  # set column names
    f_sbst = lapply(f_sbst, setNames, nm = c('forest_cat', 'coverage_fraction'))
    
  # remove pixels with NA forest_cat or forest_cat == 999
    # under FIA guidelines the latter are 'nonstocked', or formerly forested but presently below woody threshold to qualify as such
   # xe = lapply(f_sbst, function(ew){ mw = unique( c( which(is.na(ew$forest_cat)==TRUE), 
                             #                     which(ew$forest_cat == 999),
                             #                     which(ew$forest_cat == 0 ))); # for Alaska data forest cat 0 is nonforested
                             #     if(length(mw) >0){ nw = ew[-mw,] } else { nw = ew};
                             #     return(nw) })
    
    f_sbst = lapply(f_sbst, function(ew){ mw = unique( c( which(is.na(ew$forest_cat)==TRUE), 
                                                      which(ew$forest_cat == 999),
                                                      which(ew$forest_cat == 0 ))); # for Alaska data forest cat 0 is nonforested
                                    if(length(mw) >0){ nw = ew[-mw,] } else { nw = ew};
                                    return(nw) })
    
  # if exact_extract() fails to return any data whatsoever for a location, drop it
    #bad_asm = which(lapply(xe, nrow) ==0)
    #xe[bad_asm] = NULL
    
  # return sum of coverage fraction for each forest_cat 
    #frst_px = lapply(xe, function(y){ y %>% select(coverage_fraction, forest_cat) %>% group_by(forest_cat) %>% summarise(total_covr = sum(coverage_fraction))} )
    frst_px = lapply(f_sbst, function(y){ y %>% select(coverage_fraction, forest_cat) %>% group_by(forest_cat) %>% summarise(total_covr = sum(coverage_fraction))} )
    rm(f_sbst)
    
  # divide total_covr of each forest type by sum(total_covr)
    # multiply by 100 to return PERCENTAGE. That's for consistency with SCANFI operations
    # output of this function should then LATER be scaled to values between 0 and 1
    frst_prp = lapply(frst_px, function(z){ z$prop_covr = (z$total_covr / sum(z$total_covr)) * 100; return(z)} )
    
  # join forest codes onto frst_prp to reduce to ETS / STS
    xf = lapply(frst_prp, function(a){ bn = left_join(a, fcodes, join_by('forest_cat' == 'ForestTypeCode_Group'))})
    
  # collapse forest types to ETS / STS, splitting any forest classified as Mix 50/50 between the two  
    frst_typ = lapply(xf, function(b){ co = b %>% select(forest_cat, prop_covr, Type) %>% group_by(Type) %>% summarize(total_typ = sum(prop_covr));
                                       if('Mix' %in% co$Type){
                                          co$total_typ[co$Type == 'ETS'] = co$total_typ[co$Type == 'ETS'] + 0.5 * co$total_typ[co$Type == 'Mix'];
                                          co$total_typ[co$Type == 'STS'] = co$total_typ[co$Type == 'STS'] + 0.5 * co$total_typ[co$Type == 'Mix'];
                                          co = co[-(which(co$Type == 'Mix')), ]};
                                       return(co)
                                      })
    rm(xf)
    
  # for assemblages without forest data, manually set ETS & STS to 0
    zeros = which(lapply(frst_typ, nrow) ==0)
    
    for(zo in zeros){
      frst_typ[[zo]] = data.frame( Type = c('ETS', 'STS'),
                                   total_typ = c(0, 0)) }
    
    # transform frst_cover to a single data.frame with a row for each pollen assemblage and a column for each forest type
      t_frst_typ = lapply(frst_typ, function(g){ if('ETS' %in% g$Type){
                                                                    eh = g$total_typ[g$Type == 'ETS']
                                                                    } else {eh = 0};
                                                                if('STS' %in% g$Type){
                                                                  se = g$total_typ[g$Type == 'STS']
                                                                } else { se = 0};
                                                                 
                                                  k = data.frame( ETS = eh,
                                                                  STS = se)
                                                                   return(k)})
        
      df_frst_typ = rbindlist(t_frst_typ, fill = F) # fill = F should be OK because every assemblage should only have ETS + STS
      df_frst_typ = replace(df_frst_typ, is.na(df_frst_typ), 0) # replace NA with 0, as NAs result from rbindlist() fill for regions lacking a forest type
      
      return(df_frst_typ) # rather than returning list of assemblages for which forest cover could not be retrieved, I've here instead manually set STS & ETS for those to 0
      #return(list(df_frst_typ, bad_asm)) # not sure if that's the correct approach, but it means output df has nrow == length of input pol_buffer
}
