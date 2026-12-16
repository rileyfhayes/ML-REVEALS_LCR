# a script to extract proportional coverage of forest types within buffer around a surface pollen sample
# unlike other ForestComp function, which is designed to rely upon Copernicus Forest Type raster, this one uses USFS TreeMap data product
# TreeMap uses an ML approach to assign forested 30 m pixels across lower 48 states forest attributes observed at the most similar USFS FIA plot
# note that there are two 'forest codes' assigned in TreeMap: FORTYPCD, a code assigned by FIA algorithm to plots, and FLDTYPCD, a code assigned by teams inspecting plots in the field
# note also that TreeMap does not have data for pixels with <10% woody cover, so assignment of ETS/STS to those is still somewhat unclear
# without further modification, I suppose that the assumption is that ETS:STS ratio would be the same there as in wood-ier pixels

# not actually sure this *needs* to be a separate function from the one written with Copernicus tree types in mind
# actually, maybe it does. Extent of TreeMap raster != extent of Copernicus basic cover raster, so extraction needs to be done separately
# buffers also need to be projected, etc. I imagine little things like that will pop up here
# wait, why does overall tree fraction even get extracted in here? Can't info from forest raster be joined to that later, outside function?
# I think I had set it up this way b/c in *just* Copernicus data, cells always match exactly between tree & forest extraction operations, so it's convenient but not strictly necessary

# buff should be a spatVect object containing buffer area around pollen site(s)
  # can't be sf up-front anymore because spatVect may require projection
# tpath is a path to the fractional tree cover raster
# fpath is a path to the discrete forest type raster
# fcodes is a data.frame containing names of numeric forest type codes
  # note: that data.frame MUST contain columns named 'values' (the codes) and 'shortname' (the brief names)
# f_trgt is the forest type classifiction you wish to extract from TreeMap. Should be FORTYPCD or FLDTYPCD

# note: output of this function will ALWAYS sum to 100, because it gives frequencies of discrete forest types in buffer

extractForest_TreeMap = function(buff, fpath, fcodes, f_trgt){
  # read rasters
    frst_r = rast(fpath)
  
  # extract tree attribute table
    tr_attrb_full = terra::cats(frst_r)[[1]]
    
    # subset for desired forest category scheme
      if(f_trgt == 'FORTYPCD'){
        tr_attrb = data.frame( TM_ID = tr_attrb_full$TM_ID,
                               FORTYPCD = tr_attrb_full$FORTYPCD)
      } else if(f_trgt == 'FLDTYPCD'){
        tr_attrb = data.frame( TM_ID = tr_attrb_full$TM_ID,
                               FLDTYPCD = tr_attrb_full$FLDTYPCD)
      } else {
        stop('Exectuion halted: desired forest classificaiton scheme not known')
      }
    
  # transform buff objects from spatVect to sf polygons
    f_buff = sf::st_as_sf(buff)
    
    # project buff into crs of the tree & forest rasters, if they do not already match
      if(crs(f_buff) != crs(frst_r)){
       # f_buff = terra::project(buff, crs(frst_r)) # hmm, terra::project seems to be throwing weird errors
        f_buff = st_transform(f_buff, 5070) # TreeMap uses NAD83 / Conus Albers (EPSG:5070) 
      } else {
        f_buff = f_buff
      }
    
  # extract
    # I cannot figure out how to get exact_extract to extract desired forest codes rather than TM_ID
    # that's presumably because TM_ID is the values in the raster layer, whereas forest codes are only in the tree attribute table attached to the raster
    # that table is far smaller than full raster, b/c it's just the FIA plots, so I guess exact_extract cannot use it to intersect
    # terra::extract() does not have that problem so long as forest code is set to active using terra::activeCat(), but it is far(!) slower than exact_extract()
    # also: I'm fairly sure, but not positive, that pixels with value == NaN are those with woody fraction <10%. 
    f_sbst = exact_extract(frst_r, f_buff, include_cell = F) 
    
  # join forest categories on extracted TM_ID  
    #xc = lapply(f_sbst, left_join, tr_attrb, join_by('value' == 'TM_ID'))
    f_sbst = lapply(f_sbst, left_join, tr_attrb, join_by('value' == 'TM_ID'))

  # set column names
    #xd = lapply(xc, setNames, nm = c('TM_ID', 'coverage_fraction', 'forest_cat'))
    f_sbst = lapply(f_sbst, setNames, nm = c('TM_ID', 'coverage_fraction', 'forest_cat'))
    
  # remove pixels with NA forest_cat or forest_cat == 999
    # under FIA guidelines the latter are 'nonstocked', or formerly forested but presently below woody threshold to qualify as such
    #xe = lapply(xd, function(ew){ mw = unique( c( which(is.na(ew$forest_cat)==TRUE), 
     #                                             which(ew$forest_cat == 999) ));
     #                             nw = ew[-mw,]
     #                             return(nw) })
    #rm(xd)
    f_sbst = lapply(f_sbst, function(ew){ mw = unique( c( which(is.na(ew$forest_cat)==TRUE), 
                                               which(ew$forest_cat == 999) ));
                                          nw = ew[-mw,]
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
    xf = lapply(frst_prp, function(a){ bn = left_join(a, fcodes, join_by('forest_cat' == 'ForestTypeCode'))})

  # collapse forest types to ETS / STS, splitting any forest classified as Mix 50/50 between the two  
    frst_typ = lapply(xf, function(b){ co = b %>% select(forest_cat, prop_covr, Type) %>% group_by(Type) %>% summarize(total_typ = sum(prop_covr));
                                       if('Mix' %in% co$Type){
                                          co$total_typ[co$Type == 'ETS'] = co$total_typ[co$Type == 'ETS'] + 0.5 * co$total_typ[co$Type == 'Mix'];
                                          co$total_typ[co$Type == 'STS'] = co$total_typ[co$Type == 'STS'] + 0.5 * co$total_typ[co$Type == 'Mix'];
                                          co = co[-(which(co$Type == 'Mix')), ]};
                                       return(co)
                                      })

  # for assemblages without forest data, manually set ETS & STS to 0
    zeros = which(lapply(frst_typ, nrow) ==0)
    
    for(zo in zeros){
      frst_typ[[zo]] = data.frame( Type = c('ETS', 'STS'),
                                   total_typ = c(0, 0)) }
    
    # transform frst_cover to a single data.frame with a row for each pollen assemblage and a column for each forest type
      #t_frst_typ = lapply(frst_typ, function(g){ k = data.frame( ETS_fraction = g$total_typ[g$Type == 'ETS'],
                                #                                 STS_fraction = g$total_typ[g$Type == 'STS']);
                                                           #        return(k)})
      # actually pretty sure this is better approach, as it ensures each assemblage always has a value for ETS and STS
      t_frst_typ = lapply(frst_typ, function(g){ if('ETS' %in% g$Type){
                                                    eh = g$total_typ[g$Type == 'ETS']
                                                  } else { eh = 0 };
                                                  if('STS' %in% g$Type){
                                                      se = g$total_typ[g$Type == 'STS']
                                                    } else { se = 0 };
                                                    
                                                  k = data.frame( ETS = eh,
                                                                  STS = se)
                                                  return(k)})
        
      df_frst_typ = rbindlist(t_frst_typ, fill = F) # fill = F should be OK because every assemblage should only have ETS + STS
      df_frst_typ = replace(df_frst_typ, is.na(df_frst_typ), 0) # replace NA with 0, as NAs result from rbindlist() fill for regions lacking a forest type
      
      return(df_frst_typ) # rather than returning list of assemblages for which forest cover could not be retrieved, I've here instead manually set STS & ETS for those to 0
      #return(list(df_frst_typ, bad_asm)) # not sure if that's the correct approach, but it means output df has nrow == length of input pol_buffer
}
