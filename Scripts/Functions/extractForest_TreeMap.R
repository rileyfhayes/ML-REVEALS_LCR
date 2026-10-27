# a script to extract proportional coverage of forest types within buffer around a surface pollen sample
# unlike other ForestComp function, which is designed to rely upon Copernicus Forest Type raster, this one uses USFS TreeMap data product
# TreeMap uses an ML approach to assign forested 30 m pixels across lower 48 states forest attributes observed at the most similar USFS FIA plot
# note that there are two 'forest codes' assigned in TreeMap: FORTYPCD, a code assigned by FIA algorithm to plots, and FLDTYPCD, a code assigned by teams inspecting plots in the field
# note that TreeMap does not have data for pixels with <10% woody cover, so assumption is that ETS:STS ratio is same as in wood-ier pixels

# buff should be a spatVect object containing buffer area around pollen site(s)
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
        f_buff = st_transform(f_buff, 5070) # TreeMap uses NAD83 / Conus Albers (EPSG:5070) 
      } else {
        f_buff = f_buff
      }
    
  # extract
    f_sbst = exact_extract(frst_r, f_buff, include_cell = F) 
    
  # join forest categories on extracted TM_ID  
    f_sbst = lapply(f_sbst, left_join, tr_attrb, join_by('value' == 'TM_ID'))

  # set column names
    f_sbst = lapply(f_sbst, setNames, nm = c('TM_ID', 'coverage_fraction', 'forest_cat'))
    
    f_sbst = lapply(f_sbst, function(ew){ mw = unique( c( which(is.na(ew$forest_cat)==TRUE), 
                                               which(ew$forest_cat == 999) ));
                                          nw = ew[-mw,]
                                        return(nw) })

  # return sum of coverage fraction for each forest_cat 
    frst_px = lapply(f_sbst, function(y){ y %>% select(coverage_fraction, forest_cat) %>% group_by(forest_cat) %>% summarise(total_covr = sum(coverage_fraction))} )
    rm(f_sbst)
    
  # divide total_covr of each forest type by sum(total_covr)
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
}
