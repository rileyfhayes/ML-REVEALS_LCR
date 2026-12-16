# a script to extract proportional coverage of forest types within buffer around a surface pollen sample
# unlike other ForestComp function, which is designed to rely upon Copernicus Forest Type raster, this one uses USFS TreeMap data product
# this one is for Canadian SCANFI dataset
# note that the overall approach here is more similar to extraction function for fractional coverage rastes than other forest type rasters
# that is because, of course, SCANFI gives fractional forest type coverage rather than discrete classification

# buff should be a spatVect object containing buffer area around pollen site(s)
  # can't be sf up-front anymore because spatVect may require projection
# tpath is a path to the fractional tree cover raster
# fpath is a path to the discrete forest type raster
# fcodes is a data.frame containing names of numeric forest type codes

# note: output of this function SHOULD NOT sum to unity. Leave that normalization to the Ensemble function that calls this function

extractForest_SCANFI = function(buff, fpath){
  # first, some definitions
  # leaving these here for now - they ought to be passed as arguments or smthng in future
  # UPDATE: now all these definitions are set in config file if forest_source == 'ensemble'
  # ---------------------------------------------------------------------------#
        #SCANFI_dir = './Data/LCR_calibration/SCANFI/Data/'
        
        #in_path_SCANFI = paste0(SCANFI_dir, list.files(SCANFI_dir, pattern = '.tif$')) # $ in regexp marks end of string
        
        #fcodes = read.csv(paste0('./Data/LCR_calibration/SCANFI/', list.files('./Data/LCR_calibration/SCANFI/', pattern = '.csv')))
        #fcodes$Type = rep(NA, nrow(fcodes))
        #fcodes$Type[fcodes$Evergreen_Deciduous == 'Evergreen'] = 'ETS'
        #fcodes$Type[fcodes$Evergreen_Deciduous == 'Deciduous'] = 'STS'
        #fcodes$Type[fcodes$Evergreen_Deciduous == 'Mix_phenology'] = 'Mix'
        
        #fpath = in_path_SCANFI
  # ---------------------------------------------------------------------------#
  # okay, here's the actual stuff that can go in the function
    frst_r = rast(fpath)
    
    names(frst_r) = c('ETS', 'STS')
    
  # transform buff objects from spatVect to sf polygons
    f_buff = sf::st_as_sf(buff)
    
  # project buff into crs of the tree & forest rasters, if they do not already match
    if(st_crs(f_buff) != st_crs(frst_r)){
      # f_buff = terra::project(buff, crs(frst_r)) # hmm, terra::project seems to be throwing weird errors
      #f_buff = st_transform(f_buff, 3978) # this is not correct crs 
      f_buff = st_transform(f_buff, crs = st_crs(frst_r)) # < --- this is correct way to use sf to extract crs from raster
    } else {
      f_buff = f_buff
    }
    
  # project buff into crs of the tree & forest rasters, if they do not already match
    #if(crs(buff) != crs(frst_r)){
      #f_buff = terra::project(buff, 'epsg:3978') # SCANFI uses NAD83 / Canada Atlas Lambert (EPSG:3978) 
     # f_buff = terra::project(buff, crs(frst_r))
   # } else {
    #  f_buff = buff
    #}
    
  # transform buff objects from spatVect to sf polygons
   # f_buff = sf::st_as_sf(f_buff)
  
  # extract
    f_sbst = exact_extract(frst_r, f_buff, include_cell = F) 
    
    # replace any value of NA with 0 - if you don't do this, cells with NA for a cover type don't get counted towards mean
      #sa = lapply(f_sbst, function(ew){ ew = replace(ew, is.na(ew), 0); return(ew) })
      f_sbst = lapply(f_sbst, function(ew){ ew = replace(ew, is.na(ew), 0); return(ew) })
    
    # if exact_extract() fails to return any data whatsoever for a location, manually substitute 0 for all cover types + coverage_fraction
      f_sbst = lapply(f_sbst, function(bp){
        if(nrow(bp)==0){
          col_names = colnames(bp);
          bb = as.data.frame(matrix(0, nrow = 1, ncol = ncol(bp)));
          colnames(bb) = col_names;
          bp = bb; # converts from logical to numeric
        }
        return(bp)
      })
      
      #bad_px = which(lapply(f_sbst, nrow) == 0)
      #if(length(bad_px) > 0){
       # f_sbst[bad_px] = NULL # O, OOPS; because this deletes bad_px from list, df eventually returned will have incorrect dimensions
       # for(bp in bad_px){
       #   bp_rplc = as.data.frame( matrix(0, nrow = 1, ncol = ncol(f_sbst[[bp]])) )
       #   colnames(bp_rplc) = colnames(f_sbst[[bp]])
          
       #   f_sbst[[bp]] = rbind(f_sbst[[bp]], bp_rplc)
       # }
     # }

    # multiply fractional cover of each pixel within buffer by proportional weight
      # 
      f_sbst = lapply(f_sbst, function(hb){ hb[,-(which(names(hb) == 'coverage_fraction'))] * hb[,which(names(hb) == 'coverage_fraction')] } )
      
      #sb_m = lapply(sb, colMeans, na.rm = TRUE)
      #rm(sb) # delete sb to save memory?
      sb_m = lapply(f_sbst, colMeans, na.rm = TRUE)
      rm(f_sbst)
    
  # return sum of coverage fraction for each forest type
    #frst_px = lapply(xe, function(y){ y %>% select(coverage_fraction, forest_cat) %>% group_by(forest_cat) %>% summarise(total_covr = sum(coverage_fraction))} )
    
  # divide total_covr of each forest type by sum(total_covr)
    #frst_prp = lapply(frst_px, function(z){ z$prop_covr = z$total_covr / sum(z$total_covr); return(z)} )
  
  # join forest codes onto frst_prp to reduce to ETS / STS
    # use fcodes to convert to ETS / STS breakdown
    # UPDATE: if condensing the rasters to ETS/STS beforehand, this step is effectively skipped
    
   # frst_typ = lapply(sb_m, function(vh){
              # reorder sb_m to force a match to order of rows in fcodes table
   #             ordr = sapply(fcodes$ForestType, grep, names(vh));
  #              fh = vh[ordr];
              # get %ETS & STS of all forested pixels
    #            ETS = sum(fh[fcodes$Type == 'ETS']) / sum(vh);
    #            STS = sum(fh[fcodes$Type == 'STS']) / sum(vh);
                
     #           f_typ = data.frame(ETS = ETS, STS = STS)
                
       #         return(f_typ)
     #           })
    
    frst_typ = lapply(sb_m, function(vh){ bo = data.frame(ETS = vh['ETS'], STS = vh['STS']); return(bo)})
    
    #xf = lapply(frst_prp, function(a){ bn = left_join(a, fcodes, join_by('forest_cat' == 'ForestTypeCode'))})
    
  # collapse forest types to ETS / STS, splitting any forest classified as Mix 50/50 between the two  
    #frst_typ = lapply(xf, function(b){ co = b %>% select(forest_cat, prop_covr, Type) %>% group_by(Type) %>% summarize(total_typ = sum(prop_covr));
                                    #   if('Mix' %in% co$Type){
                                     #     co$total_typ[co$Type == 'ETS'] = co$total_typ[co$Type == 'ETS'] + 0.5 * co$total_typ[co$Type == 'Mix'];
                                    #      co$total_typ[co$Type == 'STS'] = co$total_typ[co$Type == 'STS'] + 0.5 * co$total_typ[co$Type == 'Mix'];
                                      #    co = co[-(which(co$Type == 'Mix')), ]};
                                     #  return(co)
                                    #  })
    
    
  # if assemblages lack forest data, manually set ETS & STS to 0
    # pretty sure those ought to have been caught in the lapply(f_sbst, function(bp)) step, but can keep this here in case I'm mistaken
    zeros = which(lapply(frst_typ, nrow) ==0)
    
    for(zo in zeros){
      frst_typ[[zo]] = data.frame( Type = c('ETS', 'STS'),
                                   total_typ = c(0, 0)) }
    
    # transform frst_cover to a single data.frame with a row for each pollen assemblage and a column for each forest type
      #t_frst_typ = lapply(frst_typ, function(g){ k = data.frame( ETS_fraction = g$total_typ[g$Type == 'ETS'],
                                                   #              STS_fraction = g$total_typ[g$Type == 'STS']);
                                                                   #colnames(k) = as.character(t(g[,1]));
                                                                  # return(k)})
        
      df_frst_typ = rbindlist(frst_typ, fill = F) 
      df_frst_typ = (df_frst_typ / rowSums(df_frst_typ)) * 100 # for consistency with TreeMap & AK operations, scale df_frst_typ to percentages that sum to 100
      df_frst_typ = replace(df_frst_typ, is.na(df_frst_typ), 0) # replace NA with 0, as NAs result from rbindlist() fill for regions lacking any forests
      
      return(df_frst_typ) # rather than returning list of assemblages for which forest cover could not be retrieved, I've here instead manually set STS & ETS for those to 0
      #return(list(df_frst_typ, bad_asm)) # not sure if that's the correct approach, but it means output df has nrow == length of input pol_buffer
}
