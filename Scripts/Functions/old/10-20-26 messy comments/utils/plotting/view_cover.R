# function to view forest types depicted in TreeMap, SCANFI, or Alaskan data product

# view_pol is the assemblage you'd like to view (i.e. a row of the pollen data data.table)
# view_cvr is the cover data corresponding to that assemblage.
  # Note that this is only used for cover summary printed at top of map: cover plotted *on* map comes from cover rasters used to calculate those values
# map_ext is the amount to which you'd like to expand map beyond the pollen source area of focal assemblage
# r is radius of pollen source area. Will default to value of r set in 00_modernPollen_config.R, if that file has been sourced
# in_path_rast is the path to the raster you'd like to visualize. Among objects sourced from 00_modernPollen_config.R:
  # Copernicus is fract_spatial_dir
  # Alaska is in_path_AK
  # continental US is in_path_US
  # Canada is in_path_CAN
# in_path_rast_crs is the coordinate reference system epsg code of the raster you'd like to visualize
  # actually just try 102008 for all these
  # if looking at an Alaska assemblage, use
  # if looking at a continental US assemblage, use
  # if looking at a Canadian assemblage, use
# if visualizing Copernicus or SCANFI raster, show_class is the name of the desired class
# if abund_hist == TRUE, output will also include a histogram of pollen abundances for all taxa present

view_cover = function(view_pol, view_cvr, r,
                        plot_data, plot_crs,
                        show_class = NULL,
                        abund_hist = FALSE,
                        legend_off = FALSE){
  
  # make some histograms to visualize pollen data for a given surface assemblage
    pol_hist_df = view_pol[,!c('long', 'lat')]
    pol_hist_df$indx = c(1:nrow(pol_hist_df))
    
    pol_hist_df_long = as.data.table(reshape2::melt(pol_hist_df,
                                                    id.vars = 'indx'))
  
  #view_cvr_viz = as.data.table(dplyr::right_join(view_cvr, view_pol, by = c('long', 'lat')))
  #view_cvr_viz = view_cvr_viz[,names(pol_dat):= NULL]
  
  
  #set assemblage buffer
    assm_oi = terra::vect(view_pol[, c('long', 'lat')])
    assm_buff = terra::buffer(assm_oi, r)
  
  # make another buffer, twice as large, to use for total map extent
    aoi_buff = terra::buffer(assm_oi, r*1.5)
    aoi = ext(aoi_buff)
    
  # set path for desired plot data
    if(plot_data == 'Copernicus'){
      in_path_rast = fract_spatial_dir
    }
    
    if(plot_data == 'Alaska'){
      in_path_rast = in_path_AK
    }
    
    if(plot_data == 'Canada_byCover'){
      in_path_rast = in_path_SCANFI
    }
    
    if(plot_data == 'Canada_byTaxon'){
      in_path_rast = in_path_SCANFItaxa
    }
    
    if(plot_data == 'US'){
      in_path_rast = in_path_US
    }

  # set raster crs based on input raster
    # just pick first element to check, since all rasters from a single source should have same CRS
    if(length(list.files(in_path_rast)) == 0) {
      rst = terra::rast(in_path_rast[1])
      rst_crs = st_crs(rst)
    } else {
      rst = terra::rast(paste0(in_path_rast, list.files(in_path_rast))[1] )
      rst_crs = st_crs(rst)
    }
    
  # project aoi based on rst_crs
    #aoi_buff_proj = terra::project(aoi_buff, rst_crs)
    #aoi_proj = ext(aoi_buff_proj)
    
    aoi_buff_proj = sf::st_as_sf(aoi_buff)
    aoi_buff_proj = st_transform(aoi_buff_proj, rst_crs)
    aoi_proj = ext(aoi_buff_proj)
    
  # read in cover raster
    # note: 3x multiplier on window is to prevent projected raster data from misfitting plot area once projected into desired crs
    # e.g. if desired crs would tilt raster relative to original crs, you need to tilt a big area AND THEN crop an area that is 'square' in new crs
    if( plot_data == 'Copernicus'){
      frst_rast = terra::rast(paste0(in_path_rast, list.files(in_path_rast)[ grep(show_class, list.files(in_path_rast)) ]), win = aoi_proj*3)
      map_titl = bquote(.(show_class)[Copernicus])
    }
    
    if( plot_data == 'Canada_byCover'){
      frst_rast = terra::rast(in_path_rast[ grep(show_class, in_path_rast) ], win = aoi_proj*3)
      #map_titl = paste0('SCANFI fractional forest cover, sum: ', show_class)
      map_titl = bquote(.(show_class)[SCANFIv2])
    }
    
    if( plot_data == 'Canada_byTaxon'){
      frst_rast = terra::rast(in_path_rast[ grep(show_class, in_path_rast) ], win = aoi_proj*3)
      #map_titl = paste0('SCANFI fractional forest cover, sum: ', show_class)
      map_titl = bquote(.(show_class)[SCANFIv2])
    }
    
   if(plot_data == 'US'){
     frst_rast = terra::rast(in_path_rast, win = aoi_proj*3)
     #map_titl = 'TreeMap discrete forest type'
     map_titl = bquote(.(show_class)[TreeMap])
   } 
    
    if(plot_data == 'Alaska'){
      frst_rast = terra::rast(in_path_rast, win = aoi_proj*3)
      #map_titl = 'Alaska MODIS discrete forest type'
      map_titl = bquote(.(show_class)[MODIS])
    } 
  
  # project to desired crs
    aoi_buff_proj_mapBounds = terra::project(aoi_buff, plot_crs) # to generate map extent, LARGER than assm_buff_proj
    aoi_proj_mapBounds = ext(aoi_buff_proj_mapBounds) # map extent
    
    assm_oi_proj = terra::project(assm_oi, plot_crs) # assm location projected into desired crs
    assm_buff_proj = terra::project(assm_buff, plot_crs) # assm buffer projected into desired crs
    
    frst_rast_proj = terra::project(frst_rast, plot_crs) # frst_rast projected into desired crs
    frst_rast_proj_crop = terra::crop(frst_rast_proj, aoi_proj_mapBounds) # frst_rast cropped to desired map bounds 
  
  polMap_fct = ggplot() +
    geom_spatraster(data = frst_rast_proj_crop) +
    geom_spatvector(data = assm_buff_proj, fill = NA, color = 'white', lwd = 0.5) +
    geom_spatvector(data = assm_oi_proj, col = 'white', size = 1) +
    scale_fill_continuous(palette = 'viridis', limits = c(0,100)) +
    theme(legend.text = element_text(size = 7)) + # legends will be weird, but I think you can leave editing those outside this function
    labs(title = map_titl)
  
  if(legend_off == TRUE){
    polMap_fct = polMap_fct + guides(fill = 'none')
  }
  
  # if desired, make pollen histogram
  if(is.null(abund_hist == FALSE)){
    polHist_fct = pol_hist_df_long %>%
      filter(value > 0) %>%
      ggplot(aes(x = reorder(variable, value), weight = value)) +
      geom_bar() +
      coord_flip() +
      xlab('abundance') +
      ylab('taxon') #+
    #  ggtitle('Pollen abundance')
  }
  
  # outputs
  if(is.null(abund_hist == FALSE)){
    grid.arrange(polHist_fct, polMap_fct, nrow = 1, widths = c(0.25, 1))
  } else {
    print(polMap_fct)
  }
} 
  
  
  
  
  
  
  
  
  
  
  
  
  
  
# remains of an abandoned, more automated version of this function:
  
  # check which cover product(s) the assemblage intersects
  # this step is pretty long; lifted directly from extractForest_Ensemble
  # create a list of geojsons matching cover products
 #   poly = lapply( c(1:length(list.files(geojson_in, pattern = '\\.'))), function(gj){
  #    fil = paste0(geojson_in, '/', list.files(geojson_in)[gj]);
  #    fil_contnt = readChar(fil,
        #                    nchars = file.info(fil)$size);
  #    return(fil_contnt)})
  #  poly = unlist(poly)
  
  # make it a spatVect
  #  poly_vect = lapply(poly, terra::vect)
  
  # collapse any internal division in geojsons (e.g. state lines)
  #  dslv_indx = sapply(poly_vect, nrow)
      
   # for(gu in which(dslv_indx > 1)){
  #    poly_vect[[gu]] = terra::aggregate(poly_vect[[gu]])
  #  }
  
  # get index of geojson for each polity
  #  poly_indxs = unlist(lapply(poly_vect, '[[', 1))
    
  #  indx_CAN = grep('CAN', poly_indxs)
  #  indx_AK = grep('AK', poly_indxs)
 #   indx_US = setdiff(c(1:length(poly_vect)), c(indx_CAN, indx_AK))
  # ^ note: this assumes that there will only be 3 geojsons in directory,
  # and that CAN & AK indices will be accurately determined first
  
  ### ----------- 2. Check overlap of buff with spatial polygons ------------- ###
  # first project buff to common crs
 #   buffProj_CAN = terra::project(assm_buff, crs(poly_vect[[indx_CAN]]) )
 #   buffProj_AK = terra::project(assm_buff, crs(poly_vect[[indx_AK]]) )
 #   buffProj_US = terra::project(assm_buff, crs(poly_vect[[indx_US]]) )
  
  # check overlap; note that terra::intersect returns numeric(0) if no overlap, hence conditional
#  intrscts_CAN = sapply(seq_along(buffProj_CAN),
         #               FUN = function(fv){
            #              ruv = terra::is.related(buffProj_CAN[fv],
          #                                        poly_vect[[indx_CAN]],
                 #                                 relation = 'intersects');
                   #       if(ruv == TRUE){
              #              fuv = terra::intersect(buffProj_CAN[fv],
                  #                                 poly_vect[[indx_CAN]]);
                    #        fuw = terra::expanse(fuv) / terra::expanse(buffProj_CAN[fv]);
                    #      } else { fuw = 0; }
                   #       return(fuw) })
  
  #intrscts_AK = sapply(seq_along(buffProj_AK),
        #               FUN = function(fv){
        #                 ruv = terra::is.related(buffProj_AK[fv],
          #                                       poly_vect[[indx_AK]],
          #                                       relation = 'intersects');
             #            if(ruv == TRUE){
              #             fuv = terra::intersect(buffProj_AK[fv],
               #                                   poly_vect[[indx_AK]]);
              #             fuw = terra::expanse(fuv) / terra::expanse(buffProj_AK[fv]);
                 #        } else { fuw = 0; }
                 #        return(fuw)  })
  
 # intrscts_US = sapply(seq_along(buffProj_US),
             #          FUN = function(fv){ 
              #           ruv = terra::is.related(buffProj_US[fv],
              #                                   poly_vect[[indx_US]],
                                           #      relation = 'intersects');
              #           if(ruv == TRUE){
                     #      fuv = terra::intersect(buffProj_US[fv],
                           #                       poly_vect[[indx_US]]);
                        #   fuw = terra::expanse(fuv) / terra::expanse(buffProj_US[fv]);
                   #      } else { fuw = 0; }
                  #       return(fuw)  })
  
# haven't finished this; left off here...
  # need to get appropriate in_path_rast for whichever regions buff intersects
  # note: setting aoi as assm_buff + a number may be weird for transnational assm_buff, as different crs require different scales for that number
  # I think thing to do would be to project all relevant rasters to epsg:102008 prior to plotting
   