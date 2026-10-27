# function to view forest types depicted in TreeMap, SCANFI, or Alaskan data product

# view_pol is the assemblage you'd like to view (i.e. a row of the pollen data data.table)
# view_cvr is the cover data corresponding to that assemblage.
  # Note that this is only used for cover summary printed at top of map: cover plotted *on* map comes from cover rasters used to calculate those values
# r is radius of pollen source area. Will default to value of r set in 00_modernPollen_config.R, if that file has been sourced
# plot_dat is raster data to be visualized
# plot_crs is desired crs of plot
# in_path_rast is the path to the raster you'd like to visualize. Among objects sourced from 00_modernPollen_config.R:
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
      map_titl = bquote(.(show_class)[SCANFIv2])
    }
    
    if( plot_data == 'Canada_byTaxon'){
      frst_rast = terra::rast(in_path_rast[ grep(show_class, in_path_rast) ], win = aoi_proj*3)
      map_titl = bquote(.(show_class)[SCANFIv2])
    }
    
   if(plot_data == 'US'){
     frst_rast = terra::rast(in_path_rast, win = aoi_proj*3)
     map_titl = bquote(.(show_class)[TreeMap])
   } 
    
    if(plot_data == 'Alaska'){
      frst_rast = terra::rast(in_path_rast, win = aoi_proj*3)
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
      ylab('taxon')
  }
  
  # outputs
  if(is.null(abund_hist == FALSE)){
    grid.arrange(polHist_fct, polMap_fct, nrow = 1, widths = c(0.25, 1))
  } else {
    print(polMap_fct)
  }
} 
  
