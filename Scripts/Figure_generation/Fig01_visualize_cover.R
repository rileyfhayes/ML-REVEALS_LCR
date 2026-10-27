# make a figure for visualizing cover around an assemblage

### ------------------------------------------------------------------------------------------------------ ###
### ----------------------------------------------- CONFIG ----------------------------------------------- ###
### ------------------------------------------------------------------------------------------------------ ###
# call packages
  library(terra)
  library(sp)
  library(tidyterra)
  library(gridExtra)
  library(patchwork)
  
  library(extrafont)
  loadfonts(device = 'win')

# Load configuration
  source('./Scripts/00_modernPollen_config.R')  
  source('./Scripts/Functions/utils/plotting/view_cover.R')
  source('./Scripts/Functions/utils/plotting/CV_results_plots.R')
  
# set font and size for plots
  curr_font = 'Arial'
  curr_font_size = 12

# set seed
  set.seed(9006)
  
# map limits, formatted as c(xmin, xmax, ymin, ymax)
  NA_lim = c(-3513000, 3014000, -1656000, 4433000)

# path for inputs
  in_path_pol = './Data/ML_inputs/pollen/'
  in_path_cover = paste0('./Data/ML_inputs/buff ', r, 'm/')
  
# input for political boundaries
  in_path_politic = paste0('./Data/plot_elements/', list.files('./Data/plot_elements/', pattern = 'lat_long'))

# read list of assemblages for which cover data were irrecoverable
  badCover = readRDS(paste0(in_path_cover, list.files(in_path_cover, pattern = 'badCover')))

# read training data
  pol_dat = readRDS(paste0(in_path_pol, list.files(in_path_pol, pattern = 'surfPolData_ML')))
  covr_dat = readRDS(paste0(in_path_cover, list.files(in_path_cover, pattern = paste0(rastr_source, '_coverData')) ))

# remove badCover from pollen data, which should eliminate any difference in dimensions between pollen and cover
  covr_dat = as.data.table(covr_dat)
  pol_dat = right_join(pol_dat, covr_dat[,c('long', 'lat'), with = FALSE], by = c('long', 'lat'))
  
  if(rastr_source == 'Copernicus'){
    covr_dat[,Tree:=NULL]
  }

covr_types = colnames(covr_dat[,!c('long', 'lat'), with = FALSE]) # make an object containing cover types you've retained  
    
# read in pollen data from lakes & mires, *and* pollen data from big lakes, according to Neotoma lake sizes
    pol_locs_depEnv = readRDS(paste0(in_path_pol, list.files(in_path_pol, pattern = 'surfPolData_depEnvs')))
    pol_locs_depEnv = dplyr::right_join(pol_locs_depEnv, covr_dat[,c('long', 'lat'), with = FALSE], by = c('long', 'lat'))
    
      # drop everything that isn't a lake/mire
        pol_locs_depEnv = pol_locs_depEnv[ pol_locs_depEnv$REVEALS_include == TRUE, ]
        
    lake_area = read.csv('./Data/REVEALS/Neotoma_full_lakeparameters.csv', header = T, check.names = FALSE)
    lake_area = lake_area[,c('siteid', 'Surface area (ha)')]
    colnames(lake_area) = c('siteid', 'lake_area_ha')
        
    pol_locs_NeotomaBigLakes = left_join(pol_locs_depEnv, lake_area, join_by('siteid' == 'siteid'))
    pol_locs_NeotomaBigLakes = pol_locs_NeotomaBigLakes[which(pol_locs_NeotomaBigLakes$lake_area_ha > 48),]
        
### ------------------------------------------------------------------------------------------------------ ###
### ------------------------------------------------ PLOT ------------------------------------------------ ###
### ------------------------------------------------------------------------------------------------------ ###
  assm_plot_indx = 996 # index of site selected for plotting in Figure 1

# create spatial objects and project
  pol_dat_vect = terra::vect(pol_dat, c('long', 'lat'), crs = 'epsg:4326')
  
  pol_dat_vect_proj = sf::st_transform(sf::st_as_sf(pol_dat_vect), 102008)
  pol_dat_vect_proj = terra::vect(pol_dat_vect_proj)

  pol_buff = terra::buffer(pol_dat_vect_proj, width = r)
  
  # now also do this for (a) pollen data from lakes & mires only, and (b) pollen data from Neotoma big lakes only
    lakemire_pol_dat_vect = terra::vect(pol_locs_depEnv, c('long', 'lat'), crs = 'epsg:4326')
    lakemire_pol_dat_vect_proj = sf::st_transform(sf::st_as_sf(lakemire_pol_dat_vect), 102008)
    lakemire_pol_dat_vect_proj = terra::vect(lakemire_pol_dat_vect_proj)
    lakemire_pol_buff = terra::buffer(lakemire_pol_dat_vect_proj, width = r)
    
    NeotomaBigLake_pol_dat_vect = terra::vect(pol_locs_NeotomaBigLakes, c('long', 'lat'), crs = 'epsg:4326')
    NeotomaBigLake_pol_dat_vect_proj = sf::st_transform(sf::st_as_sf(NeotomaBigLake_pol_dat_vect), 102008)
    NeotomaBigLake_pol_dat_vect_proj = terra::vect(NeotomaBigLake_pol_dat_vect_proj)
    NeotomaBigLake_pol_buff = terra::buffer(NeotomaBigLake_pol_dat_vect_proj, width = r)
    
  # add polygon with political boundaries
    politic_latlong = readRDS(in_path_politic)
    politic_proj = sf::st_transform(sf::st_as_sf(politic_latlong), 102008)
    politic_proj = terra::vect(politic_proj)  

# create map of pollen buffer areas used to attribute cover
    surfpol_map = buff_map(pl_buff = pol_buff,
                   add_buff1 = lakemire_pol_buff,
                   add_buff2 = NeotomaBigLake_pol_buff,
                   map_lim = NA_lim,
                   poli_bounds = politic_proj,
                   highlight = NULL) +
                  theme(axis.text.x = element_blank(),
                        text = element_text(family = curr_font, size = curr_font_size))

# continental-scale Copernicus cover
    plot_lyr = 'Tree'
    Copr_rast = terra::rast(paste0(fract_spatial_dir,
                                   list.files(fract_spatial_dir)[ grep(plot_lyr, list.files(fract_spatial_dir)) ] ),
                            win = ext(terra::buffer(pol_dat_vect, width = r)))
    
    Copr_NA = ggplot() +
              geom_spatraster(data = Copr_rast) +
              geom_spatvector(data = pol_buff[assm_plot_indx], fill = 'white') +
              coord_sf(crs = 102008) + # this allows you to avoid projecting
              scale_fill_continuous(palette = 'viridis', na.value = 'transparent', limits = c(0,100)) +
              guides(fill = 'none') +
              xlim(NA_lim[1:2]) +
              ylim(NA_lim[3:4]) +
              theme(text = element_text(family = curr_font, size = curr_font_size))
    
    # export at 1342 x 2250 px to fit template
    continent_plot = surfpol_map + Copr_NA + plot_layout(ncol = 1)
      
    ggsave(plot = continent_plot,  width = 4, height = 6.8, units = 'in', filename ='continent_panel_fig01.png')
    
# copernicus cover
  # note: view_cover() already sets color scale to 0-100  
  Cop_Grass = view_cover(view_pol = pol_dat[assm_plot_indx,], view_cvr = covr_dat[assm_plot_indx,], r = 57000,
                         plot_data = 'Copernicus', plot_crs = 'epsg:102008',
                         show_class = 'Grass',
                         abund_hist = FALSE, legend_off = TRUE) +
              theme(axis.text.x = element_blank(),
                    text = element_text(family = curr_font, size = curr_font_size))
  Cop_Grass = Cop_Grass + scale_x_continuous(breaks = scales::pretty_breaks(n = 3)) + theme(title = element_blank())
    
  Cop_Shrub = view_cover(view_pol = pol_dat[assm_plot_indx,], view_cvr = covr_dat[assm_plot_indx,], r = 57000,
                        plot_data = 'Copernicus', plot_crs = 'epsg:102008',
                        show_class = 'Shrub',
                        abund_hist = FALSE, legend_off = TRUE) +
              theme(axis.text.x = element_blank(),
                    axis.text.y = element_blank(),
                    text = element_text(family = curr_font, size = curr_font_size))
  Cop_Shrub = Cop_Shrub + scale_x_continuous(breaks = scales::pretty_breaks(n = 3)) + theme(title = element_blank())
  
  Cop_Bare = view_cover(view_pol = pol_dat[assm_plot_indx,], view_cvr = covr_dat[assm_plot_indx,], r = 57000,
                        plot_data = 'Copernicus', plot_crs = 'epsg:102008',
                        show_class = 'Bare',
                        abund_hist = FALSE, legend_off = TRUE) +
              theme(axis.text.y = element_blank(),
                    text = element_text(family = curr_font, size = curr_font_size))
  Cop_Bare = Cop_Bare + scale_x_continuous(breaks = scales::pretty_breaks(n = 3)) + theme(title = element_blank())
  
  Cop_Tree = view_cover(view_pol = pol_dat[assm_plot_indx,], view_cvr = covr_dat[assm_plot_indx,], r = 57000,
                        plot_data = 'Copernicus', plot_crs = 'epsg:102008',
                        show_class = 'Tree',
                        abund_hist = FALSE, legend_off = TRUE) +
              theme(#axis.text.y = element_blank(),
                    text = element_text(family = curr_font, size = curr_font_size))
  Cop_Tree = Cop_Tree + scale_x_continuous(breaks = scales::pretty_breaks(n = 3)) + theme(title = element_blank())
  
  Cop_MossLichen = view_cover(view_pol = pol_dat[assm_plot_indx,], view_cvr = covr_dat[assm_plot_indx,], r = 57000,
                        plot_data = 'Copernicus', plot_crs = 'epsg:102008',
                        show_class = 'MossLichen',
                        abund_hist = FALSE, legend_off = TRUE) +
                    theme(axis.text.y = element_blank(),
                          text = element_text(family = curr_font, size = curr_font_size))
  Cop_MossLichen = Cop_MossLichen + scale_x_continuous(breaks = scales::pretty_breaks(n = 3)) + theme(title = element_blank())
  
  # using patchwork library to arrange plot
  # export this at 2238x1500 pixels to fit template
  Cop_plots = Cop_Grass + Cop_Shrub + Cop_Bare + Cop_Tree + Cop_MossLichen + plot_layout(ncol = 3)
  
  ggsave(plot = Cop_plots,  width = 8.5, height = 6, units = 'in', filename ='copernicus_classes_fig01.png')

# note: it may take a minute to reproject data for plot, but it won't take forever
    SCANFI_ETS = view_cover(view_pol = pol_dat[assm_plot_indx,], view_cvr = covr_dat[assm_plot_indx,], r = 57000,
                  plot_data = 'Canada_byCover', plot_crs = 'epsg:102008',
                  show_class = 'ETS',
                  abund_hist = FALSE, legend_off = TRUE) +
                theme(text = element_text(family = curr_font, size = curr_font_size))
    SCANFI_ETS = SCANFI_ETS + scale_x_continuous(breaks = scales::pretty_breaks(n = 3)) + theme(title = element_blank())
    
    SCANFI_STS = view_cover(view_pol = pol_dat[assm_plot_indx,], view_cvr = covr_dat[assm_plot_indx,], r = 57000,
                            plot_data = 'Canada_byCover', plot_crs = 'epsg:102008',
                            show_class = 'STS',
                            abund_hist = FALSE, legend_off = TRUE)  +
                  theme(axis.text.y = element_blank(),
                        text = element_text(family = curr_font, size = curr_font_size))
    SCANFI_STS = SCANFI_STS + scale_x_continuous(breaks = scales::pretty_breaks(n = 3)) + theme(title = element_blank())

    # export this at 2238x1500 pixels to fit template
    SCANTFI_ETS = SCANFI_ETS + theme(text = element_text(family = curr_font, size = curr_font_size))
    SCANTFI_STS = SCANFI_STS + theme(text = element_text(family = curr_font, size = curr_font_size))
    
    SCANFI_classPlots = SCANFI_ETS + SCANFI_STS + plot_layout(ncol = 2)
    
    ggsave(plot = SCANFI_classPlots,  width = 6.8, height = 4, units = 'in', filename ='scanfi_classes_fig01.png')
    
# SCANFI taxon_specific rasters

    # ETS
      SCANFI_whiteredpine = view_cover(view_pol = pol_dat[assm_plot_indx,], view_cvr = covr_dat[assm_plot_indx,], r = 57000,
                                plot_data = 'Canada_byTaxon', plot_crs = 'epsg:102008',
                                show_class = 'whiteRedPine',
                                abund_hist = FALSE, legend_off = TRUE) +
                            theme(text = element_text(family = curr_font, size = curr_font_size))
      SCANFI_whiteredpine = SCANFI_whiteredpine + theme(title = element_blank(), 
                                                        axis.ticks = element_blank(),
                                                        axis.text.x = element_blank(),
                                                        axis.text.y = element_blank())
      
      SCANFI_ponderosa = view_cover(view_pol = pol_dat[assm_plot_indx,], view_cvr = covr_dat[assm_plot_indx,], r = 57000,
                                       plot_data = 'Canada_byTaxon', plot_crs = 'epsg:102008',
                                       show_class = 'ponderosaPine',
                                       abund_hist = FALSE, legend_off = TRUE) +
                         theme(text = element_text(family = curr_font, size = curr_font_size))
      SCANFI_ponderosa = SCANFI_ponderosa + theme(title = element_blank(), 
                                                        axis.ticks = element_blank(),
                                                        axis.text.x = element_blank(),
                                                        axis.text.y = element_blank())
      
      SCANFI_otherConiferous = view_cover(view_pol = pol_dat[assm_plot_indx,], view_cvr = covr_dat[assm_plot_indx,], r = 57000,
                                       plot_data = 'Canada_byTaxon', plot_crs = 'epsg:102008',
                                       show_class = 'otherConiferous',
                                       abund_hist = FALSE, legend_off = TRUE) +
                               theme(text = element_text(family = curr_font, size = curr_font_size))
      SCANFI_otherConiferous = SCANFI_otherConiferous + theme(title = element_blank(), 
                                                  axis.ticks = element_blank(),
                                                  axis.text.x = element_blank(),
                                                  axis.text.y = element_blank())
      
      SCANFI_lodgepolePine = view_cover(view_pol = pol_dat[assm_plot_indx,], view_cvr = covr_dat[assm_plot_indx,], r = 57000,
                                       plot_data = 'Canada_byTaxon', plot_crs = 'epsg:102008',
                                       show_class = 'lodgepolePine',
                                       abund_hist = FALSE, legend_off = TRUE) +
                             theme(text = element_text(family = curr_font, size = curr_font_size))
      SCANFI_lodgepolePine = SCANFI_lodgepolePine + theme(title = element_blank(), 
                                                              axis.ticks = element_blank(),
                                                              axis.text.x = element_blank(),
                                                              axis.text.y = element_blank())
      
      SCANFI_jackPine = view_cover(view_pol = pol_dat[assm_plot_indx,], view_cvr = covr_dat[assm_plot_indx,], r = 57000,
                                       plot_data = 'Canada_byTaxon', plot_crs = 'epsg:102008',
                                       show_class = 'jackPine',
                                       abund_hist = FALSE, legend_off = TRUE) +
                        theme(text = element_text(family = curr_font, size = curr_font_size))
      SCANFI_jackPine = SCANFI_jackPine + theme(title = element_blank(), 
                                                          axis.ticks = element_blank(),
                                                          axis.text.x = element_blank(),
                                                          axis.text.y = element_blank())
      
      SCANFI_douglasFir = view_cover(view_pol = pol_dat[assm_plot_indx,], view_cvr = covr_dat[assm_plot_indx,], r = 57000,
                                       plot_data = 'Canada_byTaxon', plot_crs = 'epsg:102008',
                                       show_class = 'douglasFir',
                                       abund_hist = FALSE, legend_off = TRUE) +
                         theme(text = element_text(family = curr_font, size = curr_font_size))
      SCANFI_douglasFir = SCANFI_douglasFir + theme(title = element_blank(), 
                                                axis.ticks = element_blank(),
                                                axis.text.x = element_blank(),
                                                axis.text.y = element_blank())
      
      SCANFI_blackSpruce = view_cover(view_pol = pol_dat[assm_plot_indx,], view_cvr = covr_dat[assm_plot_indx,], r = 57000,
                                     plot_data = 'Canada_byTaxon', plot_crs = 'epsg:102008',
                                     show_class = 'blackSpruce',
                                     abund_hist = FALSE, legend_off = TRUE) +
                           theme(text = element_text(family = curr_font, size = curr_font_size))
      SCANFI_blackSpruce = SCANFI_blackSpruce + theme(title = element_blank(), 
                                                    axis.ticks = element_blank(),
                                                    axis.text.x = element_blank(),
                                                    axis.text.y = element_blank())
      
      SCANFI_balsamFir = view_cover(view_pol = pol_dat[assm_plot_indx,], view_cvr = covr_dat[assm_plot_indx,], r = 57000,
                                     plot_data = 'Canada_byTaxon', plot_crs = 'epsg:102008',
                                     show_class = 'balsamFir',
                                     abund_hist = FALSE, legend_off = TRUE) +
                         theme(text = element_text(family = curr_font, size = curr_font_size))
      SCANFI_balsamFir = SCANFI_balsamFir + theme(title = element_blank(), 
                                                      axis.ticks = element_blank(),
                                                      axis.text.x = element_blank(),
                                                      axis.text.y = element_blank())
      
      ggsave(plot = SCANFI_whiteredpine,  width = 3, height = 3, units = 'in', filename ='scanfi_whiteredpine.png')
      ggsave(plot = SCANFI_ponderosa,  width = 3, height = 3, units = 'in', filename ='scanfi_ponderosa.png')
      ggsave(plot = SCANFI_otherConiferous,  width = 3, height = 3, units = 'in', filename ='scanfi_otherConiferous.png')
      ggsave(plot = SCANFI_lodgepolePine,  width = 3, height = 3, units = 'in', filename ='scanfi_lodgepolePine.png')
      ggsave(plot = SCANFI_jackPine,  width = 3, height = 3, units = 'in', filename ='scanfi_jackPine.png')
      ggsave(plot = SCANFI_douglasFir,  width = 3, height = 3, units = 'in', filename ='scanfi_douglasFir.png')
      ggsave(plot = SCANFI_blackSpruce,  width = 3, height = 3, units = 'in', filename ='scanfi_blackSpruce.png')
      ggsave(plot = SCANFI_balsamFir,  width = 3, height = 3, units = 'in', filename ='scanfi_balsamFir.png')
      
    # STS
      SCANFI_tamarack = view_cover(view_pol = pol_dat[assm_plot_indx,], view_cvr = covr_dat[assm_plot_indx,], r = 57000,
                                       plot_data = 'Canada_byTaxon', plot_crs = 'epsg:102008',
                                       show_class = 'tamarack',
                                       abund_hist = FALSE, legend_off = TRUE) +
                        theme(text = element_text(family = curr_font, size = curr_font_size))
      SCANFI_tamarack = SCANFI_tamarack + theme(title = element_blank(), 
                                                  axis.ticks = element_blank(),
                                                  axis.text.x = element_blank(),
                                                  axis.text.y = element_blank())
      
      SCANFI_broadleaf = view_cover(view_pol = pol_dat[assm_plot_indx,], view_cvr = covr_dat[assm_plot_indx,], r = 57000,
                                   plot_data = 'Canada_byTaxon', plot_crs = 'epsg:102008',
                                   show_class = 'broadleaf',
                                   abund_hist = FALSE, legend_off = TRUE) +
                          theme(text = element_text(family = curr_font, size = curr_font_size))
      SCANFI_broadleaf = SCANFI_broadleaf + theme(title = element_blank(), 
                                                axis.ticks = element_blank(),
                                                axis.text.x = element_blank(),
                                                axis.text.y = element_blank())
      
      ggsave(plot = SCANFI_tamarack,  width = 3, height = 3, units = 'in', filename ='scanfi_tamarack.png')
      ggsave(plot = SCANFI_broadleaf,  width = 3, height = 3, units = 'in', filename ='scanfi_broadleaf.png')
      
    # now one with a scale for reference
      SCANFI_legend = view_cover(view_pol = pol_dat[assm_plot_indx,], view_cvr = covr_dat[assm_plot_indx,], r = 57000,
                                 plot_data = 'Canada_byTaxon', plot_crs = 'epsg:102008',
                                 show_class = 'broadleaf',
                                 abund_hist = FALSE, legend_off = FALSE)
      
      
      ggsave(plot = SCANFI_legend, width = 4, height = 3, units = 'in', filename ='scanfi_broadleaf_legend.png')
      