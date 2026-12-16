# script to plot the shapr iml comparison
  # shap values calculated elsewhere; this is strictly for plotting

### ------------------------------------------------------------------------------------------------------ ###
### ----------------------------------------------- CONFIG ----------------------------------------------- ###
### ------------------------------------------------------------------------------------------------------ ###
library(ggplot2)
library(patchwork)
library(rasterpdf)

  # Load configuration
    source('./Scripts/00_modernPollen_config.R')  
    source('./Scripts/Functions/utils/plotting/SHAP_plots.R')

  # set seed
    set.seed(9006)
    
  # set font and size for plots
    curr_font = 'Arial'
    curr_font_size = 12
  
  # path for inputs
    in_path_pol = './Data/ML_inputs/pollen/'
    in_path_cover = paste0('./Data/ML_inputs/buff ', r, 'm/')
    in_path_ML = './Data/ML_outputs/'
    in_path_politic = paste0('./Data/plot_elements/', list.files('./Data/plot_elements/', pattern = 'lat_long'))
    
    shapr_dir = paste0(in_path_ML, 'shapr_SHAP/')
    
  # read shapr SHAP data from complete data objects or only results tables?
    shapr_fullObj = FALSE

  # read list of assemblages for which cover data were irrecoverable
    badCover = readRDS(paste0(in_path_cover, list.files(in_path_cover, pattern = 'badCover')))
    
  # read training data
    pol_dat = readRDS(paste0(in_path_pol, list.files(in_path_pol, pattern = 'surfPolData_ML')))
    covr_dat = readRDS(paste0(in_path_cover, list.files(in_path_cover, pattern = paste0(rastr_source, '_coverData')) ))
    covr_dat = as.data.table(covr_dat)
    
  # drop undifferentiated tree category
    if(rastr_source == 'Copernicus'){
      covr_dat[,Tree:=NULL]
    }
    
  # read your PFTs
    shapr_groups = read.csv('./Data/surface_pollen/shapr_groups.csv')
    shapr_groups = split(x = shapr_groups$taxon, f = shapr_groups$group_for_SHAP)
    
  # make an object containing retained cover types
    covrs = c('Bare', 'Herbaceous', 'MossLichen', 'Shrub', 'Evergreen', 'Summergreen') # same order as ml model outputs
    fact_ordr = c('Evergreen', 'Summergreen', 'Herbaceous', 'Bare', 'MossLichen', 'Shrub')
  
  # remove assemblages from pollen data for which cover calculations failed
    pol_dat = right_join(pol_dat, covr_dat[,c('long', 'lat'), with = FALSE], by = c('long', 'lat'))
  
  # define features and target
    X = as.data.frame(pol_dat[,!c('long', 'lat'), with = FALSE])
    y = as.data.frame(covr_dat[,!c('long', 'lat'), with = FALSE])
    
  # load shap scores
    # shapr shap scores - this requires a moment
      shapr_file_ordr = order( order(as.character(c(1:31)) )) # shapr outputs are read back in order of CHARACTER vector of mo, so correct this
      
      if(shapr_fullObj == TRUE){
      shapr_shaps = lapply(list.files(shapr_dir, pattern = '_polChunk_', full.names = TRUE),
                           function(uh){ hu = readRDS(uh);
                                         hu_tabl = lapply(hu, '[[', 2);
                                         hu_tabl_all = rbindlist(hu_tabl);
                                         return(hu_tabl_all) })
      } else {
        shapr_shaps = readRDS( list.files(shapr_dir, pattern = '_allPol_output_tables', full.names = TRUE) )
      }

      shapr_shaps = shapr_shaps[shapr_file_ordr]
      shapr_shaps_all = rbindlist(shapr_shaps)
      
    # iml shap scores
      iml_shaps = readRDS(paste0('./Data/ML_outputs/', list.files('./Data/ML_outputs/', pattern = 'fitmodel_SHAP_')) )
      levels(iml_shaps$class) = covrs
      iml_shaps$class = as.character(iml_shaps$class)

### ------------------------------------------------------------------------------------------------------ ###
### ------------------------------------------- SCATTER PLOTS -------------------------------------------- ###
### ------------------------------------------------------------------------------------------------------ ###      
# compare results
  compar_shapr_iml = left_join(shapr_shaps_all, iml_shaps, by = c('long','lat', 'feature', 'class')) %>%
                      filter(feature != 'other')

  # come up with linear stats for plots
    cv_lms = lapply(unique(compar_shapr_iml$class), function(b){ now_lct = compar_shapr_iml %>% filter(class == b);
                                                                 go = lm(now_lct$phi.x ~ now_lct$phi.y); return(go) })
    
    r_sqs = lapply(cv_lms, function(c){ bn = summary(c); return(bn$r.squared)})
    
    r_sq_perCvr = unlist(r_sqs)
    r_sq = mean(unlist(r_sqs))
    
    ms = lapply(cv_lms, function(d){ d$coefficients[2]})
    bs = lapply(cv_lms, function(d){ d$coefficients[1]})
    
    fact_annos = data.frame(class = unique(compar_shapr_iml$class),
                            label_expr = paste0("atop('", unique(compar_shapr_iml$class), "', ",
                                                "italic(r)^2 == ", round(unlist(r_sq_perCvr), digits = 3),
                                                " * ';' ~ italic(y) == ", round(unlist(ms), digits = 3),
                                                " * italic(x) + ", round(unlist(bs), digits = 6), ")" ))
  
  add_eq = setNames(fact_annos$label_expr, fact_annos$class)
  
  iml_shapr_scattr = ggplot(data = compar_shapr_iml, aes(x = phi.x, y = phi.y, group = class)) +
                        geom_point(alpha = 0.2) +
                        geom_abline() +
                        geom_smooth(method = 'lm', formula = y ~ x, se = FALSE) +
                        facet_wrap(~factor(class, levels = fact_ordr), labeller = as_labeller(add_eq, default = label_parsed)) +
                        xlab('shapr empirical SHAP') +
                        ylab('iml SHAP')
  
  ggsave(plot = iml_shapr_scattr, width = 8.5, height = 6, units = 'in', filename = "SuppFig_iml_shapr_scatter_comparison.png")
  
### ------------------------------------------------------------------------------------------------------ ###
### ------------------------------------------ BEESWARM PLOT --------------------------------------------- ###
### ------------------------------------------------------------------------------------------------------ ###     
# now, recreate beeswarm plots for shapr shaps
  covr_dat_rename = covr_dat
  colnames(covr_dat_rename) = c('long', 'lat', 'Bare', 'Herbaceous', 'MossLichen', 'Shrub', 'Evergreen', 'Summergreen')
  
  shapr_shaps_toBee = compar_shapr_iml %>% select(c(long, lat, feature, class, phi.x, phi.var.x, feature.value.y))
  setnames(shapr_shaps_toBee, old = c('phi.x', 'phi.var.x', 'feature.value.y'), new = c('phi', 'phi.var', 'feature.value'))
  
# partial beeswarms
  bees = SHAP_beeswarm(shap_list = shapr_shaps_toBee, covr_fram = covr_dat_rename, global_color = TRUE,
                       alph = 0.5, jttr = 0.3, plot_cut = 0.69, shorten_names = TRUE)
  
  bees_bare = bees[[1]] + labs(title = 'Bare') +
    scale_color_viridis_c(option = 'inferno', limits = c(-10, 0)) +
    theme(axis.title.y = element_blank(),
          axis.title.x = element_blank(),
          legend.position = 'none',
          text = element_text(family = curr_font, size = curr_font_size))
  bees_grass = bees[[2]] + labs(title = 'Herbaceous') +
    scale_color_viridis_c(option = 'inferno', limits = c(-10, 0)) +
    theme(axis.title.y = element_blank(),
          axis.title.x = element_blank(),
          legend.position = 'none',
          text = element_text(family = curr_font, size = curr_font_size))
  bees_moss = bees[[3]] + labs(title = 'Moss & Lichen') +
    scale_color_viridis_c(option = 'inferno', limits = c(-10, 0)) +
    theme(axis.title.y = element_blank(),
          axis.title.x = element_blank(),
          legend.position = 'none',
          text = element_text(family = curr_font, size = curr_font_size))
  bees_shrub = bees[[4]] + labs(title = 'Shrubs') +
    scale_color_viridis_c(option = 'inferno', limits = c(-10, 0)) +
    theme(axis.title.y = element_blank(),
          axis.title.x = element_blank())
  bees_ets = bees[[5]] + labs(title = 'Evergreen') + xlab('SHAP score') +
    scale_color_viridis_c(option = 'inferno', limits = c(-10, 0)) +
    theme(axis.title.y = element_blank(),
          legend.position = 'none',
          text = element_text(family = curr_font, size = curr_font_size))
  bees_sts = bees[[6]] + labs(title = 'Summergreen') + xlab('SHAP score') +
    scale_color_viridis_c(option = 'inferno', limits = c(-10, 0)) +
    theme(axis.title.y = element_blank(),
          legend.position = 'none',
          text = element_text(family = curr_font, size = curr_font_size))
  
  shapr_plot_out = bees_bare + bees_grass + bees_moss + bees_shrub + bees_ets + bees_sts +
    plot_layout(ncol = 2, nrow = 3)
  
  ggsave(plot = shapr_plot_out,  width = 11, height = 8, units = 'in', filename ='SuppFig_shapr_SHAP_beeswarm.png')
  
# full beeswarms 
  full_bees = SHAP_beeswarm(shap_list = shapr_shaps_toBee, covr_fram = covr_dat_rename, global_color = TRUE,
                            alph = 0.5, jttr = 0.3, plot_cut = 0, shorten_names = FALSE)
  
  raster_pdf(file = paste0('shapr_SHAP_full_beeswarm_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.pdf'),
             width = 8.5, height = 11, units = 'in', res = 192)
  
  print(full_bees[[1]])
  print(full_bees[[2]])
  print(full_bees[[3]])
  print(full_bees[[4]])
  print(full_bees[[5]])
  print(full_bees[[6]])
  
  dev.off()