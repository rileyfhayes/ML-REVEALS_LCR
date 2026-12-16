# script for generating ML performance scatterplots
  # this version is performance ONLY at the sites shared with REVEALS

### ------------------------------------------------------------------------------------------------------ ###
### ----------------------------------------------- CONFIG ----------------------------------------------- ###
### ------------------------------------------------------------------------------------------------------ ###
# call packages
  library(patchwork)

  library(extrafont)
  loadfonts(device = 'win')

# Load configuration
  source('./Scripts/00_modernPollen_config.R')  
  source('./Scripts/Functions/utils/make_grid.R')
  source('./Scripts/Functions/utils/plotting/CV_results_plots.R')
  source('./Scripts/Functions/utils/plotting/SHAP_plots.R')
  
# set font and size for plots
  curr_font = 'Arial'
  curr_font_size = 12  

# path for inputs
  in_path_pol = './Data/ML_inputs/pollen/'
  in_path_pol_REVEALS = './Data/REVEALS/'
  in_path_cover = paste0('./Data/ML_inputs/buff ', r, 'm/')

# read list of assemblages for which cover data were irrecoverable
  badCover = readRDS(paste0(in_path_cover, list.files(in_path_cover, pattern = 'badCover')))

# read training data
  pol_dat = readRDS(paste0(in_path_pol, list.files(in_path_pol, pattern = 'surfPolData_ML')))
  covr_dat = readRDS(paste0(in_path_cover, list.files(in_path_cover, pattern = paste0(rastr_source, '_coverData')) ))
  covr_dat = as.data.table(covr_dat)
  
  pol_dat = right_join(pol_dat, covr_dat[,c('long', 'lat'), with = FALSE], by = c('long', 'lat'))

  if(rastr_source == 'Copernicus'){
    covr_dat[,Tree:=NULL]
  }

  covr_types = colnames(covr_dat[,!c('long', 'lat'), with = FALSE]) # make an object containing cover types you've retained  
  
# read REVEALS stuff
  REVEALS_lctPred_all =  readRDS(paste0(in_path_pol_REVEALS, 'REVEALS_outputs/',
                                        list.files(paste0(in_path_pol_REVEALS,'REVEALS_outputs/'),
                                                   pattern = 'REVEALS_lctPred_all')))
  
    # pivot wide
      REVEALS_lctPred_wide = pivot_wider(REVEALS_lctPred_all,
                                         id_cols = c(siteid, sitename, long, lat),
                                         names_from = LCT,
                                         values_from = meansim)

# read ML outputs
  xgb_CV_vld_site_df_all = readRDS(paste0('./Data/ML_outputs/', list.files('./Data/ML_outputs/', pattern = 'vld_site_df_all')) )
  xgb_CV_vld_df_all = readRDS(paste0('./Data/ML_outputs/', list.files('./Data/ML_outputs/', pattern = 'vld_df_all')) )
  xgb_best_hyperparams_all_avg = readRDS(paste0('./Data/ML_outputs/', list.files('./Data/ML_outputs/', pattern = 'final_fit_hyperparams')) )
  
# remove from ML results sites where REVEALS could not be run
  xgb_CV_vld_site_df_onlyREVEALS = left_join(REVEALS_lctPred_wide %>% select(c(long, lat)),
                                             xgb_CV_vld_site_df_all,
                                             by = c('long', 'lat'))
  
  # aggregate to grid
    xgb_CV_vld_df_onlyREVEALS = xgb_CV_vld_site_df_onlyREVEALS %>% group_by(cell_id) %>% summarise(across(Bare_true:STS_hat, ~mean(.)))
  
  # for caption, report aggregation of site-level predictions
  len_site_preds = nrow(xgb_CV_vld_site_df_onlyREVEALS)
  len_cells = length(unique(xgb_CV_vld_df_onlyREVEALS$cell_id))  
  
  scttr_out = rep(list(NA), 2)
  scttr_dat = list(xgb_CV_vld_site_df_onlyREVEALS, xgb_CV_vld_df_onlyREVEALS)
  
  for(hn in 1:length(scttr_dat)){
    # convert data to long  
      cv_flds = 10
      
      cvr_hat = scttr_dat[[hn]][, grep('hat', colnames(scttr_dat[[hn]])) ]
      cvr_true = scttr_dat[[hn]][, grep('true', colnames(scttr_dat[[hn]]))]

      colnames(cvr_hat) = colnames(covr_dat[,!c('long', 'lat')])
      colnames(cvr_true) = colnames(covr_dat[,!c('long', 'lat')])
      
      cvr_hat_scttr = as.data.frame(cvr_hat)
      cvr_hat_scttr_long = as.data.table(reshape2::melt(cvr_hat_scttr, measure.vars = colnames(cvr_hat)))
      
      cvr_true_scttr = as.data.frame(cvr_true)
      cvr_true_scttr_long = as.data.table(reshape2::melt(cvr_true_scttr, measure.vars = colnames(cvr_true)))
      
      scttr_plot_df = data.frame('LCT' = cvr_true_scttr_long$variable,
                                 'pred' = cvr_hat_scttr_long$value,
                                 'true' = cvr_true_scttr_long$value)
      
    # for plotting purposes, change cover class labels to Evergreen, Summergreen, and Herbaceous, displayed in that order
      print(levels(scttr_plot_df$LCT))
      levels(scttr_plot_df$LCT) = c('Bare', 'Herbaceous', 'MossLichen', 'Shrub', 'Evergreen', 'Summergreen')
      
      fact_ordr = c('Evergreen', 'Summergreen', 'Herbaceous', 'Bare', 'MossLichen', 'Shrub')   
    
### ------------------------------------------------------------------------------------------------------ ###
### ------------------------------------------------ PLOT ------------------------------------------------ ###
### ------------------------------------------------------------------------------------------------------ ###    
# come up with linear stats for plots
  cv_lms = lapply(levels(scttr_plot_df$LCT), function(b){ now_lct = scttr_plot_df %>% filter(LCT == b);
                                                          go = lm(now_lct$pred ~ now_lct$true); return(go) })
  
  r_sqs = lapply(cv_lms, function(c){ bn = summary(c); return(bn$r.squared)})
  
  r_sq_perCvr = unlist(r_sqs)
  r_sq = mean(unlist(r_sqs))
  
  ms = lapply(cv_lms, function(d){ d$coefficients[2]})
  bs = lapply(cv_lms, function(d){ d$coefficients[1]})
  
  fact_annos = data.frame(LCT = unique(scttr_plot_df$LCT),
                   label_expr = paste0("atop('", unique(scttr_plot_df$LCT), "', ",
                                       "italic(r)^2 == ", round(unlist(r_sq_perCvr), digits = 3),
                                       " * ';' ~ italic(y) == ", round(unlist(ms), digits = 3),
                                       " * italic(x) + ", round(unlist(bs), digits = 3), ")" ))
  
  add_eq = setNames(fact_annos$label_expr, fact_annos$LCT)
  
  ML_scatter = ggplot(scttr_plot_df, aes(x = true, y = pred)) +
    geom_point(alpha = 0.5) +
    geom_abline() +
    geom_smooth(method = 'lm', formula = y ~ x, se = FALSE) +
    facet_wrap(~factor(LCT, levels = fact_ordr), labeller = as_labeller(add_eq, default = label_parsed)) +
    ylim(0, 1) +
    xlim(0, 1) +
    xlab('NA-LC100-6 cover') +
    ylab('XGBoost cover prediction') +
    theme(text = element_text(family = curr_font, size = curr_font_size))
  

  # arrange for export - for consistency with equivalent ML plot, export at 1909 x 1125 pixels
    scttr_out[[hn]] = ML_scatter
  } 
  
  # unique cells in spatial aggregation
  print(length(unique(xgb_CV_vld_df_onlyREVEALS$cell_id)))
  
  # present aggregated results before site level; that is, 2 before 1 here
  patch_scttr_out = scttr_out[[2]] + scttr_out[[1]] + plot_layout(nrow = 2, axis_titles = 'collect')
  
  
  ggsave(plot = patch_scttr_out, width = 8.5, height = 11, units = 'in', filename = "SuppFig_ML_performance_1962_sites.png")
  