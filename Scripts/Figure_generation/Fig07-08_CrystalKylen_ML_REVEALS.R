# here's a figure that compares ML and REVEALS predictions on fossil assemblages from Crystal Lake or Kylen Lake

### ------------------------------------------------------------------------------------------------------ ###
### ------------------------------------------------ CONFIG ---------------------------------------------- ###
### ------------------------------------------------------------------------------------------------------ ###
library(dplyr)
library(data.table)

library(iml) # needed if calculating SHAP for a fossil site

library(ggplot2)
library(ggthemes)
library(pals)

library(patchwork)

library(extrafont)
loadfonts(device = 'win')

# Load configuration
  source('./Scripts/00_modernPollen_config.R')  
  source('./Scripts/Functions/utils/XGB_covrScale.R')

# set font and size for plots
  curr_font = 'Arial'
  curr_font_size = 10
  
# calculate SHAP again?
  calculate_SHAP = FALSE
  
# TOGGLE: Neotoma dataset ID for desired site
  #focalSite_id = 1564 # Kylen Lake
  focalSite_id = 15886 # Crystal Lake
  
# TOGGLE: pick a focal LCT and taxon cutoffT
  focal_LCT = 'Summergreen'  
  bigCut = 6  
  
# use special palette for summergreen LCT of Crystal Lake & Kylen Lake?
  use_CrystalKylen_summerPal = TRUE
  
  CrystalKylen_summerPal = c(tol(n = 8), 'white')
  names(CrystalKylen_summerPal) = c('picea','carya','quercus', 'ulmus', 'artemisia', 'fraxinus', 'acer', 'salix', 'corylus')

# add Pleistocene-Holocene boundary to add as a visual guide on plots?
  shade_Pleist = TRUE
  fill_Pleist = 'grey1'
  vline_Pleist = 11700
  alpha_Pleist = 0.15

# path for outputs
  plot_out_path = './Plots/Figures7-8/Figures7-8_CrystalKylen_ML_REVEALS/'  
  
# paths to data
  ML_pred_path = './Data/Fossil_pollen/'
  REVEALS_pred_path = './Data/REVEALS/REVEALS_outputs/'
  
# load XGBoost predictions
  ML_pred = readRDS(paste0(ML_pred_path, list.files(ML_pred_path, pattern = 'XGBoost_prediction_fossilPol')))
  
# load REVEALS predictions
  REVEALS_pred = readRDS(paste0(REVEALS_pred_path, list.files(REVEALS_pred_path, pattern = 'REVEALS_lctPred_fossilLakes')))
  REVEALS_taxon_pred = readRDS(paste0(REVEALS_pred_path, list.files(REVEALS_pred_path, pattern = 'REVEALS_taxonPred_fossilLakes')))
  
# do some formatting of REVEALS predictions
  colnames(REVEALS_pred)[which(colnames(REVEALS_pred)=='meansim')] = 'pred'
  
  REVEALS_pred$LCT[REVEALS_pred$LCT == 'ETS'] = 'Evergreen'
  REVEALS_pred$LCT[REVEALS_pred$LCT == 'STS'] = 'Summergreen'
  REVEALS_pred$LCT[REVEALS_pred$LCT == 'OVL'] = 'Herbaceous'
  
  REVEALS_pred$LCT = as.factor(REVEALS_pred$LCT)
  REVEALS_pred$model = 'REVEALS'
  
# do some formatting of xGBoost predictions
  xgb_site_pred = rbindlist(ML_pred)
  xgb_site_pred$sample_id = as.integer(xgb_site_pred$sample_id)
  
  basic_fact_ordr = c('Evergreen', 'Summergreen', 'Herbaceous')
  full_fact_ordr = c('Evergreen', 'Summergreen', 'Herbaceous', 'Bare', 'MossLichen', 'Shrub')
  colnames(xgb_site_pred)[ match(c('ETS', 'STS', 'Grass', 'Bare', 'MossLichen', 'Shrub') ,colnames(xgb_site_pred)) ]  = c('Evergreen', 'Summergreen', 'Herbaceous', 'Bare', 'MossLichen', 'Shrub')
  
  # create a separate object that only contains evergreen/summergreen/grass and rescale to 1  
    xgb_basic_site_pred = xgb_site_pred %>% select(!c(Bare, MossLichen, Shrub))
    xgb_basic_site_pred[,c('Evergreen', 'Summergreen', 'Herbaceous')] = xgb_basic_site_pred %>% select(Evergreen, Summergreen, Herbaceous) / rowSums( xgb_basic_site_pred %>% select(Evergreen, Summergreen, Herbaceous) ) # two dots are necessary for data.table
    
  # convert to long format  
    xgb_site_pred_long = reshape2::melt(xgb_site_pred,
                                   measure.vars = full_fact_ordr)
    
    colnames(xgb_site_pred_long)[match(c('variable', 'value'), colnames(xgb_site_pred_long))]  = c('LCT', 'pred')
    xgb_site_pred_long$siteid = as.integer(xgb_site_pred_long$siteid)
    xgb_site_pred_long$model = 'XGBoost'
    
    xgb_basic_site_pred_long = reshape2::melt(xgb_basic_site_pred,
                                         measure.vars = basic_fact_ordr)
    
    colnames(xgb_basic_site_pred_long)[match(c('variable', 'value'), colnames(xgb_basic_site_pred_long))] = c('LCT', 'pred')
    xgb_basic_site_pred_long$siteid = as.integer(xgb_basic_site_pred_long$siteid)
    xgb_basic_site_pred_long$model = 'XGBoost'
    
# bind predictions together
    full_pred_df = rbind(xgb_site_pred_long, REVEALS_pred)
    basic_pred_df = rbind(xgb_basic_site_pred_long, REVEALS_pred)
    
    # reorder df so oldest records come first; this means that pdfs will have oldest datasets first
    full_pred_df = full_pred_df[base::order(full_pred_df$age, decreasing = TRUE), ]
    basic_pred_df = basic_pred_df[base::order(basic_pred_df$age, decreasing = TRUE), ]

### ------------------------------------------------------------------------------------------------------ ###
### ------------------------------------------------ PLOTS ----------------------------------------------- ###
### ------------------------------------------------------------------------------------------------------ ###
# make plots  
  # first a plot for basic types
    basic_site_dat = basic_pred_df %>% dplyr::filter(dataset_id == focalSite_id)
    site_nam = unique(basic_site_dat$sitename)
  
    basic_plt = ggplot(data = basic_site_dat, aes(x = age, y = pred) ) + 
                  {if(shade_Pleist) annotate(geom = "rect", xmin = Inf, xmax = vline_Pleist, ymin = -Inf, ymax = Inf,
                           fill = fill_Pleist, alpha = alpha_Pleist)} +
                  geom_line(aes(linetype = model)) +
                  ylim(0,1) + 
                  scale_x_reverse() +
                  facet_wrap(~factor(LCT, levels = basic_fact_ordr)) +
                  guides(color = 'none') +
                  ylab('Cover prediction') +
                  xlab('Age (years') +
                  labs(title = site_nam,
                       subtitle = paste0('Neotoma Dataset ID: ', focalSite_id)) +
                  theme(legend.position = 'bottom')
    
# next a plot with all types, including those REVEALS can't cover
    full_site_dat = full_pred_df %>% dplyr::filter(dataset_id == focalSite_id)
    site_nam = unique(full_site_dat$sitename)


    full_plt = ggplot(data = full_site_dat, aes(x = age, y = pred)) + 
      {if(shade_Pleist) annotate(geom = "rect", xmin = Inf, xmax = vline_Pleist, ymin = -Inf, ymax = Inf,
               fill = fill_Pleist, alpha = alpha_Pleist)} +
      geom_line(aes(linetype = model)) +
      ylim(0,1) + 
      scale_x_reverse() +
      facet_wrap(~factor(LCT, levels = full_fact_ordr)) +
      guides(color = 'none') +
      ylab('Cover prediction') +
      xlab('Age (years BP)') +
      labs(title = site_nam,
           subtitle = paste0('Neotoma Dataset ID: ', focalSite_id)) +
      theme(text = element_text(family = curr_font, size = curr_font_size),
            legend.position = 'bottom')
    
### ------------------------------------------------------------------------------------------------------ ###
### ----------------------------------------- CALCULATE SHAP --------------------------------------------- ###
### ------------------------------------------------------------------------------------------------------ ###  
  intrpS_full_dat = full_pred_df %>% dplyr::filter(dataset_id == focalSite_id)
  
  # read the data used to make predictions
  in_path_ML = './Data/ML_outputs/'
  in_path_fossil_pol = './Data/Fossil_Pollen/'
  
### REVEALS ###
  REVEALS_fossilPol_dat = readRDS(paste0(in_path_fossil_pol, list.files(in_path_fossil_pol, pattern = 'fossilPolDat_REVEALS')))
  
  REVEALS_fP_indx = lapply(REVEALS_fossilPol_dat, function(lp){ unique(match(intrpS_full_dat$sample_id, lp$sample_id )) })
  REVEALS_fP_indx = min( which(is.na(unlist(REVEALS_fP_indx)) == FALSE) )
  
  intrpS_REVEALS_dat = REVEALS_fossilPol_dat[[REVEALS_fP_indx]]
  
  # read taxon-specific parameters used in REVEALS
  pol_params = read.csv('./Data/REVEALS/Andria_REVEALS_input_table.csv', header = T, check.names = F)
  
  # also create taxon to land cover conversion table
    tax_LCT = pol_params[,c('Whitmore_TaxonLatin', 'LCT')]
  
  intrpS_REVEALS_dat_long = reshape2::melt(intrpS_REVEALS_dat,
                                            id.vars = 'sample_id')
  colnames(intrpS_REVEALS_dat_long) = c('sample_id', 'taxon', 'Count')
  
  intrpS_REVEALS_dat_long = left_join(intrpS_REVEALS_dat_long, tax_LCT, join_by('taxon' == 'Whitmore_TaxonLatin'))

### XGBoost ###
  ML_fossilPol_dat = readRDS(paste0(in_path_fossil_pol, list.files(in_path_fossil_pol, pattern = 'fossilPolDat_ML')))
  
  ML_fP_indx = lapply(ML_fossilPol_dat, function(lp){ unique(match(intrpS_full_dat$sample_id, lp$sample_id )) })
  ML_fP_indx = min( which(is.na(unlist(ML_fP_indx)) == FALSE) )
  
  intrpS_ML_dat = ML_fossilPol_dat[[ML_fP_indx]]
  
  # read the pollen and cover data, and cut to dimensions used in model fitting < -- sigh, really could try to do this all up-front in the future
  in_path_pol = './Data/ML_inputs/pollen/'
  in_path_cover = paste0('./Data/ML_inputs/buff ', r, 'm/')
  
  # read training data
    trainML_pol_dat = readRDS(paste0(in_path_pol, list.files(in_path_pol, pattern = 'surfPolData_ML')))
    trainML_covr_dat = readRDS(paste0(in_path_cover, list.files(in_path_cover, pattern = paste0(rastr_source, '_coverData')) ))
    trainML_covr_dat = as.data.table(trainML_covr_dat)
      
  # drop undifferentiated tree category
    if(rastr_source == 'Copernicus'){
      trainML_covr_dat[,Tree:=NULL]
    }
      
  # remove assemblages from pollen data for which cover calculations failed
    trainML_pol_dat = right_join(trainML_pol_dat, trainML_covr_dat[,c('long', 'lat'), with = FALSE], by = c('long', 'lat'))
      
    trainML_covr_types = colnames(trainML_covr_dat[,!c('long', 'lat'), with = FALSE]) # make an object containing cover types you've retained  
      
  # define features and target
    X = trainML_pol_dat[,!c('long', 'lat'), with = FALSE]
    y = trainML_covr_dat[,!c('long', 'lat'), with = FALSE]
    
    
  # add taxa to intrpS_ML_dat that were used to fit the classifier
    # identify taxa in training data not present in each pollen record, and add occurrences at abundance of 0 to all assemblages
                            fb = setdiff(colnames(trainML_pol_dat), colnames(intrpS_ML_dat))
                            fb = fb[(fb %in% c('long', 'lat')) == F];
                            fc = as.data.frame(matrix(0,
                                                      nrow = nrow(intrpS_ML_dat),
                                                      ncol = length(fb)));
                            colnames(fc) = fb;
                            fd = cbind(intrpS_ML_dat, fc);
                            fd = fd[, colnames(trainML_pol_dat %>% select(!c('long', 'lat'))) ]

     intrpS_ML_dat_alignd = fd
                            
  # read the classifier
  XGB_model_final = readRDS(paste0(in_path_ML, list.files(in_path_ML, pattern = 'xgb_fit_model')))
  
  # calculate SHAP score
    if(calculate_SHAP == TRUE){
      # this is using package iml
      #predictor = Predictor$new(XGB_model_final, data = as.data.frame(X),
                              #  y = as.data.frame(y))
      
      #shap_len = length(unique(intrpS_basic_dat$sample_id)) 
      shap_len = length(unique(intrpS_full_dat$sample_id)) 

      # set up parallel computing
      n.cores = parallel::detectCores() - 1
      my.cluster = parallel::makeCluster(n.cores, type = "PSOCK")
      print(my.cluster)
      
      # register your cluster
      doParallel::registerDoParallel(cl = my.cluster)
      foreach::getDoParRegistered() #check registration
      foreach::getDoParWorkers() #check available registered cores  
      
    # sample.size = 1000 appears to yield convergent results across independent repeats of calculation
    shap_out = foreach(io = 1:shap_len ) %dopar% {
      set.seed(9006) # set seed within each worker
      
      predictor = iml::Predictor$new(XGB_model_final,
                                     data = as.data.frame(X),
                                     y = as.data.frame(y),
                                     predict.function = function(model, newdata){
                                       preds = predict(model, newdata)
                                       preds_rs = t(apply(preds, MARGIN = 1, XGB_covrScale))
                                       return( preds_rs ) })
      
      shapley_io = iml::Shapley$new(predictor, x.interest = as.data.frame(intrpS_ML_dat_alignd[io, ]), sample.size = 1000)
      
      id = unique(intrpS_ML_dat$sample_id)[io]
      sampl_id = rep(id, ncol(X) * ncol(y)) # repeat for each pollen taxon for each cover type
      return(cbind(sampl_id, shapley_io$results)) 
    }
      shaps = rbindlist(shap_out)
      #saveRDS(shaps, file = paste0(plot_out_path, site_nam, '_', focalSite_id, '_SHAP.rds'))
      saveRDS(shaps, file = paste0(plot_out_path, site_nam, '_', focalSite_id, '_SHAP_', format(Sys.time(), "%d-%b-%Y %H.%M"), '.rds'))
    
    } else { 
      shaps = readRDS(paste0(plot_out_path, list.files(plot_out_path, pattern = paste0(site_nam, '_', focalSite_id, '_SHAP_')) ))
    }  
    
    # shut down cluster
    if(calculate_SHAP == TRUE){
      parallel::stopCluster(cl = my.cluster) 
    }
    
    shaps_plotformat = shaps
    shaps_plotformat$sampl_id = as.integer(shaps_plotformat$sampl_id)
    
    levels(shaps_plotformat$class) = c('Bare', 'Herbaceous', 'MossLichen', 'Shrub', 'Evergreen', 'Summergreen')
    colnames(shaps_plotformat) = c('sample_id', 'taxon', 'LCT', 'shap', 'shap_var', 'taxon_abund')
    
    intrpS_shap_dat = intrpS_full_dat[intrpS_full_dat$model == 'XGBoost',]
    intrpS_shap_dat = left_join(intrpS_shap_dat, shaps_plotformat, by = c('sample_id', 'LCT'))
    
    # this makes it so 1 is the YOUNGEST ordinal age
    intrpS_shap_dat$ordinal_age = match(intrpS_shap_dat$age, rev(unique(intrpS_shap_dat$age)))
    
### ------------------------------------------------------------------------------------------------------ ###
### -------------------------------------- INTERPRETABLE PLOTS - PLOT ------------------------------------ ###
### ------------------------------------------------------------------------------------------------------ ###
# in paper version of this plot, let's select taxa with biggest maximum abs(shap) and plot those, regardless of phenology
    # can still place emphasis on summergreen category, I suppose
    # supplement could have exhaustive plots, with one taxon per cover category, for a total of 588 (98*6)
  bigShaps = lapply(unique(intrpS_shap_dat$LCT),
                      function(op){ intrpS_shap_dat %>%
                                    filter(LCT == op) %>%
                                    group_by(taxon) %>%
                                    summarise(mean_shap = mean(abs(shap))) %>%
                                    arrange(desc(mean_shap)) })
  
  bigShaps_taxa = lapply(1:length(bigShaps),
                         function(ol){ bigShaps[[ol]][1:bigCut,'taxon'] })
  
  names(bigShaps) = unique(intrpS_shap_dat$LCT)
  names(bigShaps_taxa) = unique(intrpS_shap_dat$LCT)
  
  # now let's get pollen abundances for plotting
    #abund_plot_dat = unique(intrpS_ML_dat)
    abund_plot_dat = unique(intrpS_ML_dat_alignd) # note: this needs to have all 98 taxa, b/c sometimes unobserved taxon has big shap value
    abund_plot_dat$sample_id = as.integer(unique(intrpS_ML_dat$sample_id))
    abund_plot_dat = left_join(abund_plot_dat, unique(intrpS_shap_dat[,c('sample_id', 'ordinal_age', 'age')]), by = 'sample_id')
    
    abund_plot_dat_long = reshape2::melt(abund_plot_dat,
                                         id.vars = c('sample_id', 'ordinal_age', 'age'))
    
  # identify the focal taxa and desginate data for abundnance plots
    bigShaps_tax_unordered = unique(unlist(rbindlist(bigShaps_taxa)))
    
    abund_plot_order = apply(abund_plot_dat[,bigShaps_tax_unordered], MARGIN = 2, 
                             FUN = function(ew){ mo = which(ew == max(ew));
                                                if(length(mo) > 1){ mo = length(ew)};
                                                return(mo)} )
    
    abund_plot_order = sort(abund_plot_order, decreasing = TRUE)
    bigShaps_tax_ordered = names(abund_plot_order)
    
    # on the ordinal axis of the shap plot, interpolate where the base-Holocene line ought to be
      close = which( abs(unique(intrpS_shap_dat$age) - vline_Pleist) == min(abs( unique(intrpS_shap_dat$age) - vline_Pleist)))
      close_time = unique(intrpS_shap_dat$age)[close]
      close_ord = unique(intrpS_shap_dat$ordinal_age)[close]
      
      diff_time = (close_time - vline_Pleist)
      
      if( diff_time < 0){
        diff_rel_time = diff_time/(close_time - unique(intrpS_shap_dat$age)[close-1])
        diff_rel_ord = close_ord - diff_rel_time 
      } else if(diff_time > 0) {
        diff_rel_time = diff_time/(close_time - unique(intrpS_shap_dat$age)[close+1])
        diff_rel_ord = close_ord + diff_rel_time 
      }
      
  # create plots for desired LCTs    
  total_out_plot = rep(list(NA), length(focal_LCT))
  
  for(gh in focal_LCT){
      gh_indx = match(gh, focal_LCT)
      
      intrpS_shap_dat$focalLCT_shap = rep(NA, nrow(intrpS_shap_dat))
      intrpS_shap_dat$focalLCT_shap = bigShaps_taxa[[gh]][['taxon']][ match(intrpS_shap_dat$taxon, bigShaps_taxa[[gh]][['taxon']]) ]
    
    # define palette to use 
      if(use_CrystalKylen_summerPal == TRUE){
        taxPal = CrystalKylen_summerPal
      } else {
        if(bigCut <= 8){
          taxPal = pals::tol(n = bigCut)
          names(taxPal) = bigShaps_taxa[[gh]][['taxon']]
        } else {
          taxPal = pals::polychrome(n = bigCut)
          names(taxPal) = bigShaps_taxa[[gh]][['taxon']]
        }
      }
    
    # subset relevant taxa
      curr_lct_tax = bigShaps_taxa[[gh]][['taxon']] [ order( match(bigShaps_taxa[[gh]][['taxon']], bigShaps_tax_ordered), decreasing = FALSE ) ]
    
  # OK, this is a reasonably sensible view SHAP scores over time
      out_shapPlot_dat = intrpS_shap_dat %>% dplyr::filter(LCT == gh)
      
      out_shapPlot = ggplot(out_shapPlot_dat, aes(x = ordinal_age, y = shap, fill = focalLCT_shap)) +
                      {if(shade_Pleist) annotate(geom = "rect", xmin = Inf, xmax = diff_rel_ord, ymin = -Inf, ymax = Inf,
                               fill = fill_Pleist, alpha = 0.15)} +
                      geom_bar(position = 'stack', stat = 'identity') +
                      scale_fill_manual(values = taxPal) +
                      scale_x_reverse(labels = unique(intrpS_shap_dat$age)[quantile(intrpS_shap_dat$ordinal_age, probs = c(0,0.2,0.4,0.6,0.8,1))], 
                                      breaks = unique(intrpS_shap_dat$ordinal_age)[quantile(intrpS_shap_dat$ordinal_age, probs = c(0,0.2,0.4,0.6,0.8,1))]) +
                      geom_hline(yintercept = 0) +
                      guides(fill = guide_legend(nrow = 1)) +
                      xlab('Age (years BP)') +
                      ylab(paste0(gh, ' SHAP value')) +
                      theme(text = element_text(family = curr_font, size = curr_font_size),
                            legend.position = 'bottom')
    
    # create abundance plots
      abund_plots = rep(list(NA), length(curr_lct_tax))
      
      for(tr in 1:length(curr_lct_tax)){
        focalTx = curr_lct_tax[tr]
        focalTx_abund_plot_dat_long = abund_plot_dat_long %>% filter(variable == focalTx)
        
        if(nchar(focalTx) > 10){
          focalTx_shortname = paste0(substr(focalTx, 1, 10), '.')
        } else {
          focalTx_shortname = focalTx
        }
        
        
        abund_plots[[tr]] = ggplot(focalTx_abund_plot_dat_long, aes(x = age, y = value)) +
                                {if(shade_Pleist) annotate(geom = "rect", xmin = Inf, xmax = vline_Pleist, ymin = -Inf, ymax = Inf,
                                         fill = fill_Pleist, alpha = alpha_Pleist)} +
                                geom_line() +
                                geom_area(position = 'identity', fill = taxPal[match(focalTx, names(taxPal))]) +
                                scale_x_reverse() +
                                ylim(0,NA) +
                                xlab('Age (years BP)') +
                                ylab('Abundance') +
                                labs(title = focalTx_shortname) +
                                theme(legend.position = 'none',
                                      plot.title = element_text(angle = 0, vjust = 0, size = curr_font_size/1.25),
                                      text = element_text(family = curr_font, size = curr_font_size))
                                
      }
      

      out_abunds = wrap_plots(abund_plots, nrow = 2, ncol = 3, byrow = FALSE, axis_titles = 'collect', guides = 'collect')

      total_out_plot[[gh_indx]] = full_plt + out_shapPlot + out_abunds + plot_layout(nrow = 3, heights = c(1, 2.5, 1))
  }
  
names(total_out_plot) = focal_LCT

lapply(focal_LCT, function(gg){
    ggsave(total_out_plot[[gg]], width = 8.5, height = 11, units = 'in', filename = paste0(plot_out_path, site_nam, '_', focalSite_id,'_',gg,'_interpPlot.png') )
  })  

# last thing: let's get some specific numbers for discussion in the text

### CRYSTAL LAKE ### ----------------------------------------------------------
if(focalSite_id == 15886){
  # get age ranges for Birks (1981) pollen zones under your calibration of this record
  # see Neotoma spreadsheet in literature folder for sample cutoffs
  # zone E
    intrpS_full_dat %>% filter(sample_id %in% c(150836, 150816)) %>% summarise(max(age), min(age))
  # zone D
    intrpS_full_dat %>% filter(sample_id %in% c(150816, 150787)) %>% summarise(max(age), min(age))
  # zone C
    intrpS_full_dat %>% filter(sample_id %in% c(150787, 150762)) %>% summarise(max(age), min(age))
  # zone B
    intrpS_full_dat %>% filter(sample_id %in% c(150762, 150755)) %>% summarise(max(age), min(age))
  # zone A
    intrpS_full_dat %>% filter(sample_id %in% c(150755, 150741)) %>% summarise(max(age), min(age))
  
  
  # calculate XGBoost - REVEALS prediction difference for each sample  
    rec_dSummergreen = intrpS_full_dat %>% filter(LCT == 'Summergreen') %>% group_by(sample_id, dataset_id, age, long, lat) %>%
      reframe(diff_Summergreen = pred[model == "XGBoost"] -  pred[model == "REVEALS"])
    rec_dEvergreen = intrpS_full_dat %>% filter(LCT == 'Evergreen') %>% group_by(sample_id, dataset_id, age, long, lat) %>%
      reframe(diff_Evergreen = pred[model == "XGBoost"] -  pred[model == "REVEALS"])
    rec_dHerb = intrpS_full_dat %>% filter(LCT == 'Herbaceous') %>% group_by(sample_id, dataset_id, age, long, lat) %>%
      reframe(diff_Herb = pred[model == "XGBoost"] -  pred[model == "REVEALS"])
  
  # mean difference in summergreen, evergreen, and herb predictions before 11000 years B.P.
    rec_dSummergreen %>% filter(age >= 11100) %>% summarise(mean(diff_Summergreen))
    rec_dEvergreen %>% filter(age >= 11100) %>% summarise(mean(diff_Evergreen))
    rec_dHerb %>% filter(age >=11100) %>% summarise(mean(diff_Herb))
  
  # xgboost secondary categories before 11000 years B.P.
    intrpS_full_dat %>% filter(age >= 11100, LCT == 'Shrub', model == 'XGBoost') %>% summarise(mean(pred))
    intrpS_full_dat %>% filter(age >= 11100, LCT == 'Bare', model == 'XGBoost') %>% summarise(mean(pred))
    intrpS_full_dat %>% filter(age >= 11100, LCT == 'MossLichen', model == 'XGBoost') %>% summarise(mean(pred))
  
  # mean difference in summergreen, evergreen, and herb predictions after 11000 years B.P.
    rec_dSummergreen %>% filter(age < 11100) %>% summarise(mean(diff_Summergreen))
    rec_dHerb %>% filter(age < 11100) %>% summarise(mean(diff_Herb))
    rec_dEvergreen %>% filter(age < 11100) %>% summarise(mean(diff_Evergreen))
  
  # mean XGBoost secondary categories after 11100 years B.P.
    intrpS_full_dat %>% filter(age < 11100, LCT == 'Shrub', model == 'XGBoost') %>% summarise(mean(pred))
    intrpS_full_dat %>% filter(age < 11100, LCT == 'Bare', model == 'XGBoost') %>% summarise(mean(pred))
    intrpS_full_dat %>% filter(age < 11100, LCT == 'MossLichen', model == 'XGBoost') %>% summarise(mean(pred))
  
  # mean herb difference across entire record
    rec_dHerb %>% summarise(mean(diff_Herb))
    
  # maximum sum of XGBoost secondary categories in entire record
    xgb_secondary_sums = intrpS_full_dat %>% filter(LCT %in% c('Shrub', 'Bare', 'MossLichen')) %>% group_by(sample_id) %>% summarise(sum(pred))
      mean( xgb_secondary_sums %>% select(`sum(pred)`) %>% pull(.) )
      
  # Ulmus stuff
    rec_ulmus = abund_plot_dat_long %>% filter(variable == 'ulmus')
    rec_ulmus = inner_join(rec_ulmus, intrpS_shap_dat %>% filter(taxon == 'ulmus'), by = c('sample_id', 'age', 'ordinal_age') )
    
    rec_ulmus %>% filter(age >= 11900, LCT == 'Summergreen') %>% summarise(mean(value))
    rec_ulmus %>% filter(age >= 11900, LCT == 'Summergreen', value > 0) %>% summarise(mean(shap))
    
    rec_ulmus %>% filter(age < 11900) %>% summarise(mean(value))
    rec_ulmus %>% filter(age < 11900, LCT == 'Summergreen', value > 0) %>% summarise(mean(shap))
    
    rec_ulmus %>% filter(age >= 14500, LCT == 'Summergreen', value > 0) %>% summarise(mean(value))
    rec_ulmus %>% filter(age >= 14500, LCT == 'Summergreen', value > 0) %>% summarise(mean(shap))
    
    rec_ulmus %>% filter(age >= 9650 & age < 11250, LCT == 'Summergreen', value > 0) %>% summarise(mean(value))
    rec_ulmus %>% filter(age >= 9650 & age < 11250, LCT == 'Summergreen', value > 0) %>% summarise(mean(shap))
    
    quantile(trainML_pol_dat$ulmus, probs = c(0.25, 0.5, 0.75, 0.995, 1))
    
  site_REVEALS_taxon_pred = REVEALS_taxon_pred %>% filter(dataset_id == focalSite_id)  
  
  quantile(trainML_covr_dat$ETS, probs = c(0.25, 0.5, 0.75, 0.9, 0.995, 1))
  quantile(trainML_covr_dat$STS, probs = c(0.25, 0.5, 0.75, 0.9, 0.995, 1))
  quantile(trainML_covr_dat$Grass, probs = c(0, 0.01, 0.25, 0.5, 0.75, 0.9, 0.995, 1))
  
}

### KYLEN LAKE ### ----------------------------------------------------------
    if(focalSite_id == 1564){
    # get age ranges for Birks (1981) pollen zones under your calibration of this record
      # see Neotoma spreadsheet in literature folder for sample cutoffs
      # intial "tundra barren" zone
        intrpS_full_dat %>% filter(sample_id %in% c(27383, 27363)) %>% summarise(max(age), min(age))
      # betula-picea zone
        intrpS_full_dat %>% filter(sample_id %in% c(27363, 27361)) %>% summarise(max(age), min(age))
      # pinus-picea zone
        intrpS_full_dat %>% filter(sample_id %in% c(27361, 27352)) %>% summarise(max(age), min(age))
      # pinus-betula-alnus zone
        intrpS_full_dat %>% filter(sample_id %in% c(27352, 27344)) %>% summarise(max(age), min(age))
      
    # calculate XGBoost - REVEALS prediction difference for each sample  
    rec_dSummergreen = intrpS_full_dat %>% filter(LCT == 'Summergreen') %>% group_by(sample_id, dataset_id, age, long, lat) %>%
                        reframe(diff_Summergreen = pred[model == "XGBoost"] -  pred[model == "REVEALS"])
    rec_dEvergreen = intrpS_full_dat %>% filter(LCT == 'Evergreen') %>% group_by(sample_id, dataset_id, age, long, lat) %>%
                      reframe(diff_Evergreen = pred[model == "XGBoost"] -  pred[model == "REVEALS"])
    rec_dHerb = intrpS_full_dat %>% filter(LCT == 'Herbaceous') %>% group_by(sample_id, dataset_id, age, long, lat) %>%
                  reframe(diff_Herb = pred[model == "XGBoost"] -  pred[model == "REVEALS"])
    
    # mean difference in summergreen, evergreen, and herb predictions before 14,500 years B.P.
      rec_dSummergreen %>% filter(age >= 14500) %>% summarise(mean(diff_Summergreen))
      rec_dHerb %>% filter(age >=14500) %>% summarise(mean(diff_Herb))
      rec_dEvergreen %>% filter(age >= 14500) %>% summarise(mean(diff_Evergreen))
      
      # xgboost secondary categories before 14,500 years B.P.
        intrpS_full_dat %>% filter(age >= 14500, LCT == 'Shrub', model == 'XGBoost') %>% summarise(mean(pred))
        intrpS_full_dat %>% filter(age >= 14500, LCT == 'Bare', model == 'XGBoost') %>% summarise(mean(pred))
        intrpS_full_dat %>% filter(age >= 14500, LCT == 'MossLichen', model == 'XGBoost') %>% summarise(mean(pred))
    
    # mean difference in summergreen, evergreen, and herb predictions after 14,500 years B.P.
      rec_dSummergreen %>% filter(age < 14500) %>% summarise(mean(diff_Summergreen))
      rec_dHerb %>% filter(age < 14500) %>% summarise(mean(diff_Herb))
      rec_dEvergreen %>% filter(age < 14500) %>% summarise(mean(diff_Evergreen))
      
      # mean XGBoost secondary categories after 14,500 years B.P.
        intrpS_full_dat %>% filter(age < 14500, LCT == 'Shrub', model == 'XGBoost') %>% summarise(mean(pred))
        intrpS_full_dat %>% filter(age < 14500, LCT == 'Bare', model == 'XGBoost') %>% summarise(mean(pred))
        intrpS_full_dat %>% filter(age < 14500, LCT == 'MossLichen', model == 'XGBoost') %>% summarise(mean(pred))
        
      # Ulmus stuff
        rec_ulmus = abund_plot_dat_long %>% filter(variable == 'ulmus')
        rec_ulmus = inner_join(rec_ulmus, intrpS_shap_dat %>% filter(taxon == 'ulmus'), by = c('sample_id', 'age', 'ordinal_age') )
        
        rec_ulmus %>% filter(age >= 13000, LCT == 'Summergreen', value > 0) %>% summarise(mean(value))
        rec_ulmus %>% filter(age >= 13000, LCT == 'Summergreen', value > 0) %>% summarise(mean(shap))
        
        rec_ulmus %>% filter(age < 13000, LCT == 'Summergreen', value > 0) %>% summarise(mean(value))
        rec_ulmus %>% filter(age < 13000, LCT == 'Summergreen', value > 0) %>% summarise(mean(shap))
    }
