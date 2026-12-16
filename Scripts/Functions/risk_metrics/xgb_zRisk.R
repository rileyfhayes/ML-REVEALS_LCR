# a function to calculate and plot z-scores for an assemblage relative to xgboost training data
  # this function DOES NOT include anything to do with importance, so SHAP scores may be omitted

# inputs:
  # (1) fpol: a fossil pollen record formatted to match XGBoost pollen training data
  # (2) trainpol: the XGBoost pollen training data
# output is a data frame of z scores with one column for each taxon and one row for each assemblage

xgb_zRisk = function(fpol, trainpol, sample_id = NULL){
  # preallocate output object
    risks = as.data.frame(matrix(nrow = nrow(fpol), ncol = ncol(fpol)))
    colnames(risks) = colnames(fpol)
    

    for(io in 1:nrow(fpol)){
      
      # get distances between local taxon observation and training distribution
        diss = lapply(colnames(fpol),function(tx){
                  focal_tx = fpol[io, tx]
                  trainpol_medn_tx = median(trainpol[[tx]])
                  trainpol_sd_tx = sd(trainpol[[tx]])
                  
                 # diff_tx = sqrt((focal_tx - trainpol_medn_tx)^2/trainpol_sd_tx)
                
                  # did I try this before with median or mean?
                  #  trainpol_medn_tx = median(trainpol[[tx]][trainpol[[tx]] > 0])
                   # trainpol_sd_tx = sd(trainpol[[tx]][trainpol[[tx]] > 0])

                  diff_tx = sqrt((focal_tx - trainpol_medn_tx)^2/trainpol_sd_tx) * focal_tx
                  
                  #trainpol_max_tx = max(trainpol[[tx]])
                  #diff_tx = sqrt((focal_tx - trainpol_medn_tx)^2/trainpol_max_tx)
                  
                  # experimental while doing tx > 0:
                  if(focal_tx == 0){
                    diff_tx = 0
                  }
                  
                  if(is.na(diff_tx)==TRUE){
                    diff_tx = 0
                  }
                  
                  if(trainpol_sd_tx == 0){ # during CV experiments, sd may be zero if all the variation is in other folds
                    diff_tx = 0 # in that case, just set diff_tx = 0 for that taxon
                  }
          
              return(diff_tx)
            })
        
        # return data
        risks[io,] = unlist(diss)
    }
    
    # if sample ids were supplied, return them as first column of risks
    if(!is.null(sample_id)){
      risks = cbind(sample_id, risks)
    }
    
    return(risks)
  }