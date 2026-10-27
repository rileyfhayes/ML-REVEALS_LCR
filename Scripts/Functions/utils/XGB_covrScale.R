# XGBoost classifier has no inherent restriction that predictions must be positive
  # so, class predictions are sometimes negative, though they still ~ sum to one

# this function 'corrects' predictions to be on 0-1 scale and sum to one
# ob is a single row of predictions
# use apply() with MARGIN = 1 to pass entire y_hat matrix

  XGB_covrScale = function(ob){ bo = min(ob);
                                if(bo < 0){
                                  ob = ob + abs(bo)};
                                ob_rs = ob / sum(ob);
                              return(ob_rs) }