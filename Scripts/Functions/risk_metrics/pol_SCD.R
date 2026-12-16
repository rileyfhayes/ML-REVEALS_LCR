# a function to calculate pairwise squared-chord distances between two sets of pollen assemblages

# inputs:
  # (1) fpol: the first pollen record (with columns of same identity and order as second)
  # (2) surfpol: the second pollen record (with columns of same identity and order as first)
  # (3) n_neighbors: the number of neighbors to return for each fpol assemblage

pol_SCD = function(fpol, surfpol, n_neighbors = 1){

#NN_list = lapply(fpol, function(fpol_focal, n_neighbors){
  diss_matrix = matrix(nrow = nrow(fpol), ncol = nrow(surfpol))
  #colnames(diss_matrix) = fpol_focal$sample_id
  
  fpol = as.matrix(fpol)
  surfpol = as.matrix(surfpol)
 
  # loop over fossil assemblages: 
  for(bm in 1:nrow(fpol)){
    
    # for each taxon, calculate dissimilarities for all fossil samples
    diss = lapply(colnames(fpol), function(tx){
      focal_tx = sqrt(fpol[bm,tx])
      mod_tx = sqrt(surfpol[,tx])
      
      diff_tx = unlist(mod_tx) - unlist(focal_tx)
      return(diff_tx^2)
    })
    
    # for each surface sample, sum the dissimilarities of all taxa
    sqr_chord = lapply(1:nrow(surfpol), function(asm){
      asm_tx_diffs = sapply(diss, "[[", asm)
      sum_diff = sum(asm_tx_diffs)
      return(sum_diff)
    })
    
    diss_matrix[bm,] = unlist(sqr_chord)
  }
  
  #most_sim_NN = apply(diss_matrix, MARGIN = 1, FUN = function(h, n){
   # sims = sort(h, decreasing = FALSE)[1:n];
   # sim_mod = which(h %in% sims)
    #sim_mod = sim_mod[1] # if ties make length > 1, clip to 1
    #return(sim_mod)},
   # n = n_neighbors)
  
  return(diss_matrix)
}
