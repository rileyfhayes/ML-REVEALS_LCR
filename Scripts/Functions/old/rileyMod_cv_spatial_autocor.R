# this is my modification of cv_spatial_autocor found in package blockCV
# rationale is that the function only permits autocorrelation on continuous covariates presented as continuous rasters
# in my use case, the continuous covariates (pollen types) are points. I don't think there's any reason I can't just use them as such.

# i think the easiest thing to do is adapt it such that x can accept my pollen data

rileyMod_cv_spatial_autocor = function (r,
                                        x,
                                        column = NULL,
                                        num_sample = 5000L,
                                        deg_to_metre = 111325, 
                                        plot = TRUE,
                                        progress = TRUE,
                                        cut = 1000000, # maximum distance IN METERS for variogram calculation
                                        ... # extra arguments for cv_plot
){
# ---------------------------------------------------------------------------------------------------------- #   
# don't need a bunch of preliminary stuff, as it's mostly for checking data input & formatting appropriately #
# ---------------------------------------------------------------------------------------------------------- # 
  # check for availability of required packages
  #pkg <- c("ggplot2", "cowplot", "automap", "terra")
  #.check_pkgs(pkg)
  
  # check x is an sf object
  #if(!missing(x)){
    #x <- .check_x(x)
  #}
  
  # x and column must be provided
  #if(!missing(x) && is.null(column)){
    #stop("When 'x' is provided, 'column' must also be provided. Otherwise, provide only 'r'.")
  #}
  
  # is column in x?
  #if(!missing(x) && !is.null(column)){
    #if(!all(column %in% colnames(x))){
      #wc <- which(!column %in% colnames(x))
      #stop(sprintf("There is no column named '%s' in 'x'.\n", column[wc]))
    #}
  #}
  
  # change the r to terra object
  #if(!missing(r)){
    #r <- .check_r(r)
  #}
  
  #if(!missing(r) && missing(x)){
    #if(any(terra::is.factor(r))){
      #stop("'r' should not include any factor layers!")
    #}
    
    #nlayer <- terra::nlyr(r)
    
    # assume wgs84 if crs is na
    #if(is.na(sf::st_crs(r))){
      #mapext <- terra::ext(r)[1:4]
      #if(all(mapext >= -180) && all(mapext <= 180)){
        #terra::crs(r) <- "epsg:4326"
        #warning("The input layer CRS is undefined! Based on the extent of the input map it is assumed to have geographic coordinate system (epsg:4326)")
      #} else{
        #stop("Please provide a raster object with a defined CRS.")
      #}
    #}
    
    # reduce the num_sample if the raster does not have enough cells
    #if(terra::ncell(r) < 5 * num_sample){
      #rp <- length(terra::cells(r))
      #if(rp < num_sample){
        #num_sample <- rp
        #message("The num_sample reduced to ", num_sample, "; the total number of available cells.\n")
      #}
    #}
    
    # to be used for filtering blocks only
    #samp_point <- terra::spatSample(
      #r[[1]],
      #size = 5e4,
      #method = "regular",
      #as.points = TRUE,
      #na.rm = TRUE
    #)
  #}
# ---------------------------------------------------------------------------------------------------------- #   
# ----------------------------------------- necessaries start here: -----------------------------------------#
# ---------------------------------------------------------------------------------------------------------- #   
  
  if (!missing(x)) {
    if (is.na(sf::st_crs(x))) {
      stop("The coordinate reference system of 'x' must be defined.")
    }
    # no raster is provided
    #nlayer <- length(column) # <-- original nlayer definition
    nlayer <- ncol(x) # <-- changed so as to accept a spatVector of pollen data
  }
  
  if (nlayer < 2) progress <- FALSE
  if (progress) pb <- utils::txtProgressBar(min = 0, max = nlayer, style = 3)
  
  # fitting variogram models
  vario_list <- lapply(
    seq_len(nlayer),
    .rileyMod_fit_variogram,
    rr = if (missing(x)) r else NULL,
    xx = if (!missing(x)) x else NULL,
    column = column,
    num_sample = num_sample,
    progress = progress, 
    pb = if (progress) pb else NULL,
    cut = cut # add variogram cutoff as parameter
  )
  
  # make a dataframe from variogram models
  vario_data <- data.frame(layers = seq_len(nlayer), range = 1, sill = 1)
  for (v in seq_along(vario_list)){
    vario_data$layers[v] <- if (missing(x)) names(r)[v] else names(x)[v] #<-- original was else column[v] 
    vario_data$range[v] <- vario_list[[v]]$var_model[2, 3]
    vario_data$sill[v] <- vario_list[[v]]$var_model[2, 2]
  }
  
  # order variogram data for plotting
  vario_data <- vario_data[order(vario_data$range), ]
  
  x_obj <- if (missing(x)) sf::st_as_sf(samp_point) else x
  
  size <- the_range <- stats::median(vario_data$range)
  
  if (sf::st_is_longlat(x_obj)) { # this is the chunk that attempts to convert distances from unprojected coords to metric distance
    vario_data$range <- vario_data$range * 1000 # variogram function calculates great circle distance in km for longlat data
    the_range <- the_range * 1000
    size <- the_range/deg_to_metre
  }
  
  # make object for plotting
  vis_block <- sf::st_make_grid(x_obj, cellsize = round(size), what = "polygons")
  vis_block <- sf::st_sf(vis_block[sf::st_as_sf(x_obj)])
  vis_block$folds <- 1:nrow(vis_block)
  plot_data <- list(blocks = vis_block)
  class(plot_data) <- "cv_spatial"
  
  # update num_sample
  num_sample <- ifelse(missing(x), num_sample, nrow(x))
  
  if (nlayer > 1) {
    p1 <- .make_bar_plot(vario_data, the_range, num_sample)
  }
  # plot the spatial blocks
  p2 <- cv_plot(cv = plot_data,
                r = if (!missing(r)) r else NULL,
                label_size = -1) # no label
  p2 <- p2 + ggplot2::ggtitle(
        label = "Spatial blocks",
        subtitle = paste("Using", round(the_range), "metres block size"))
  
  if (plot) {
    if (nlayer > 1) 
      plot(cowplot::plot_grid(p1, p2)) else plot(p2)
  }
  
  final_list <- list(
                     range = the_range,
                     range_table = vario_data, 
                     plots = if (nlayer > 1) list(barchart = p1, map_plot = p2) else p2, 
                     num_sample = num_sample,
                     variograms = vario_list
                    )
  
  # specify the output class
  class(final_list) <- c("cv_spatial_autocor")
  return(final_list)
}

# here's my modified function for fitting variogram model
.rileyMod_fit_variogram = function(
                                   i,
                                   xx = NULL,
                                   rr = NULL,
                                   column = NULL,
                                   num_sample = 10000, 
                                   progress = FALSE,
                                   pb = NULL,
                                   cut = cut
){
  points <- sf::st_as_sf(xx[,i]) # <-- this was originally #points <- xx[column[i]]
  names(points) <- c("target", "geometry")
  
  
  # if coordinates are unprojected, cutoff should be less (b/c variogram will operate in units of km)
  if(sf::st_is_longlat(points) == TRUE){ 
    cut = cut/1000
  }
  
  # if coordinates are unprojected, the variogram will calculate great circle distances in units of km
  fit_vario = automap::autofitVariogram(formula = target ~ 1,
                                        input_data = .as_sp(points),
                                        cutoff = cut#,
                                         #model = c(#'Nug'#,
                                                   #'Sph', 'Exp', 'Gau', 'Ste'
                                                   #) #add more models here if you like (gstat::vgm)
                                         )
  
  # test to see if fitted autocorrelation is greater than the value above which you assume no autocorrelation exists
  # if TRUE, calculate variogram again with cutoff set at one order of magnitude smaller

  counter = 0
  new_cut = cut
  while(max(fit_vario$var_model$range) > new_cut){
    counter = counter + 1
    new_cut = cut/(2*counter) # could adjust coefficent for more or less aggressive downscaling of cut
    
    fit_vario = automap::autofitVariogram(formula = target ~ 1,
                                          input_data = .as_sp(points),
                                          cutoff = new_cut)
    
    if(max(fit_vario$var_model$range) <= new_cut){
      break
    }
  }
  
  if (progress) 
    utils::setTxtProgressBar(pb, i)
  return(fit_vario)
}

.rileyMod_altFit_variogram = function(
    i,
    xx = NULL,
    rr = NULL,
    column = NULL,
    num_sample = 10000, 
    progress = FALSE,
    pb = NULL,
    cut = cut
){
  
  #points <- sf::st_as_sf(xx[,i]) # <-- this was originally #points <- xx[column[i]]
  points <- geoR::as.geodata(pol_dat)
  points$data = points[,93]
  names(points) <- c("target", "geometry")
  
  
  # if coordinates are unprojected, cutoff should be less (b/c variogram will operate in units of km)
  if(sf::st_is_longlat(points) == TRUE){ 
    cut = cut/1000
  }
  
  moo = geoR::variog(points,
                     coords = points$geometry,
                     data = points$target)
}


# the following function is unchanged from original blockCV implementation. Original description follows:
# Annoying step to import sp so there'll be no CRAN errors
# Sp is only require because automap produces different output with latlong sf objects
# Don't use sf::as_Spatial because this depends on sp and requires sp dependency anyway
.as_sp <- function(x) {
  out <- if (sf::st_is_longlat(x)) {
    coords <- sf::st_coordinates(x)
    attrs <- sf::st_drop_geometry(x)
    crs_info <- sf::st_crs(x)$proj4string
    
    sp::SpatialPointsDataFrame(
      coords = coords,
      data = attrs,
      proj4string = sp::CRS(crs_info)
    )
  } else {
    x
  }
  
  return(out)
}

# the following function is unchanged from original blockCV implementation. Original description follows:
# make a bar plot for cv_spatial_autocor
.make_bar_plot <- function(vario_data, the_range, ptnum){
  # change the scale to km
  vario_data$range <- vario_data$range / 1000
  the_range <- the_range / 1000
  
  p <- ggplot2::ggplot(
    data = vario_data,
    ggplot2::aes(y = get("range"),
                 x = stats::reorder(factor(get("layers")),
                                    get("range"),
                                    decreasing = FALSE),
                 color = get("range"))
  ) +
    ggplot2::geom_point(size = 4) +
    ggplot2::geom_segment(
      ggplot2::aes(x = get("layers"), xend = get("layers"), y = 0, yend = get("range")),
      linewidth = 1.5) +
    ggplot2::labs(x = "Variables", y = "Range (km)") +
    ggplot2::theme_bw() +
    ggplot2::ggtitle("Autocorrelation range", subtitle = paste("Based on", ptnum, "sample points"))+
    ggplot2::guides(color = "none") +
    ggplot2::geom_hline(yintercept = the_range, color = 'red', linewidth = 0.5, linetype = 2) +
    ggplot2::annotate("text", x = floor(nrow(vario_data) / 3),
                      y =  (the_range + (max(vario_data$range) / 20)),
                      angle = 270,
                      label = "Block size",
                      color = 'red') +
    ggplot2::coord_flip()
  
  return(p)
}
