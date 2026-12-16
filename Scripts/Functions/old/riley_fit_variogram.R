# this is my modification of the fit.variogram function called in cv_spatial_autocor
# rationale is that the function only permits autocorrelation on continuous covariates presented as continuous rasters
# in my use case, the continuous covariates (pollen types) are points. I don't think there's any reason I can't just use them as such.

# i think the easiest thing to do is adapt it such that x can accept my pollen data

riley_fit_variogram = function (i, xx = NULL, rr = NULL, column = NULL, num_sample = 10000, 
                                progress = FALSE, pb = NULL) 
                      {
                       # if (is.null(xx)) { # can turn all this off, because this won't recieve raster data
                       #   points <- sf::st_as_sf(terra::spatSample(x = stats::setNames(rr[[i]], 
                                    #                                                   "target"), size = num_sample, method = "random", 
                                     #                              as.points = TRUE, na.rm = TRUE))
                        #}
                       # else {
                          #points <- xx[column[i]]
                          points <- sf::st_as_sf(xx[,i])
                          names(points) <- c("target", "geometry")
                       # }
                        #fit_vario <- automap::autofitVariogram(formula = target ~ 
                                                              #   1, input_data = .as_sp(points))
                          fit_vario <- automap::autofitVariogram(formula = target ~ 
                                                                   1, input_data = points) # not sure of if this works without .as_sp(), but pretty sure that just forces formatting
                        if (progress) 
                          utils::setTxtProgressBar(pb, i)
                        return(fit_vario)
}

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