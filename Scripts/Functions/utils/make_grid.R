make_grid <- function(pollen, coord_fun = ~ x + y, projection = '+init=epsg:3175', resolution) {
  sp::coordinates(pollen) = coord_fun
  sp::proj4string(pollen) = sp::CRS(projection)
  latlong = sp::spTransform(pollen, '+init=epsg:4326')

  borders = sp::bbox(latlong)

  out_rast = raster::raster(xmn = floor(borders[1,1]),
                             xmx = ceiling(borders[1,2]),
                             ymn = floor(borders[2,1]),
                             ymx = ceiling(borders[2,2]),
                             resolution = resolution,
                             crs = CRS('+init=epsg:4326'))

  out_rast = raster::setValues(out_rast, 1:ncell(out_rast))
  return(out_rast)
}

make_grid_equalArea <- function(pollen, coord_fun = ~ x + y, projection = '+init=epsg:3175', resolution) {
  sp::coordinates(pollen) = coord_fun
  #sp::proj4string(pollen) = sp::CRS(projection)
  #latlong = sp::spTransform(pollen, '+init=epsg:102008')
  #borders = sp::bbox(latlong)
  
  borders = terra::ext(pollen)
  
  out_rast = terra::rast(xmin = floor(borders[1]),
                         xmax = ceiling(borders[2]),
                         ymin = floor(borders[3]),
                         ymax = ceiling(borders[4]),
                         resolution = resolution)
  
  crs(out_rast) = terra::crs('epsg:102008')
  
  terra::set.values(out_rast, cells = 1:ncell(out_rast), values = 1:ncell(out_rast))
  return(out_rast)
}