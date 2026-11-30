##### Fixing plots from SWE_max maps so the scale is the same #####

library(pacman)
p_load(here, tidyverse, terra, sf, tidyterra, RColorBrewer, viridis, ggthemes, ggspatial, tmap, basemaps, maptiles)#, ggbasemap)
years <- 1993:2020

### CONUS AOI
CONUS_AOI <- read_sf(here("Data", "L3_Ecoregions_USB", "CONUS", "CONUSEcoregionsNoStates.gpkg"))
### Alaska AOI
AK_AOI <- read_sf(here("Data", "L3_Ecoregions_USB", "Alaska", "AK_AOI.gpkg"))
# AK_DEM <- rast(here("Data", "DEM", "Alaska", "AKDEMMosaic.tif"))
# AK_Slope <- rast(here("Data", "DEM", "Alaska", "AKSlope.tif"))
# AK_Aspect <- rast(here("Data", "DEM", "Alaska", "AKAspect.tif"))
# AK_Slope <- terrain(AK_DEM, "slope", neighbors = 8, unit = "radians")
# AK_Aspect <- terrain(AK_DEM, "aspect", neighbors = 8, unit = "radians")
# AK_Hillshade <- shade(AK_Slope, AK_Aspect)
# CONUS_DEM <- rast(here("Data", "DEM", "CONUS", "CONUSDEMMosaic.tif"))
# CONUS_Slope <- rast(here("Data", "DEM", "CONUS", "CONUSSlope.tif"))
# CONUS_Aspect <- rast(here("Data", "DEM", "CONUS", "CONUSAspect.tif"))
# CONUS_Slope <- terrain(CONUS_DEM, "slope", neighbors = 8, unit = "radians")
# CONUS_Aspect <- terrain(CONUS_DEM, "aspect", neighbors = 8, unit = "radians")
# CONUS_Hillshade <- shade(CONUS_Slope, CONUS_Aspect)
### basemaps
# CONUS_bmap <- basemap_terra(ext = st_bbox(st_transform(st_buffer(st_as_sf(aggregate(vect(CONUS_AOI))), dist = 10000), 4326)), map_service = "esri", map_type = "world_light_gray_base")
# CONUS_bmap <- basemap_terra(ext = st_bbox(st_buffer(st_as_sf(aggregate(vect(CONUS_AOI))), dist = 10000)), map_service = "esri", map_type = "world_light_gray_base")
# AK_bmap <- basemap_terra(ext = st_bbox(st_buffer(st_as_sf(aggregate(vect(AK_AOI))), dist = 100000)), map_service = "esri", map_type = "world_light_gray_base")
# AK_AOI_WGS <- st_transform(st_as_sf(buffer(aggregate(vect(AK_AOI)), 1000000)), 4326)
# AK_AOI_WGS <- st_transform(AK_AOI, 4326)
# CONUS_AOI_WGS <- st_transform(st_as_sf(buffer(aggregate(vect(CONUS_AOI)), 1000000)), 4326)
# AK_maptiles <- maptiles::get_tiles(st_bbox(AK_AOI_WGS), provider = "CartoDB.Positron")
# CONUS_maptiles <- maptiles::get_tiles(st_bbox(CONUS_AOI_WGS), provider = "CartoDB.Positron")
# extra_bbox <- st_bbox(c(xmin = 1), xmax = -100, ymin = 45, ymax = 90, crs = 4326)
# extra_maptiles <- get_tiles(extra_bbox, provider = "CartoDB.Positron")

##### calculating max SWE value to use as the max value in plot's color scales #####
### reading in rasters, calculating max value, checking other rasters to see if their max is bigger
## setting max to 0 as the first value to beat
AKswemax_vals <- c()
AKswemean_vals <- c()
for (i in 1:length(years)){
  temp_rast <- rast(here("Outputs", "MapTIFFs", "Alaska", paste0("AK_SWEmax", years[i], ".tif")))
  temp_max <- max(values(temp_rast), na.rm = TRUE)
  temp_mean <- mean(values(temp_rast), na.rm = TRUE)
  AKswemax_vals <- c(AKswemax_vals, temp_max)
  AKswemean_vals <- c(AKswemean_vals, temp_mean)
}
### rounding highest SWE value to nearest number divisible by 100
AKswemax <- ceiling(mean(AKswemax_vals, na.rm = TRUE) / 100) * 100

## setting max to 0 as the first value to beat
CONUSswemax_vals <- c()
CONUSswemean_vals <- c()
for (i in 1:length(years)){
  temp_rast <- rast(here("Outputs", "MapTIFFs", "CONUS", paste0("CONUS_SWEmax", years[i], ".tif")))
  temp_max <- max(values(temp_rast), na.rm = TRUE)
  temp_mean <- mean(values(temp_rast), na.rm = TRUE)
  CONUSswemax_vals <- c(CONUSswemax_vals, temp_max)
  CONUSswemean_vals <- c(CONUSswemean_vals, temp_mean)
}
### rounding highest SWE value to nearest number divisible by 100
CONUSswemax <- ceiling(mean(CONUSswemax_vals, na.rm = TRUE) / 100) * 100

### making plots
for (i in 1:length(years)){
  ##### Alaska plots #####
  temp_rast <- rast(here("Outputs", "MapTIFFs", "Alaska", paste0("AK_SWEmax", years[i], ".tif")))
  
  # AKSWE_plot <- ggplot() +
  #   theme_bw() +
  #   # geom_spatraster_rgb(data = AK_maptiles) +
  #   add_basemap(data = AK_AOI_WGS, url = "https://a.basemaps.cartocdn.com/light_all/{z}/{x}/{y}.png") +
  #   # geom_spatraster_rgb(data = AK_bmap) +
  #   geom_spatraster(data = temp_rast) +
  #   scale_fill_whitebox_c(palette = "deep", direction = 1, name = "Peak SWE (mm)", limits = c(0, AKswemax)) +
  #   geom_sf(data = AK_AOI, fill = NA, color = "black") +
  #   ggtitle(label = paste0("Predicted Peak SWE for Water Year ", years[i])) +
  #   ggspatial::annotation_scale(location = "br") +
  #   ggspatial::annotation_north_arrow(location = "tr", height = unit(1.25, "cm"), width = unit(1.25, "cm")) +
  #   theme(plot.title = element_text(hjust = 0.5), plot.subtitle = element_text(hjust = 0.5)) +
  #   coord_sf(xlim = c(st_bbox(AK_AOI)[1], st_bbox(AK_AOI)[3]), ylim = c(st_bbox(AK_AOI)[2], st_bbox(AK_AOI)[4]), crs = st_crs(AK_AOI), datum = st_crs(AK_AOI))
  # AKSWE_plot

  ### what if i used tmap
  AKSWE_plot <- tm_shape(temp_rast, bbox = st_bbox(AK_AOI), crs = st_crs(AK_AOI), unit = "metric") +
    tm_crs(crs = st_crs(AK_AOI)) +
    # tm_raster(col.scale = tm_scale_continuous(values = whitebox.colors(n = 100, palette = "deep"))) +
    tm_raster(col.scale = tm_scale_continuous(values = "brewer.yl_gn_bu", limits = c(0, AKswemax), outliers.trunc = TRUE), col.legend = tm_legend(title = "Peak SWE (mm)", reverse = TRUE, position = c("left", "top"), bg = FALSE, frame = FALSE))+#, text.color = "white", bg = FALSE, bg.alpha = 1, frame = FALSE, bg.color = NA)) +
    # tm_shape(AK_DEM) +
    # tm_raster(col.scale = tm_scale_continuous(values = c("black", "white")), col.legend = tm_legend_hide(), blend = "overlay") +
    # tm_shape(AK_Hillshade) +
    # tm_raster(col.scale = tm_scale_continuous(values = c("black", "white")), col.legend = tm_legend_hide(), blend = "overlay") +
    tm_shape(AK_AOI) +
    tm_borders(col = "black", lwd = 1) +
    # tm_basemap("CartoDB.Positron") +
    tm_basemap("Esri.WorldGrayCanvas") +
    tm_title(text = paste0("Predicted Peak SWE for Alaska, Water Year ", years[i]), position = tm_pos_out("center", "top", align.h = "center")) +
    tm_scalebar(position = c("right", "bottom"))+#, text.color = "white") +
    tm_compass(type = "arrow", position = c("right", "top"))
    # tm_layout(title.position = c("center", "top"))
    # tm_basemap("")
  AKSWE_plot
  tmap_save(tm = AKSWE_plot, filename = here("Outputs", "Plots", "SWEMaxMaps", "Alaska", "1Km", paste0("AKmSWE", years[i], "_1km.png")))
  ### saving ggplot
  # ggsave(here("Outputs", "Plots", "SWEMaxMaps", "Alaska", "1Km", paste0("AKmSWE", years[i], "_1km.png")))

  ### making plot without title so it will be better suited for publication (captions used in publication to describe/title plot)
  # AKSWE_plot2 <- ggplot() +
  #   theme_bw() +
  #   # geom_spatraster_rgb(data = AK_bmap) +
  #   geom_spatraster(data = temp_rast) +
  #   scale_fill_whitebox_c(palette = "deep", direction = 1, name = "Peak SWE (mm)", limits = c(0, AKswemax)) +
  #   geom_sf(data = AK_AOI, fill = NA, color = "black") +
  #   # ggtitle(label = paste0("Predicted Peak SWE for Water Year ", year)) +
  #   ggspatial::annotation_scale(location = "br") +
  #   ggspatial::annotation_north_arrow(location = "tr", height = unit(1.25, "cm"), width = unit(1.25, "cm")) +
  #   theme(plot.title = element_text(hjust = 0.5), plot.subtitle = element_text(hjust = 0.5))
  # AKSWE_plot2
  AKSWE_plot2 <- tm_shape(temp_rast, bbox = st_bbox(AK_AOI), crs = st_crs(AK_AOI), unit = "metric") +
    tm_crs(crs = st_crs(AK_AOI)) +
    # tm_raster(col.scale = tm_scale_continuous(values = whitebox.colors(n = 100, palette = "deep"))) +
    tm_raster(col.scale = tm_scale_continuous(values = "brewer.yl_gn_bu", limits = c(0, AKswemax), outliers.trunc = TRUE), col.legend = tm_legend(title = "Peak SWE (mm)", reverse = TRUE, position = c("left", "top"), bg = FALSE, frame = FALSE))+#, text.color = "white", bg = FALSE, bg.alpha = 1, frame = FALSE, bg.color = NA)) +
    tm_shape(AK_AOI) +
    tm_borders(col = "black", lwd = 1) +
    tm_basemap("Esri.WorldGrayCanvas") +
    # tm_title(text = paste0("Predicted Peak SWE for Alaska, Water Year ", years[i]), position = tm_pos_out("center", "top", align.h = "center")) +
    tm_scalebar(position = c("right", "bottom"))+#, text.color = "white") +
    tm_compass(type = "arrow", position = c("right", "top"))
    # tm_layout(title.position = c("center", "top"))
    # tm_basemap("")
  AKSWE_plot2
  tmap_save(tm = AKSWE_plot2, filename = here("Outputs", "Plots", "SWEMaxMaps", "PaperFigures", "Alaska", paste0("AKmSWE", years[i], "_1km.png")))


  ### saving ggplot
  # ggsave(here("Outputs", "Plots", "SWEMaxMaps", "PaperFigures", "Alaska", paste0("AKmSWE", years[i], "_1km.png")))
  
  
  ##### Making CONUS plots #####
  temp_rast <- rast(here("Outputs", "MapTIFFs", "CONUS", paste0("CONUS_SWEmax", years[i], ".tif")))
  
  # CONUSSWE_plot <- ggplot() +
  #   theme_bw() +
  #   geom_spatraster_rgb(data = project(CONUS_bmap, temp_rast)) +
  #   geom_spatraster(data = temp_rast) +
  #   scale_fill_whitebox_c(palette = "deep", direction = 1, name = "Peak SWE (mm)", limits = c(0, CONUSswemax)) +
  #   geom_sf(data = CONUS_AOI, fill = NA, color = "black") +
  #   ggtitle(label = paste0("Predicted Peak SWE for Water Year ", years[i])) +
  #   ggspatial::annotation_scale(location = "br") +
  #   ggspatial::annotation_north_arrow(location = "bl", height = unit(1.25, "cm"), width = unit(1.25, "cm")) +
  #   theme(plot.title = element_text(hjust = 0.5), plot.subtitle = element_text(hjust = 0.5)) +
  #   coord_sf(crs = st_crs(CONUS_AOI), datum = st_crs(CONUS_AOI), xlim = c(st_bbox(CONUS_AOI)[1], st_bbox(CONUS_AOI)[3]), ylim = c(st_bbox(CONUS_AOI)[2], st_bbox(CONUS_AOI)[4]))
  # CONUSSWE_plot
  # ### saving ggplot
  # ggsave(here("Outputs", "Plots", "SWEMaxMaps", "CONUS", "1Km", paste0("CONUSmSWE", years[i], ".png")))

  ### switching to tmap because I like the visual better
  CONUSSWE_plot <- tm_shape(temp_rast, bbox = st_bbox(CONUS_AOI), crs = st_crs(CONUS_AOI), unit = "metric") +
    tm_crs(crs = st_crs(CONUS_AOI)) +
    # tm_raster(col.scale = tm_scale_continuous(values = whitebox.colors(n = 100, palette = "deep"))) +
    tm_raster(col.scale = tm_scale_continuous(values = "brewer.yl_gn_bu", limits = c(0, CONUSswemax), outliers.trunc = TRUE), col.legend = tm_legend(title = "Peak SWE (mm)", reverse = TRUE, position = c("right", "bottom"), bg = FALSE, height = 16, width = 6, frame = FALSE, title.size = 0.75))+#, text.color = "white", bg = FALSE, bg.alpha = 1, frame = FALSE, bg.color = NA)) +
    # tm_shape(CONUS_Hillshade) +
    # tm_raster(col.scale = tm_scale_continuous(values = c("black", "white")), col.legend = tm_legend_hide(), blend = "overlay") +
    tm_shape(CONUS_AOI) +
    tm_borders(col = "black", lwd = 1) +
    # tm_basemap("CartoDB.Positron") +
    tm_basemap("Esri.WorldGrayCanvas") +
    # tm_basemap("OpenStreetMap") +
    tm_title(text = paste0("Predicted Peak SWE for Western US, Water Year ", years[i]), position = tm_pos_out("center", "top", align.h = "center")) +
    tm_scalebar(position = c("left", "bottom"))+#, text.color = "white") +
    tm_compass(type = "arrow", position = c("right", "top"))
    # tm_layout(title.position = c("center", "top"))
    # tm_basemap("")
  # CONUSSWE_plot
  tmap_save(tm = CONUSSWE_plot, filename = here("Outputs", "Plots", "SWEMaxMaps", "CONUS", "1Km", paste0("CONUSmSWE", years[i], "_1km.png")))
  
  ### removing title for plots going into figures
  # CONUSSWE_plot2 <- ggplot() +
  #   theme_bw() +
  #   # geom_spatraster_rgb(data = CONUS_bmap) +
  #   geom_spatraster(data = temp_rast) +
  #   scale_fill_whitebox_c(palette = "deep", direction = 1, name = "Peak SWE (mm)", limits = c(0, CONUSswemax)) +
  #   geom_sf(data = CONUS_AOI, fill = NA, color = "black") +
  #   # ggtitle(label = paste0("Predicted Peak SWE for Water Year ", year)) +
  #   ggspatial::annotation_scale(location = "br") +
  #   ggspatial::annotation_north_arrow(location = "bl", height = unit(1.25, "cm"), width = unit(1.25, "cm")) +
  #   theme(plot.title = element_text(hjust = 0.5), plot.subtitle = element_text(hjust = 0.5))
  # CONUSSWE_plot2
  # ### saving ggplot
  # ggsave(here("Outputs", "Plots", "SWEMaxMaps", "PaperFigures", "CONUS", paste0("CONUSmSWE", years[i], ".png")))

  CONUSSWE_plot2 <- tm_shape(temp_rast, bbox = st_bbox(CONUS_AOI), crs = st_crs(CONUS_AOI), unit = "metric") +
    tm_crs(crs = st_crs(CONUS_AOI)) +
    # tm_raster(col.scale = tm_scale_continuous(values = whitebox.colors(n = 100, palette = "deep"))) +
    tm_raster(col.scale = tm_scale_continuous(values = "brewer.yl_gn_bu", limits = c(0, CONUSswemax), outliers.trunc = TRUE), col.legend = tm_legend(title = "Peak SWE (mm)", reverse = TRUE, position = c("right", "bottom"), bg = FALSE, height = 16, width = 6, frame = FALSE, title.size = 0.75))+#, text.color = "white", bg = FALSE, bg.alpha = 1, frame = FALSE, bg.color = NA)) +
    tm_shape(CONUS_AOI) +
    tm_borders(col = "black", lwd = 1) +
    tm_basemap("Esri.WorldGrayCanvas") +
    # tm_title(text = paste0("Predicted Peak SWE for Western US, Water Year ", years[i]), position = tm_pos_out("center", "top", align.h = "center")) +
    tm_scalebar(position = c("left", "bottom"))+#, text.color = "white") +
    tm_compass(type = "arrow", position = c("right", "top"))
    # tm_layout(title.position = c("center", "top"))
    # tm_basemap("")
  # AKSWE_plot
  tmap_save(tm = CONUSSWE_plot2, filename = here("Outputs", "Plots", "SWEMaxMaps", "PaperFigures", "CONUS", "1Km", paste0("CONUSmSWE", years[i], "_1km.png")))
}



##### Calculating Average max SWE prediction for each cell #####
### Alaska
for (i in 1:length(years)){
  temp_rast <- rast(here("Outputs", "MapTIFFs", "Alaska", paste0("AK_SWEmax", years[i], ".tif")))
  if (i == 1){
    AKSWE_rasts <- temp_rast
  } else{
    AKSWE_rasts <- c(AKSWE_rasts, temp_rast)
  }
}

### calculating mean
AKSWEMean_rast <- app(AKSWE_rasts, fun = "mean")
plot(AKSWEMean_rast)
writeRaster(AKSWEMean_rast, here("Outputs", "MapTIFFs", "Alaska", "Summary", "AKSWEmaxMean.tif"), overwrite = TRUE)

### CONUS
for (i in 1:length(years)){
  temp_rast <- rast(here("Outputs", "MapTIFFs", "CONUS", paste0("CONUS_SWEmax", years[i], ".tif")))
  if (i == 1){
    CONUSSWE_rasts <- temp_rast
  } else{
    CONUSSWE_rasts <- c(CONUSSWE_rasts, temp_rast)
  }
}

### calculating mean
CONUSSWEMean_rast <- app(CONUSSWE_rasts, fun = "mean")
plot(CONUSSWEMean_rast)
max(CONUSSWEMean_rast, na.rm = TRUE)
writeRaster(CONUSSWEMean_rast, here("Outputs", "MapTIFFs", "CONUS", "Summary", "CONUSSWEmaxMean.tif"), overwrite = TRUE)
