##### Snow Cover Frequency Mean Calculation #####
starttime <- Sys.time()
##### loading packages, reading in data #####
library(pacman)
p_load(here, tidyverse, sf, terra, parallel)
# options(mc.cores = parallel::detectCores())

AK_AOI <- vect(here("Data", "L3_Ecoregions_USB", "Alaska", "AK_AOI.gpkg"))
CONUS_AOI <- vect(here("Data", "L3_Ecoregions_USB", "CONUS", "CONUS_AOI.gpkg"))
### reading in Sturm layers to use as basis for resampling, reprojecting, etc
AK_Sturm <- rast(here("Data", "SturmListon2021Classes", "Resampled", "AKSturmClasses.tif"))
# plot(AK_Sturm)
CONUS_Sturm <- rast(here("Data", "SturmListon2021Classes", "Resampled", "CONUSSturmClasses.tif"))
Snotel_CONUS_Annual <- vect(here("Data", "SNOTEL", "CONUS", "GIS", "GPKG", "Annual", "SnotelData_CONUS_PeakSWE.gpkg"))

### listing SCF rasters
SCF_files <- list.files(path = here("Data", "SCF", "CONUS"), pattern = "*.tif")
SCF_AK_files <- list.files(path = here("Data", "SCF", "Alaska"), pattern = "*.tif")

##### Reprojecting, cropping, and resampling SCF rasters before averaging #####
scf_years <- c(2003:2008, 2010:2017, 2019, 2020)
scf_ak_years <- c(2003:2008, 2010:2017, 2019, 2020)
for (year in scf_years){
  print(year)
  ### reading in raster
  temp_scf_rast <- rast(here("Data", "SCF", "CONUS", paste0("SCF", year, "US.tif")))
  ### reprojecting raster
  temp_scf_project_rast <- project(temp_scf_rast, CONUS_Sturm, method = "cubicspline", threads = TRUE)
  ### changing NAs to -1 so they quantitatively represent areas with no snow 
  temp_scf_subst_rast <- subst(temp_scf_project_rast, from = NA, to = -1)
  ### clipping to AOI
  temp_scf_crop_rast <- crop(temp_scf_subst_rast, CONUS_AOI, mask = TRUE)
  writeRaster(temp_scf_crop_rast, here("Data", "SCF", "Resampled", "CONUS", paste0("SCF", year, "US.tif")), overwrite = TRUE)
}

### Alaska SCF
for (year in scf_ak_years){
  print(year)
  ### reading in raster, reprojecting it, changing NAs to -1 for pixels with no snow, cropping to AOI
  temp_scf_ak_rast <- rast(here("Data", "SCF", "Alaska", paste0("SCF", year, "AK.tif")))
  temp_scf_ak_project_rast <- project(temp_scf_ak_rast, AK_Sturm, method = "cubicspline", threads = TRUE)
  temp_scf_ak_subst_rast <- subst(temp_scf_ak_project_rast, from = NA, to = -1)
  temp_scf_ak_crop_rast <- crop(temp_scf_ak_subst_rast, AK_AOI, mask = TRUE)
  writeRaster(temp_scf_ak_crop_rast, here("Data", "SCF", "Resampled", "Alaska", paste0("SCF", year, "AK.tif")), overwrite = TRUE)
}

### 2009, 2018 and also all years before 2003 not available due to either failure of the SnowCloudMetrics GEE code or due to MODIS data not being available because MODIS wasn't launched until 1999
SCF_2003 <- rast(here("Data", "SCF", "Resampled", "CONUS", "SCF2003US.tif"))
plot(SCF_2003, main = "Snow Cover Frequency 2003")
SCF_2004 <- rast(here("Data", "SCF", "Resampled", "CONUS", "SCF2004US.tif"))
plot(SCF_2004, main = "Snow Cover Frequency 2004")
SCF_2005 <- rast(here("Data", "SCF", "Resampled", "CONUS", "SCF2005US.tif"))
plot(SCF_2005, main = "Snow Cover Frequency 2005")
SCF_2006 <- rast(here("Data", "SCF", "Resampled", "CONUS", "SCF2006US.tif"))
plot(SCF_2006, main = "Snow Cover Frequency 2006")
SCF_2007 <- rast(here("Data", "SCF", "Resampled", "CONUS", "SCF2007US.tif"))
plot(SCF_2007, main = "Snow Cover Frequency 2007")
SCF_2008 <- rast(here("Data", "SCF", "Resampled", "CONUS", "SCF2008US.tif"))
plot(SCF_2008, main = "Snow Cover Frequency 2008")
# SCF_2009 <- rast(here("Data", "SCF", "Resampled", "CONUS", "SCF2009US.tif"))
# plot(SCF_2009, main = "Snow Cover Frequency 2009")
SCF_2010 <- rast(here("Data", "SCF", "Resampled", "CONUS", "SCF2010US.tif"))
plot(SCF_2010, main = "Snow Cover Frequency 2010")
SCF_2011 <- rast(here("Data", "SCF", "Resampled", "CONUS", "SCF2011US.tif"))
plot(SCF_2011, main = "Snow Cover Frequency 2011")
SCF_2012 <- rast(here("Data", "SCF", "Resampled", "CONUS", "SCF2012US.tif"))
plot(SCF_2012, main = "Snow Cover Frequency 2012")
SCF_2013 <- rast(here("Data", "SCF", "Resampled", "CONUS", "SCF2013US.tif"))
plot(SCF_2013, main = "Snow Cover Frequency 2013")
SCF_2014 <- rast(here("Data", "SCF", "Resampled", "CONUS", "SCF2014US.tif"))
plot(SCF_2014, main = "Snow Cover Frequency 2014")
SCF_2015 <- rast(here("Data", "SCF", "Resampled", "CONUS", "SCF2015US.tif"))
plot(SCF_2015, main = "Snow Cover Frequency 2015")
SCF_2016 <- rast(here("Data", "SCF", "Resampled", "CONUS", "SCF2016US.tif"))
plot(SCF_2016, main = "Snow Cover Frequency 2016")
SCF_2017 <- rast(here("Data", "SCF", "Resampled", "CONUS", "SCF2017US.tif"))
plot(SCF_2017, main = "Snow Cover Frequency 2017")
SCF_2019 <- rast(here("Data", "SCF", "Resampled", "CONUS", "SCF2019US.tif"))
plot(SCF_2019, main = "Snow Cover Frequency 2019")
SCF_2020 <- rast(here("Data", "SCF", "Resampled", "CONUS", "SCF2020US.tif"))
plot(SCF_2020, main = "Snow Cover Frequency 2020")

SCF_rasts_allyears <- c(SCF_2003, SCF_2004, SCF_2005, SCF_2006, SCF_2007, SCF_2008, SCF_2010, SCF_2011, SCF_2012, SCF_2013, SCF_2014, SCF_2015, SCF_2016, SCF_2017, SCF_2019, SCF_2020)

SCF_Climatology <- app(SCF_rasts_allyears, fun = "max")

### checking what percentage of pixels have SCF of 0 (or lower, since NAs were assigned -1)
sum(values(SCF_Climatology) <= 0, na.rm = TRUE) / ncell(SCF_Climatology)

plot(SCF_Climatology, main = "Snow Cover Frequency Max Between 2003-2020, excluding 2009 and 2018")

writeRaster(SCF_Climatology, here("Data", "SCF", "Resampled", "CONUS", "SCF2003_2020.tif"), overwrite = TRUE)

SCF_Climatology_NoSnow <- app(SCF_Climatology, fun = function(x){x[x > 0] <- NA; return(x)})
plot(SCF_Climatology_NoSnow, main = "Areas of No Snow Cover in MODIS Between 2003-2020, excluding 2009 and 2018")

writeRaster(SCF_Climatology_NoSnow, here("Data", "SCF", "Resampled", "CONUS", "SCF2003_2020NoSnow.tif"), overwrite = TRUE)



##### Alaska SCF climatology #####
SCFAK_2003 <- rast(here("Data", "SCF", "Resampled", "Alaska", "SCF2003AK.tif"))
plot(SCFAK_2003, main = "Snow Cover Frequency 2003")
SCFAK_2004 <- rast(here("Data", "SCF", "Resampled", "Alaska", "SCF2004AK.tif"))
plot(SCFAK_2004, main = "Snow Cover Frequency 2004")
SCFAK_2005 <- rast(here("Data", "SCF", "Resampled", "Alaska", "SCF2005AK.tif"))
plot(SCFAK_2005, main = "Snow Cover Frequency 2005")
SCFAK_2006 <- rast(here("Data", "SCF", "Resampled", "Alaska", "SCF2006AK.tif"))
plot(SCFAK_2006, main = "Snow Cover Frequency 2006")
SCFAK_2007 <- rast(here("Data", "SCF", "Resampled", "Alaska", "SCF2007AK.tif"))
plot(SCFAK_2007, main = "Snow Cover Frequency 2007")
SCFAK_2008 <- rast(here("Data", "SCF", "Resampled", "Alaska", "SCF2008AK.tif"))
plot(SCFAK_2008, main = "Snow Cover Frequency 2008")
SCFAK_2010 <- rast(here("Data", "SCF", "Resampled", "Alaska", "SCF2010AK.tif"))
plot(SCFAK_2010, main = "Snow Cover Frequency 2010")
SCFAK_2011 <- rast(here("Data", "SCF", "Resampled", "Alaska", "SCF2011AK.tif"))
plot(SCFAK_2011, main = "Snow Cover Frequency 2011")
SCFAK_2012 <- rast(here("Data", "SCF", "Resampled", "Alaska", "SCF2012AK.tif"))
plot(SCFAK_2012, main = "Snow Cover Frequency 2012")
SCFAK_2013 <- rast(here("Data", "SCF", "Resampled", "Alaska", "SCF2013AK.tif"))
plot(SCFAK_2013, main = "Snow Cover Frequency 2013")
SCFAK_2014 <- rast(here("Data", "SCF", "Resampled", "Alaska", "SCF2014AK.tif"))
plot(SCFAK_2014, main = "Snow Cover Frequency 2014")
SCFAK_2015 <- rast(here("Data", "SCF", "Resampled", "Alaska", "SCF2015AK.tif"))
plot(SCFAK_2015, main = "Snow Cover Frequency 2015")
SCFAK_2016 <- rast(here("Data", "SCF", "Resampled", "Alaska", "SCF2016AK.tif"))
plot(SCFAK_2016, main = "Snow Cover Frequency 2016")
SCFAK_2017 <- rast(here("Data", "SCF", "Resampled", "Alaska", "SCF2017AK.tif"))
plot(SCFAK_2017, main = "Snow Cover Frequency 2017")
SCFAK_2019 <- rast(here("Data", "SCF", "Resampled", "Alaska", "SCF2019AK.tif"))
plot(SCFAK_2019, main = "Snow Cover Frequency 2019")
SCFAK_2020 <- rast(here("Data", "SCF", "Resampled", "Alaska", "SCF2020AK.tif"))
plot(SCFAK_2020, main = "Snow Cover Frequency 2020")


### creating climatology based on max SCF
## areas which never have snow will have max SCF of 0
SCFAK_rasts_allyears <- c(SCFAK_2003, SCFAK_2004, SCFAK_2005, SCFAK_2006, SCFAK_2007, SCFAK_2008, SCFAK_2010, SCFAK_2011, SCFAK_2012, SCFAK_2013, SCFAK_2014, SCFAK_2015, SCFAK_2016, SCFAK_2017, SCFAK_2019, SCFAK_2020)

SCFAK_Climatology <- app(SCFAK_rasts_allyears, fun = "max")

plot(SCFAK_Climatology, main = "Snow Cover Frequency Max Between 2003-2020, excluding 2001, 2002, 2009, and 2018")

### checking what percentage of pixels have SCF of 0 (or lower, since NAs were assigned -1)
sum(values(SCFAK_Climatology) <= 0, na.rm = TRUE) / ncell(SCFAK_Climatology)
### saving climatology raster
writeRaster(SCFAK_Climatology, here("Data", "SCF", "Resampled", "Alaska", "SCF2003_2020.tif"), overwrite = TRUE)

### masking out pixels with no snow so that when I randomly place 0 points, they only go in pixels which have non-NA values, which should only be pixels with 0 SCF
SCFAK_Climatology_NoSnow <- app(SCFAK_Climatology, fun = function(x){x[x > 0] <- NA; return(x)})
plot(SCFAK_Climatology_NoSnow, main = "Areas of No Snow Cover in MODIS Between 2003-2020, excluding 2009 and 2018")

writeRaster(SCFAK_Climatology_NoSnow, here("Data", "SCF", "Resampled", "Alaska", "SCF2003_2020NoSnow.tif"), overwrite = TRUE)

endtime <- Sys.time()
totaltime <- endtime - starttime
totaltime
