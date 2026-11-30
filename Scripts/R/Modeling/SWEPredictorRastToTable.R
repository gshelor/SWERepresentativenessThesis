##### COnverting Raster Predictors to Tabular format for SHAP analysis #####

### loading packages, reading in data
library(pacman)
p_load(here, data.table, arrow, terra)

### reading in topography rasters since they are considered constant throughout the study period
## CONUS
CONUSDEM_rast <- rast(here("Data", "DEM", "CONUS", "CONUSDEMMosaic.tif"))
CONUSSlope_rast <- rast(here("Data", "DEM", "CONUS", "CONUSSlope.tif"))
CONUSAspect_rast <- rast(here("Data", "DEM", "CONUS", "CONUSAspect.tif"))
## Alaska
AKDEM_rast <- rast(here("Data", "DEM", "Alaska", "AKDEMMosaic.tif"))
AKSlope_rast <- rast(here("Data", "DEM", "Alaska", "AKSlope.tif"))
AKAspect_rast <- rast(here("Data", "DEM", "Alaska", "AKAspect.tif"))


for (year in 1993:2020){
  ### CONUS predictor rasters
  CONUSprcpCDMSum <- rast(here("Data", "Daymet", "CONUS", "Mosaics", "TIFFs", "ClippedResampled", "CDM", "CDM_Aggregates", paste0("prcpSum_OctApr", year, "CDMSum.tif")))
  CONUStmeanCDMSum <- rast(here("Data", "Daymet", "CONUS", "Mosaics", "TIFFs", "ClippedResampled", "CDM", "CDM_Aggregates", paste0("tmean_OctApr", year, "CDMSum.tif")))
  CONUSsradMean <- rast(here("Data", "Daymet", "CONUS", "Mosaics", "TIFFs", "ClippedResampled", "CDM", "CDM_Aggregates", paste0("srad_OctApr", year, "Mean.tif")))
  CONUSLandcover <- as.int(rast(here("Data", "Landcover", "CONUS", "ESACCI", "Clipped", "Reclassified", paste0("LC_CONUS_", year, ".tif"))))
  CONUSPredVars <- c(CONUSprcpCDMSum, CONUStmeanCDMSum, CONUSDEM_rast, CONUSSlope_rast, CONUSAspect_rast, CONUSsradMean, CONUSLandcover)
  ### changing names so columns match up with order of predictors in scikit-learn model
  names(CONUSPredVars) <- c("OctApr_prcpSumCDMSum", "OctApr_tmeanCDMSum", "elevation", "slope", "aspect", "OctApr_sradMean", "landcover_triclass")
  ### converting predictor rasters to dataframe
  CONUSPredVars_df <- as.data.frame(CONUSPredVars, xy = TRUE)
  write_parquet(CONUSPredVars_df, here("Data", "SHAP", "PredictorParquet", "CONUS", paste0("CONUS_SWEmaxPredictors", year, ".parquet")))

  ### reading in prediction raster and saving it as a parquet file just in case
  CONUSPredictions <- rast(here("Outputs", "MapTIFFs", "CONUS", paste0("CONUS_SWEmax", year, ".tif")))
  CONUSPredictions_df <- as.data.frame(CONUSPredictions, xy = TRUE)
  write_parquet(CONUSPredictions_df, here("Data", "SHAP", "PredictionParquet", "CONUS", paste0("CONUS_SWEmaxPrediction", year, ".parquet")))


  ### Alaska next
  ### CONUS predictor rasters
  AKOctMayprcpCDMSum <- rast(here("Data", "Daymet", "Alaska", "Mosaics", "TIFFs", "ClippedResampled", "CDM", "CDM_Aggregates", paste0("prcpSum_OctMay", year, "CDMSum.tif")))
  AKOctMaytmeanCDMSum <- rast(here("Data", "Daymet", "Alaska", "Mosaics", "TIFFs", "ClippedResampled", "CDM", "CDM_Aggregates", paste0("tmean_OctMay", year, "CDMSum.tif")))
  AKDecFebprcpSumCDMSum <- rast(here("Data", "Daymet", "Alaska", "Mosaics", "TIFFs", "ClippedResampled", "CDM", "CDM_Aggregates", paste0("prcpSum_DecFeb", year, "CDMSum.tif")))
  AKDecFebtmeanCDMSum <- rast(here("Data", "Daymet", "Alaska", "Mosaics", "TIFFs", "ClippedResampled", "CDM", "CDM_Aggregates", paste0("prcpSum_DecFeb", year, "CDMSum.tif")))
  AKOctMaytminMean <- rast(here("Data", "Daymet", "Alaska", "Mosaics", "TIFFs", "ClippedResampled", "CDM", "CDM_Aggregates", paste0("tmin_OctMay", year, "Mean.tif")))
  AKOctMaytmaxMean <- rast(here("Data", "Daymet", "Alaska", "Mosaics", "TIFFs", "ClippedResampled", "CDM", "CDM_Aggregates", paste0("tmax_OctMay", year, "Mean.tif")))
  AKLandcover <- as.int(rast(here("Data", "Landcover", "Alaska", "ESACCI", "Clipped", "Reclassified", paste0("LC_AK_", year, ".tif"))))
  ### stacking Alaska predictor rasters
  AKPredVars = c(AKOctMayprcpCDMSum, AKOctMaytmeanCDMSum, AKDecFebprcpSumCDMSum, AKDecFebtmeanCDMSum, AKDEM_rast, AKSlope_rast, AKAspect_rast, AKOctMaytminMean, AKOctMaytmaxMean, AKLandcover)
  ### changing names so columns match up with order of predictors in scikit-learn model
  names(AKPredVars) <- c("OctMay_prcpSumCDMSum", "OctMay_tmeanCDMSum", "DecFeb_prcpSumCDMSum", "DecFeb_tmeanCDMSum", "elevation", "slope", "aspect", "OctMay_tminMean", "OctMay_tmaxMean", "landcover_triclass")
  ### converting rasters to dataframe
  AKPredVars_df <- as.data.frame(AKPredVars, xy = TRUE)
  write_parquet(AKPredVars_df, here("Data", "SHAP", "PredictorParquet", "Alaska", paste0("AK_SWEmaxPredictors", year, ".parquet")))

  ### reading in prediction raster and saving it as a parquet file just in case
  AKPredictions <- rast(here("Outputs", "MapTIFFs", "Alaska", paste0("AK_SWEmax", year, ".tif")))
  AKPredictions_df <- as.data.frame(AKPredictions, xy = TRUE)
  write_parquet(AKPredictions_df, here("Data", "SHAP", "PredictionParquet", "Alaska", paste0("AK_SWEmaxPrediction", year, ".parquet")))
}
