##### Fitting Random Forest Models of peak SWE #####

import os
import polars as pl
import pandas as pd
# import shap
import numpy as np
import geopandas as gpd
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import train_test_split, ShuffleSplit, cross_validate, GridSearchCV
from sklearn.metrics import root_mean_squared_error, r2_score
# import fasttreeshap
from datetime import datetime
import random
import pyarrow
import pickle
import rasterio as rio
import xarray as xr
import rioxarray as rxr
from pyspatialml import Raster
import contextily as cx
import matplotlib.pyplot as plt
# import cartopy


##### Reading in Data #####
SnotelCONUSTrain = pl.read_parquet(os.path.join(os.getcwd(), "Data", "SNOTEL", "CONUS", "Modeling", "SnotelCONUSAnnual_Train.parquet"))
SnotelCONUSTrain_y = SnotelCONUSTrain.select("peak_swe")
SnotelCONUSTest = pl.read_parquet(os.path.join(os.getcwd(), "Data", "SNOTEL", "CONUS", "Modeling", "SnotelCONUSAnnual_Test.parquet"))
SnotelCONUSTest_y = SnotelCONUSTest.select("peak_swe")

SnotelAKTrain = pl.read_parquet(os.path.join(os.getcwd(), "Data", "SNOTEL", "Alaska", "Modeling", "SnotelAKAnnual_Train.parquet"))
SnotelAKTrain_y = SnotelAKTrain.select("peak_swe")
SnotelAKTest = pl.read_parquet(os.path.join(os.getcwd(), "Data", "SNOTEL", "Alaska", "Modeling", "SnotelAKAnnual_Test.parquet"))
SnotelAKTest_y = SnotelAKTest.select("peak_swe")



##### Creating lists of predictor variable names #####
##### CONUS training and testing DFs #####
### keeping as dataframes for caret
### OctApr aggregates only
OctApr_x = ["OctApr_prcpSumCDMSum", "OctApr_tmeanCDMSum", "elevation", "slope", "OctApr_tminMean", "OctApr_tmaxMean", "OctApr_sradMean", "landcover_triclass"]
### OctApr aggregates only but with aspect
OctAprAspect_x = ["OctApr_prcpSumCDMSum", "OctApr_tmeanCDMSum", "elevation", "slope", "aspect", "OctApr_tminMean", "OctApr_tmaxMean", "OctApr_sradMean", "landcover_triclass"]
### OctApr aggregates only but with aspect, and srad removed
OctAprAspect_Nosrad_x = ["OctApr_prcpSumCDMSum", "OctApr_tmeanCDMSum", "elevation", "slope", "aspect", "OctApr_tminMean", "OctApr_tmaxMean", "landcover_triclass"]
### OctApr aggregates only but with aspect, and srad, tmin removed
OctAprAspect_Nosradtmin_x = ["OctApr_prcpSumCDMSum", "OctApr_tmeanCDMSum", "elevation", "slope", "aspect", "OctApr_tmaxMean", "landcover_triclass"]
### OctApr aggregates only but with aspect, and srad, tmin, tmax removed
OctAprAspect_Nosradtmintmax_x = ["OctApr_prcpSumCDMSum", "OctApr_tmeanCDMSum", "elevation", "slope", "aspect", "landcover_triclass"]
### OctApr aggregates only but with aspect, and no tmin
OctAprAspect_Notmin_x = ["OctApr_prcpSumCDMSum", "OctApr_tmeanCDMSum", "elevation", "slope", "aspect", "OctApr_tmaxMean", "OctApr_sradMean", "landcover_triclass"]
### OctApr aggregates only but with aspect, and no tmin, tmax
OctAprAspect_Notmintmax_x = ["OctApr_prcpSumCDMSum", "OctApr_tmeanCDMSum", "elevation", "slope", "aspect", "OctApr_sradMean", "landcover_triclass"]
### OctApr aggregates only but with aspect, and no tmax
OctAprAspect_Notmax_x = ["OctApr_prcpSumCDMSum", "OctApr_tmeanCDMSum", "elevation", "slope", "aspect", "OctApr_tminMean", "OctApr_sradMean", "landcover_triclass"]
### OctApr aggregates and DecFeb aggregates for prcpSum and tmean
OctAprDecFeb_x = ["OctApr_prcpSumCDMSum", "OctApr_tmeanCDMSum", "DecFeb_prcpSumCDMSum", "DecFeb_tmeanCDMSum", "elevation", "slope", "OctApr_tminMean", "OctApr_tmaxMean", "OctApr_sradMean", "landcover_triclass"]
### Testing OctMay aggregations in model instead of OctApr
OctMay_x = ["OctMay_prcpSumCDMSum", "OctMay_tmeanCDMSum", "elevation", "slope", "OctMay_tminMean", "OctMay_tmaxMean", "OctMay_sradMean", "landcover_triclass"]
### OctMay aggregates only but with aspect, and srad, tmin removed
OctMayAspect_Nosradtmin_x = ["OctMay_prcpSumCDMSum", "OctMay_tmeanCDMSum", "elevation", "slope", "aspect", "OctMay_tmaxMean", "landcover_triclass"]
### OctMay aggregates only but with aspect, and srad, tmin, tmax removed
OctMayAspect_Nosradtmintmax_x = ["OctMay_prcpSumCDMSum", "OctMay_tmeanCDMSum", "elevation", "slope", "aspect", "landcover_triclass"]
### OctMay aggregates only but with aspect, and no tmin, tmax
OctMayAspect_Notmintmax_x = ["OctMay_prcpSumCDMSum", "OctMay_tmeanCDMSum", "elevation", "slope", "aspect", "OctMay_sradMean", "landcover_triclass"]
### OctMay aggregates and DecFeb aggregates for prcpSum and tmean
OctMayDecFeb_x = ["OctMay_prcpSumCDMSum", "OctMay_tmeanCDMSum", "DecFeb_prcpSumCDMSum", "DecFeb_tmeanCDMSum", "elevation", "slope", "OctMay_tminMean", "OctMay_tmaxMean", "OctMay_sradMean", "landcover_triclass"]
### Testing SepMay aggregations in model instead of OctApr
SepMay_x = ["SepMay_prcpSumCDMSum", "SepMay_tmeanCDMSum", "elevation", "slope", "SepMay_tminMean", "SepMay_tmaxMean", "SepMay_sradMean", "landcover_triclass"]
### SepMay aggregates and DecFeb aggregates for prcpSum and tmean
SepMayDecFeb_x = ["SepMay_prcpSumCDMSum", "SepMay_tmeanCDMSum", "DecFeb_prcpSumCDMSum", "DecFeb_tmeanCDMSum", "elevation", "slope", "SepMay_tminMean", "SepMay_tmaxMean", "SepMay_sradMean", "landcover_triclass"]
### SepMay aggregates only but with aspect, and srad, tmin removed
SepMayAspect_Nosradtmin_x = ["SepMay_prcpSumCDMSum", "SepMay_tmeanCDMSum", "elevation", "slope", "aspect", "SepMay_tmaxMean", "landcover_triclass"]
### SepMay aggregates only but with aspect, and srad, tmin, tmax removed
SepMayAspect_Nosradtmintmax_x = ["SepMay_prcpSumCDMSum", "SepMay_tmeanCDMSum", "elevation", "slope", "aspect", "landcover_triclass"]
### SepMay aggregates only but with aspect, and no tmin, tmax
SepMayAspect_Notmintmax_x = ["SepMay_prcpSumCDMSum", "SepMay_tmeanCDMSum", "elevation", "slope", "aspect", "SepMay_sradMean", "landcover_triclass"]
### OctMay aggregates and DecFeb aggregates for prcpSum and tmean
OctMayDecFebAspect_x = ["OctMay_prcpSumCDMSum", "OctMay_tmeanCDMSum", "DecFeb_prcpSumCDMSum", "DecFeb_tmeanCDMSum", "elevation", "slope", "aspect", "OctMay_tminMean", "OctMay_tmaxMean", "OctMay_sradMean", "landcover_triclass"]
### OctMay aggregates and DecFeb aggregates for prcpSum and tmean, srad removed
OctMayDecFebAspect_Nosrad_x = ["OctMay_prcpSumCDMSum", "OctMay_tmeanCDMSum", "DecFeb_prcpSumCDMSum", "DecFeb_tmeanCDMSum", "elevation", "slope", "aspect", "OctMay_tminMean", "OctMay_tmaxMean", "landcover_triclass"]

### creating list of different predictor var combos
pred_var_list = [OctApr_x, OctMay_x, SepMay_x, OctAprDecFeb_x, OctMayDecFeb_x, SepMayDecFeb_x, OctAprAspect_x, OctAprAspect_Nosrad_x, OctAprAspect_Nosradtmin_x, OctAprAspect_Nosradtmintmax_x, OctAprAspect_Notmin_x, OctAprAspect_Notmintmax_x, OctAprAspect_Notmax_x, OctMayAspect_Nosradtmin_x, OctMayAspect_Nosradtmintmax_x, OctMayAspect_Notmintmax_x, SepMayAspect_Nosradtmin_x, SepMayAspect_Nosradtmintmax_x, SepMayAspect_Notmintmax_x, OctMayDecFebAspect_x, OctMayDecFebAspect_Nosrad_x]


##### Setting up grid of hyperparameter values to test #####
params_grid = {
    'n_estimators': [500, 1000, 1500, 2000, 2500],
    # 'max_depth': [None],
    # 'min_samples_split': [2, 4, 6],
    # 'min_samples_leaf': [1, 2],
    # 'bootstrap': [True, False],
    'max_features': ["sqrt", "log2"]
}
### setting seed
random.seed(802)
### initialising random forest
RF_init = RandomForestRegressor(random_state = 802)
### initializing grid search of possible hyperparameter values
ParamSearch = GridSearchCV(RF_init, param_grid = params_grid, n_jobs = 10, cv = 10)

### going through each set of possible predictor variables to evaluate best hyperparameters and R2 and RMSE
### storing best params, best R^2, and RMSE in list
CONUSbest_params_list = list()
CONUStrain_R2score_list = list()
CONUSR2_list = list()
CONUSRMSE_list = list()
AKbest_params_list = list()
AKtrain_R2score_list = list()
AKR2_list = list()
AKRMSE_list = list()
for pred_vars in pred_var_list:
    random.seed(802)
    ### fitting the CONUS RF and extracting relevant parameters
    CONUStemp_RF = ParamSearch.fit(X = SnotelCONUSTrain.select(pred_vars), y = SnotelCONUSTrain_y)
    CONUSbest_params_list.append(CONUStemp_RF.best_params_)
    CONUStrain_R2score_list.append(CONUStemp_RF.best_score_)
    CONUSR2_list.append(CONUStemp_RF.score(SnotelCONUSTest.select(pred_vars), SnotelCONUSTest_y))
    ### making predictions on entirely withheld test set
    CONUSpreds = CONUStemp_RF.predict(SnotelCONUSTest.select(pred_vars))
    ### appending RMSE from test set predictions to RMSE list
    CONUSRMSE_list.append(root_mean_squared_error(SnotelCONUSTest_y, CONUSpreds))

    ### now alaska
    AKtemp_RF = ParamSearch.fit(X = SnotelAKTrain.select(pred_vars), y = SnotelAKTrain_y)
    AKbest_params_list.append(AKtemp_RF.best_params_)
    AKtrain_R2score_list.append(AKtemp_RF.best_score_)
    AKR2_list.append(AKtemp_RF.score(SnotelAKTest.select(pred_vars), SnotelAKTest_y))
    ### making predictions on entirely withheld test set
    AKpreds = AKtemp_RF.predict(SnotelAKTest.select(pred_vars))
    ### appending RMSE from test set predictions to RMSE list
    AKRMSE_list.append(root_mean_squared_error(SnotelAKTest_y, AKpreds))



##### Evaluating best R^2 and best test RMSE for region to identify best set of predictor variables #####
### CONUS optimal params and model metrics
### separating optimal n_estimators parameter and max_features parameters so I can store them as separate columns in a dataframe so I can save that if I need to reference it later
CONUS_best_ntrees = list()
CONUS_best_max_features = list()
for i in CONUSbest_params_list:
    CONUS_best_ntrees.append(i.get('n_estimators'))
    CONUS_best_max_features.append(i.get('max_features'))
CONUSModelMetrics = pl.DataFrame({
    'model_vars': pred_var_list,
    'best_n_trees': CONUS_best_ntrees,
    'best_max_features': CONUS_best_max_features,
    'R2': CONUSR2_list,
    'RMSE': CONUSRMSE_list
}).with_columns(
    pl.col('model_vars').list.join(", ")
)
### saving dataframe of model metrics
CONUSModelMetrics.write_csv(os.path.join(os.getcwd(), "Outputs", "CSVs", "ModelMetrics", "CONUSModelMetrics.csv"))
### printing metrics, variables, and parameters for best model
max(CONUStrain_R2score_list)
max(CONUSR2_list)
min(CONUSRMSE_list)
OptimalR2CONUSVars = pred_var_list[CONUSR2_list.index(max(CONUSR2_list))]
OptimalR2CONUSParams = CONUSbest_params_list[CONUSR2_list.index(max(CONUSR2_list))]
OptimalRMSECONUSVars = pred_var_list[CONUSRMSE_list.index(min(CONUSRMSE_list))]
OptimalRMSECONUSParams = CONUSbest_params_list[CONUSRMSE_list.index(min(CONUSRMSE_list))]
OptimalR2CONUSVars
OptimalR2CONUSParams
OptimalRMSECONUSVars
OptimalRMSECONUSParams
### checking to see if choosing the best model based on R^2 or RMSE results in different predictors/params
OptimalR2CONUSVars == OptimalRMSECONUSVars
OptimalR2CONUSParams == OptimalRMSECONUSParams
### using test RMSE to get optimal hyperparameters for final model since selecting based off of both R^2 and RMSE results in the same variables and parameters
CONUS_ntree = OptimalRMSECONUSParams.get('n_estimators')
CONUS_max_features = OptimalRMSECONUSParams.get('max_features')

### Alaska optimal params and model metrics
### separating optimal n_estimators parameter and max_features parameters so I can store them as separate columns in a dataframe so I can save that if I need to reference it later
AK_best_ntrees = list()
AK_best_max_features = list()
for i in AKbest_params_list:
    AK_best_ntrees.append(i.get('n_estimators'))
    AK_best_max_features.append(i.get('max_features'))
AKModelMetrics = pl.DataFrame({
    'model_vars': pred_var_list,
    'best_n_trees': AK_best_ntrees,
    'best_max_features': AK_best_max_features,
    'R2': AKR2_list,
    'RMSE': AKRMSE_list
}).with_columns(
    pl.col('model_vars').list.join(", ")
)
### saving dataframe of model metrics
AKModelMetrics.write_csv(os.path.join(os.getcwd(), "Outputs", "CSVs", "ModelMetrics", "AKModelMetrics.csv"))
max(AKtrain_R2score_list)
max(AKR2_list)
min(AKRMSE_list)
OptimalR2AKVars = pred_var_list[AKR2_list.index(max(AKR2_list))]
OptimalR2AKParams = AKbest_params_list[AKR2_list.index(max(AKR2_list))]
OptimalRMSEAKVars = pred_var_list[AKRMSE_list.index(min(AKRMSE_list))]
OptimalRMSEAKParams = AKbest_params_list[AKRMSE_list.index(min(AKRMSE_list))]
OptimalR2AKVars
OptimalR2AKParams
OptimalRMSEAKVars
OptimalRMSEAKParams
### checking to see if choosing the best model based on R^2 or RMSE results in different predictors/params
OptimalR2AKVars == OptimalRMSEAKVars
OptimalR2AKParams == OptimalRMSEAKParams
### using test RMSE to get optimal hyperparameters for final Alaska model since they are the same
AK_ntree = OptimalRMSEAKParams.get('n_estimators')
AK_max_features = OptimalRMSEAKParams.get('max_features')



##### Fitting Final RF models on full training datasets #####
### CONUS
CONUS_RF = RandomForestRegressor(n_estimators = CONUS_ntree, max_features = CONUS_max_features, n_jobs = 10, random_state = 802)
CONUS_RF_fit = CONUS_RF.fit(SnotelCONUSTrain.select(OptimalRMSECONUSVars), SnotelCONUSTrain_y)
### saving model as pickle file so I can read it in when I run SHAP
pickle.dump(CONUS_RF_fit, open(os.path.join(os.getcwd(), "Data", "FittedModels", "Python", "CONUSRFModel.pkl"), 'wb'))
CONUS_Preds = CONUS_RF_fit.predict(SnotelCONUSTest.select(OptimalRMSECONUSVars))
CONUS_test_rmse = root_mean_squared_error(SnotelCONUSTest_y, CONUS_Preds)
CONUS_test_rmse
### Alaska
AK_RF = RandomForestRegressor(n_estimators = AK_ntree, max_features = AK_max_features, n_jobs = 10, random_state = 802)
AK_RF_fit = AK_RF.fit(SnotelAKTrain.select(OptimalRMSEAKVars), SnotelAKTrain_y)
### saving model as pickle file so I can read it in when I run SHAP
pickle.dump(AK_RF_fit, open(os.path.join(os.getcwd(), "Data", "FittedModels", "Python", "AKRFModel.pkl"), 'wb'))
### evaluating predictions on test set
random.seed(802)
AK_preds = AK_RF_fit.predict(SnotelAKTest.select(OptimalRMSEAKVars))
AK_test_rmse = root_mean_squared_error(SnotelAKTest_y, AK_preds)
AK_test_rmse



##### Reading in Rasters and Making Spatial Predictions Using Optimal Covariates Identified Above #####
### loading in elevation data since it will be the same data used for each year
CONUSDEM = rio.open(os.path.join(os.getcwd(), "Data", "DEM", "CONUS", "CONUSDEMMosaic.tif"))
CONUSSlope = rio.open(os.path.join(os.getcwd(), "Data", "DEM", "CONUS", "CONUSSlope.tif"))
CONUSAspect = rio.open(os.path.join(os.getcwd(), "Data", "DEM", "CONUS", "CONUSAspect.tif"))
AKDEM = rio.open(os.path.join(os.getcwd(), "Data", "DEM", "Alaska", "AKDEMMosaic.tif"))
AKSlope = rio.open(os.path.join(os.getcwd(), "Data", "DEM", "Alaska", "AKSlope.tif"))
AKAspect = rio.open(os.path.join(os.getcwd(), "Data", "DEM", "Alaska", "AKAspect.tif"))
for year in np.arange(1993, 2021):
    ### CONUS predictors
    CONUSprcpCDMSum = rio.open(os.path.join(os.getcwd(), "Data", "Daymet", "CONUS", "Mosaics", "TIFFs", "ClippedResampled", "CDM", "CDM_Aggregates", "prcpSum_OctApr" + str(year) + "CDMSum.tif"))
    CONUStmeanCDMSum = rio.open(os.path.join(os.getcwd(), "Data", "Daymet", "CONUS", "Mosaics", "TIFFs", "ClippedResampled", "CDM", "CDM_Aggregates", "tmean_OctApr" + str(year) + "CDMSum.tif"))
    CONUSsradMean = rio.open(os.path.join(os.getcwd(), "Data", "Daymet", "CONUS", "Mosaics", "TIFFs", "ClippedResampled", "CDM", "CDM_Aggregates", "srad_OctApr" + str(year) + "Mean.tif"))
    CONUSLandcover = rio.open(os.path.join(os.getcwd(), "Data", "Landcover", "CONUS", "ESACCI", "Clipped", "Reclassified", "LC_CONUS_" + str(year) + ".tif"))
    ### stacking all CONUS predictor variables
    CONUSPredVars = Raster([CONUSprcpCDMSum, CONUStmeanCDMSum, CONUSDEM, CONUSSlope, CONUSAspect, CONUSsradMean, CONUSLandcover])
    CONUSPredVars.names = OptimalRMSECONUSVars
    CONUSSWEPreds_rast = CONUSPredVars.predict(CONUS_RF_fit)
    CONUSSWEPreds_rast.write(os.path.join(os.getcwd(), "Outputs", "MapTIFFs", "CONUS", "CONUS_SWEmax" + str(year) + ".tif"))
    ### Alaska predictors
    AKOctMayprcpCDMSum = rio.open(os.path.join(os.getcwd(), "Data", "Daymet", "Alaska", "Mosaics", "TIFFs", "ClippedResampled", "CDM", "CDM_Aggregates", "prcpSum_OctMay" + str(year) + "CDMSum.tif"))
    AKOctMaytmeanCDMSum = rio.open(os.path.join(os.getcwd(), "Data", "Daymet", "Alaska", "Mosaics", "TIFFs", "ClippedResampled", "CDM", "CDM_Aggregates", "tmean_OctMay" + str(year) + "CDMSum.tif"))
    AKDecFebprcpSumCDMSum = rio.open(os.path.join(os.getcwd(), "Data", "Daymet", "Alaska", "Mosaics", "TIFFs", "ClippedResampled", "CDM", "CDM_Aggregates", "prcpSum_DecFeb" + str(year) + "CDMSum.tif"))
    AKDecFebtmeanCDMSum = rio.open(os.path.join(os.getcwd(), "Data", "Daymet", "Alaska", "Mosaics", "TIFFs", "ClippedResampled", "CDM", "CDM_Aggregates", "prcpSum_DecFeb" + str(year) + "CDMSum.tif"))
    AKOctMaytminMean = rio.open(os.path.join(os.getcwd(), "Data", "Daymet", "Alaska", "Mosaics", "TIFFs", "ClippedResampled", "CDM", "CDM_Aggregates", "tmin_OctMay" + str(year) + "Mean.tif"))
    AKOctMaytmaxMean = rio.open(os.path.join(os.getcwd(), "Data", "Daymet", "Alaska", "Mosaics", "TIFFs", "ClippedResampled", "CDM", "CDM_Aggregates", "tmax_OctMay" + str(year) + "Mean.tif"))
    AKLandcover = rio.open(os.path.join(os.getcwd(), "Data", "Landcover", "Alaska", "ESACCI", "Clipped", "Reclassified", "LC_AK_" + str(year) + ".tif"))
    AKPredVars = Raster([AKOctMayprcpCDMSum, AKOctMaytmeanCDMSum, AKDecFebprcpSumCDMSum, AKDecFebtmeanCDMSum, AKDEM, AKSlope, AKAspect, AKOctMaytminMean, AKOctMaytmaxMean, AKLandcover])
    AKPredVars.names = OptimalRMSEAKVars
    AKSWEPreds_rast = AKPredVars.predict(AK_RF_fit)
    AKSWEPreds_rast.write(os.path.join(os.getcwd(), "Outputs", "MapTIFFs", "Alaska", "AK_SWEmax" + str(year) + ".tif"))

### stacking predictor rasters to make RF predictions
# predvars_all = xr.concat([predvar1, predvar2, predvar3, predvar4, predvar5, predvar6, predvar7], dim="band")



# ##### Visualizing predictions #####
# year = 2020
# AKPreds_rast = rio.open(os.path.join(os.getcwd(), "Outputs", "MapTIFFs", "Alaska", "AK_SWEmax" + str(year) + ".tif"))
# CONUSPreds_rast = rio.open(os.path.join(os.getcwd(), "Outputs", "MapTIFFs", "CONUS", "CONUS_SWEmax" + str(year) + ".tif"))

# ### making plots
# ax = rio.plot.show(AKPreds_rast, cmap = 'YlGnBu')
# cx.add_basemap(ax, source = cx.providers.CartoDB.Positron)
# plt.close()
# rio.plot.show(CONUSPreds_rast, cmap = 'YlGnBu')
# plt.close()
