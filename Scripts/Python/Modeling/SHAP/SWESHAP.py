##### Script for Using Python SHAP library to calculate SHAP values on Peak SWE RF model fit with SKLearn #####
### importing libraries
import os
import polars as pl
import pandas as pd
import numpy as np
# import geopandas as gpd
from sklearn.ensemble import RandomForestRegressor
# from sklearn.model_selection import train_test_split, ShuffleSplit, cross_validate, GridSearchCV
# from sklearn.metrics import mean_squared_error
import fasttreeshap
import shap
from datetime import datetime
import random
import pyarrow
import matplotlib.pyplot as plt
import seaborn as sbn
import pickle
import numba

### setting matplotlib style
# plt.style.available
# plt.style.use('seaborn-v0_8-colorblind')
plt.rcParams.update(plt.rcParamsDefault)
plt.style.use('seaborn-v0_8-paper')
### years to run SHAP for
WaterYears = np.arange(1993, 2021)

### loading it model objects saved as pickle files
CONUSRF_fit = pickle.load(open(os.path.join(os.getcwd(), "Data", "FittedModels", "Python", "CONUSRFModel.pkl"), 'rb'))
AKRF_fit = pickle.load(open(os.path.join(os.getcwd(), "Data", "FittedModels", "Python", "AKRFModel.pkl"), 'rb'))

### initializing explainer
# CONUSSHAPExplainer = fasttreeshap.TreeExplainer(CONUSRF_fit, n_jobs = 14)
# AKSHAPExplainer = fasttreeshap.TreeExplainer(AKRF_fit, n_jobs = 1)
# CONUSSHAPExplainer = shap.TreeExplainer(model = CONUSRF_fit)
# AKSHAPExplainer = shap.TreeExplainer(model = AKRF_fit)
CONUSSHAPExplainer = shap.GPUTreeExplainer(model = CONUSRF_fit)
AKSHAPExplainer = shap.GPUTreeExplainer(model = AKRF_fit)

### list of CONUS predictors from the RF model
CONUSVars_list = ['OctApr_prcpSumCDMSum', 'OctApr_tmeanCDMSum', 'elevation', 'slope', 'aspect', 'OctApr_sradMean', 'landcover_triclass']
AKVars_list = ["OctMay_prcpSumCDMSum", "OctMay_tmeanCDMSum", "DecFeb_prcpSumCDMSum", "DecFeb_tmeanCDMSum", "elevation", "slope", "aspect", "OctMay_tminMean", "OctMay_tmaxMean", "landcover_triclass"]
### list of predictors separated out so they can be written as better-looking x-axis labels on a plot
CONUSVarsLabels_list = ['Oct-Apr Precip CDM Sum (mm)', 'Oct-Apr Mean Temp CDM Sum (C)', 'Elevation (m)', 'Slope (degrees)', 'Aspect (degrees)', 'Oct-Apr Shortwave Radiation Mean (W/m^2)', 'Landcover']
AKVarsLabels_list = ["Oct-May Precip CDM Sum (mm)", "Oct-May Mean Temp CDM Sum (C)", "Dec-Feb Precip CDM Sum (mm)", "Dec-Feb Mean Temp CDM Sum (C)", "Elevation (m)", "Slope (degrees)", "Aspect (degrees)", "Oct-May Mean Min Temp (C)", "OctMay Mean Max Temp (C)", "Landcover"]


### testing out workflow on subset of 1993 data
# CONUSPredictors1993 = pl.scan_parquet(os.path.join(os.getcwd(), "Data", "SHAP", "PredictorParquet", "CONUS", "CONUS_SWEmaxPredictors1993.parquet"))
# CONUSPredictions1993 = pl.scan_parquet(os.path.join(os.getcwd(), "Data", "SHAP", "PredictionParquet", "CONUS", "CONUS_SWEmaxPrediction1993.parquet"))
# CONUSvars_head = CONUSPredictors1993.head(100).select(['OctApr_prcpSumCDMSum', 'OctApr_tmeanCDMSum', 'elevation', 'slope', 'aspect', 'OctApr_sradMean', 'landcover_triclass'])
# CONUSpreds_head = CONUSPredictions1993.head(100).rename({"CONUS_SWEmax1993": "swe_max"})

# AKPredictors1993 = pl.scan_parquet(os.path.join(os.getcwd(), "Data", "SHAP", "PredictorParquet", "Alaska", "AK_SWEmaxPredictors1993.parquet"))
# AKvars_head = AKPredictors1993.head(100).select(["OctMay_prcpSumCDMSum", "OctMay_tmeanCDMSum", "DecFeb_prcpSumCDMSum", "DecFeb_tmeanCDMSum", "elevation", "slope", "aspect", "OctMay_tminMean", "OctMay_tmaxMean", "landcover_triclass"])
# AKPredictions1993 = pl.scan_parquet(os.path.join(os.getcwd(), "Data", "SHAP", "PredictionParquet", "Alaska", "AK_SWEmaxPrediction1993.parquet"))

# CONUSvars_head_xy = CONUSPredictors1993.head(100)

# starttime = datetime.now()
# random.seed(802)
# CONUSvars_head_shap_output = CONUSSHAPExplainer(CONUSvars_head.collect().to_numpy())
# endtime = datetime.now()
# endtime - starttime
# print(endtime - starttime)

### making feature dependence plots
### one hopes that this will still work once I am able to switch to the GPU tree explainer
# fasttreeshap.dependence_plot(0, shap_values = CONUSvars_head_shap_output.values, features = CONUSvars_head.collect().to_numpy(), interaction_index = None, x_jitter = 0, feature_names = ['Oct-Apr Precip Sum CDM Sum', 'Oct-Apr Mean Temp CDM Sum', 'Elevation (m)', 'Slope', 'Aspect', 'Oct-Apr Shortwave Radiation', 'Landcover'], color = 'darkblue')
# plt.ylabel('SHAP Value')
# plt.close()

# fasttreeshap.dependence_plot(1, shap_values = CONUSvars_head_shap_output.values, features = CONUSvars_head.collect().to_numpy(), interaction_index = None, x_jitter = 0, feature_names = ['Oct-Apr Precip Sum CDM Sum', 'Oct-Apr Mean Temp CDM Sum', 'Elevation (m)', 'Slope', 'Aspect', 'Oct-Apr Shortwave Radiation', 'Landcover'], color = 'darkblue')
# plt.ylabel('SHAP Value')
# plt.close()

# fasttreeshap.dependence_plot(2, shap_values = CONUSvars_head_shap_output.values, features = CONUSvars_head.collect().to_numpy(), interaction_index = None, x_jitter = 0, feature_names = ['Oct-Apr Precip Sum CDM Sum', 'Oct-Apr Mean Temp CDM Sum', 'Elevation (m)', 'Slope', 'Aspect', 'Oct-Apr Shortwave Radiation', 'Landcover'], color = 'darkblue')
# plt.ylabel('SHAP Value')
# plt.close()

# fasttreeshap.dependence_plot(3, shap_values = CONUSvars_head_shap_output.values, features = CONUSvars_head.collect().to_numpy(), interaction_index = None, x_jitter = 0, feature_names = ['Oct-Apr Precip Sum CDM Sum', 'Oct-Apr Mean Temp CDM Sum', 'Elevation (m)', 'Slope', 'Aspect', 'Oct-Apr Shortwave Radiation', 'Landcover'], color = 'darkblue')
# plt.ylabel('SHAP Value')
# plt.close()

# fasttreeshap.dependence_plot(4, shap_values = CONUSvars_head_shap_output.values, features = CONUSvars_head.collect().to_numpy(), interaction_index = None, x_jitter = 0, feature_names = ['Oct-Apr Precip Sum CDM Sum', 'Oct-Apr Mean Temp CDM Sum', 'Elevation (m)', 'Slope', 'Aspect', 'Oct-Apr Shortwave Radiation', 'Landcover'], color = 'darkblue')
# plt.ylabel('SHAP Value')
# plt.close()

# fasttreeshap.dependence_plot(5, shap_values = CONUSvars_head_shap_output.values, features = CONUSvars_head.collect().to_numpy(), interaction_index = None, x_jitter = 0, feature_names = ['Oct-Apr Precip Sum CDM Sum', 'Oct-Apr Mean Temp CDM Sum', 'Elevation (m)', 'Slope', 'Aspect', 'Oct-Apr Shortwave Radiation', 'Landcover'], color = 'darkblue')
# plt.ylabel('SHAP Value')
# plt.close()

# fasttreeshap.dependence_plot(6, shap_values = CONUSvars_head_shap_output.values, features = CONUSvars_head.collect().to_numpy(), interaction_index = None, x_jitter = 0, feature_names = ['Oct-Apr Precip Sum CDM Sum', 'Oct-Apr Mean Temp CDM Sum', 'Elevation (m)', 'Slope', 'Aspect', 'Oct-Apr Shortwave Radiation', 'Landcover'], color = 'darkblue')
# plt.ylabel('SHAP Value')
# plt.close()


##### Function to calculate SHAP values using shap.GPUTreeExplainer and create feature dependence plots using polars and matplotlib #####
### function will be run separately on each year's worth of data
### function will run treeSHAP on both CONUS and Alaska in one call
@njit
def calc_shap_vals_plots(swe_year):
    ### first, read in relevant files (parquet files read in as polars lazyframes to try to minimize memory usage) (predictions, predictors)
    CONUSPredictors = pl.scan_parquet(os.path.join(
        os.getcwd(), 
        "Data", 
        "SHAP", 
        "PredictorParquet", 
        "CONUS", 
        "CONUS_SWEmaxPredictors" + str(swe_year) + ".parquet"))
    CONUSPredictions = pl.scan_parquet(os.path.join(
        os.getcwd(), 
        "Data", 
        "SHAP", 
        "PredictionParquet", 
        "CONUS", 
        "CONUS_SWEmaxPrediction" + str(swe_year) + ".parquet"))
    ### extract specifically predictor variable columns (so x and y columns are not included in SHAP process)
    CONUSVars_df = CONUSPredictors.head(25).select(CONUSVars_list)
    CONUSPredictions = CONUSPredictions.head(25).rename({"CONUS_SWEmax" + str(swe_year): "swe_max"})

    AKPredictors = pl.scan_parquet(os.path.join(
        os.getcwd(), 
        "Data", 
        "SHAP", 
        "PredictorParquet", 
        "Alaska", 
        "AK_SWEmaxPredictors" + str(swe_year) + ".parquet"))
    AKPredictions = pl.scan_parquet(os.path.join(
        os.getcwd(), 
        "Data", 
        "SHAP", 
        "PredictionParquet", 
        "Alaska", 
        "AK_SWEmaxPrediction" + str(swe_year) + ".parquet"))
    ### extract specifically predictor variable columns (so x and y columns are not included in SHAP process)
    AKVars_df = AKPredictors.head(25).select(AKVars_list)
    AKPredictions = AKPredictions.head(25).rename({"AK_SWEmax" + str(swe_year): "swe_max"})

    ### Running SHAP on CONUS first
    ### call SHAP algorithm (polars df must be converted to numpy in order for SHAP algorithm to actually run)
    random.seed(802)
    CONUSSHAPOutput = CONUSSHAPExplainer(CONUSVars_df.collect().to_numpy())

    ### take outputs from explainer, change column names to associate SHAP values with the appropriate predictor
    CONUSSHAPs = pl.LazyFrame(CONUSSHAPOutput.values).rename({
        'column_0': 'SHAP_OctApr_prcpSumCDMSum', 
        'column_1': 'SHAP_OctApr_tmeanCDMSum', 
        'column_2': 'SHAP_elevation', 
        'column_3': 'SHAP_slope', 
        'column_4': 'SHAP_aspect', 
        'column_5': 'SHAP_OctApr_sradMean',
        'column_6': 'SHAP_landcover_triclass'}).with_columns(
        (pl.col('SHAP_OctApr_prcpSumCDMSum').abs().alias('AbsSHAP_OctApr_prcpSumCDMSum')),
        (pl.col('SHAP_OctApr_tmeanCDMSum').abs().alias('AbsSHAP_OctApr_tmeanCDMSum')),
        (pl.col('SHAP_elevation').abs().alias('AbsSHAP_elevation')),
        (pl.col('SHAP_slope').abs().alias('AbsSHAP_slope')),
        (pl.col('SHAP_aspect').abs().alias('AbsSHAP_aspect')),
        (pl.col('SHAP_OctApr_sradMean').abs().alias('AbsSHAP_OctApr_sradMean')),
        (pl.col('SHAP_landcover_triclass').abs().alias('AbsSHAP_lancover_triclass'))
    )
    CONUSSHAPsPreds_df = pl.concat([CONUSSHAPs, CONUSVars_df, CONUSPredictions], how = "horizontal").collect()

    ### writing out parquet file of SHAP values, absolute SHAP values, predictors, predictions, and xy columns
    ## will be useful for 
    CONUSSHAPsPreds_df.write_csv(os.path.join(
        os.getcwd(),
        "Data",
        "SHAP",
        "Treeshap",
        "CONUS",
        "CONUSSHAPsPreds_" + str(swe_year) + ".parquet"
    ))

    ### making feature dependence plots, coloring points based on their predicted SWE_max value
    ## CONUS first
    for a in np.arange(0, len(CONUSVars_list)):
        plt.scatter(
            # x = CONUSSHAPsPreds_df["OctApr_prcpSumCDMSum"],
            x = CONUSSHAPsPreds_df[CONUSVars_list[a]],
            # y = CONUSSHAPsPreds_df["SHAP_OctApr_prcpSumCDMSum"],
            y = CONUSSHAPsPreds_df["SHAP_" + CONUSVars_list[a]],
            c = CONUSSHAPsPreds_df["swe_max"],
            cmap="YlGnBu",
            alpha=0.99,
            s = 25
        )
        plt.xlabel(CONUSVarsLabels_list[a])
        plt.ylabel("SHAP Value")
        plt.colorbar(label="Predicted Max SWE")
        plt.savefig(os.path.join(
            os.getcwd(), 
            "Outputs", 
            "Plots", 
            "Treeshap", 
            "FeatureDependence", 
            "CONUS",
            CONUSVars_list[a],
            "CONUS" + str(swe_year) + "_" + CONUSVars_list[a] + "_FeatureDependence.png"))
        plt.close()

    
    ### Running SHAP on Alaska
    ### call SHAP algorithm (polars df must be converted to numpy in order for SHAP algorithm to actually run)
    AKSHAPOutput = AKSHAPExplainer(AKVars_df.collect().to_numpy())

    ### take outputs from explainer, change column names to associate SHAP values with the appropriate predictor
    AKSHAPs = pl.LazyFrame(AKSHAPOutput.values).rename({
        'column_0': 'SHAP_OctMay_prcpSumCDMSum', 
        'column_1': 'SHAP_OctMay_tmeanCDMSum', 
        'column_2': 'SHAP_DecFeb_prcpSumCDMSum', 
        'column_3': 'SHAP_DecFeb_tmeanCDMSum', 
        'column_4': 'SHAP_elevation', 
        'column_5': 'SHAP_slope', 
        'column_6': 'SHAP_aspect', 
        'column_7': 'SHAP_OctMay_tminMean',
        'column_8': 'SHAP_OctMay_tmaxMean',
        'column_9': 'SHAP_landcover_triclass'}).with_columns(
        (pl.col('SHAP_OctMay_prcpSumCDMSum').abs().alias('AbsSHAP_OctMay_prcpSumCDMSum')),
        (pl.col('SHAP_OctMay_tmeanCDMSum').abs().alias('AbsSHAP_OctMay_tmeanCDMSum')),
        (pl.col('SHAP_DecFeb_prcpSumCDMSum').abs().alias('AbsSHAP_DecFeb_prcpSumCDMSum')),
        (pl.col('SHAP_DecFeb_tmeanCDMSum').abs().alias('AbsSHAP_DecFeb_tmeanCDMSum')),
        (pl.col('SHAP_elevation').abs().alias('AbsSHAP_elevation')),
        (pl.col('SHAP_slope').abs().alias('AbsSHAP_slope')),
        (pl.col('SHAP_aspect').abs().alias('AbsSHAP_aspect')),
        (pl.col('SHAP_OctMay_tminMean').abs().alias('AbsSHAP_OctMay_tminMean')),
        (pl.col('SHAP_OctMay_tmaxMean').abs().alias('AbsSHAP_OctMay_tmaxMean')),
        (pl.col('SHAP_landcover_triclass').abs().alias('AbsSHAP_lancover_triclass'))
    )
    AKSHAPsPreds_df = pl.concat([AKSHAPs, AKVars_df, AKPredictions], how = "horizontal").collect()

    ### writing out parquet file of SHAP values, absolute SHAP values, predictors, predictions, and xy columns
    ## will be useful for 
    AKSHAPsPreds_df.write_csv(os.path.join(
        os.getcwd(),
        "Data",
        "SHAP",
        "Treeshap",
        "Alaska",
        "AKSHAPsPreds_" + str(swe_year) + ".parquet"
    ))

    ### making feature dependence plots, coloring points based on their predicted SWE_max value
    ## AK first
    for a in np.arange(0, len(AKVars_list)):
        plt.scatter(
            # x = AKSHAPsPreds_df["OctApr_prcpSumCDMSum"],
            x = AKSHAPsPreds_df[AKVars_list[a]],
            # y = AKSHAPsPreds_df["SHAP_OctApr_prcpSumCDMSum"],
            y = AKSHAPsPreds_df["SHAP_" + AKVars_list[a]],
            c = AKSHAPsPreds_df["swe_max"],
            cmap="YlGnBu",
            alpha=0.99,
            s = 25
        )
        plt.xlabel(AKVarsLabels_list[a])
        plt.ylabel("SHAP Value")
        plt.colorbar(label="Predicted Max SWE")
        plt.savefig(os.path.join(
            os.getcwd(), 
            "Outputs", 
            "Plots", 
            "Treeshap", 
            "FeatureDependence", 
            "Alaska",
            AKVars_list[a],
            "AK" + str(swe_year) + "_" + AKVars_list[a] + "_FeatureDependence.png"))
        plt.close()

### End of Function definition

### Calling function which calculates SHAP values, absolute SHAP values, and create feature dependence plots showing how contributions to predictions varies with changes in a predictor variable's value
### adding code to measure time to run function
starttime = datetime.now()
random.seed(802)
for i in WaterYears:
    print(i)
    calc_shap_vals_plots(i)
endtime = datetime.now()
endtime - starttime
print(endtime - starttime)
