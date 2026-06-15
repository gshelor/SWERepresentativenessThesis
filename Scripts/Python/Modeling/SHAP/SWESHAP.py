##### Testing Python version of Treeshap (treeexplainer) and also fasttreeSHAP #####

import os
import polars as pl
import pandas as pd
import numpy as np
import geopandas as gpd
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import train_test_split, ShuffleSplit, cross_validate
from sklearn.metrics import mean_squared_error
import fasttreeshap
import shap
from datetime import datetime
import random
import pyarrow



### reading in snotel geopackage
# SnotelCONUS = gpd.read_file(os.path.join(os.getcwd(), "Data", "SNOTEL", "CONUS", "GIS", "GPKG", "Annual", "SnotelCONUSAnnualZeroPts_PeakSWE_Covars.gpkg"))
### converting to dataframe for modeling
# SnotelCONUS_df = (
#     pl.from_pandas(SnotelCONUS.drop(columns = ["geometry"]))
#     .with_columns(pl.Series("geometry", SnotelCONUS["geometry"].to_list()))
# )
### selecting x and y columns so they are the only ones included in modeling
# SnotelCONUSVars_df = SnotelCONUS_df.select(["OctApr_prcpSumCDMSum", "OctApr_tmeanCDMSum", "elevation", "slope", "aspect", "landcover_triclass"])
# SnotelCONUSSWE = SnotelCONUS_df.select('peak_swe')
SnotelCONUSVars_df = pl.read_csv(os.path.join(os.getcwd(), "peak_swe_vars.csv"))
SnotelCONUSSWE = pl.read_csv(os.path.join(os.getcwd(), 'peak_swe.csv'))

### creating 70% train/test split
trainx, testx, trainy, testy = train_test_split(SnotelCONUSVars_df, SnotelCONUSSWE, test_size = 0.3, random_state = 802)

RF_init = RandomForestRegressor(n_estimators = 2500, max_features = 'sqrt', n_jobs = 8, random_state = 802)

RF_fit = RF_init.fit(trainx, trainy)
RF_fit.score(testx, testy)

ftshap_test = fasttreeshap.TreeExplainer(RF_fit, n_jobs = 2)

rasterpredictors = pl.read_csv(os.path.join(os.getcwd(), "Data", "SHAP", "PredictorCSVs", "CONUS", "CONUS_SWEmaxPredictors1996.csv"))
vars_head = rasterpredictors.head(100).select(['OctApr_prcpSumCDMSum', 'OctApr_tmeanCDMSum', 'elevation', 'slope', 'aspect', 'landcover_triclass'])

vars_head_xy = rasterpredictors.head(100)
starttime = datetime.now()
random.seed(802)
vars_head_shap_output = ftshap_test(vars_head.to_numpy())
endtime = datetime.now()

endtime - starttime
# print(endtime - starttime)


type(vars_head_shap_output)

fasttreeshap.dependence_plot(0, shap_values = vars_head_shap_output.values, features = vars_head.to_numpy(), interaction_index = None, x_jitter = 0, feature_names = ['OctApr Precip Sum CDM Sum', 'OctApr_tmeanCDMSum', 'elevation', 'slope', 'aspect', 'landcover_triclass'])

fasttreeshap.dependence_plot(1, shap_values = vars_head_shap_output.values, features = vars_head.to_numpy(), interaction_index = None, x_jitter = 0, feature_names = ['OctApr Precip Sum CDM Sum', 'OctApr_tmeanCDMSum', 'elevation', 'slope', 'aspect', 'landcover_triclass'])

fasttreeshap.dependence_plot(2, shap_values = vars_head_shap_output.values, features = vars_head.to_numpy(), interaction_index = None, x_jitter = 0, feature_names = ['OctApr Precip Sum CDM Sum', 'OctApr_tmeanCDMSum', 'elevation', 'slope', 'aspect', 'landcover_triclass'])

fasttreeshap.dependence_plot(3, shap_values = vars_head_shap_output.values, features = vars_head.to_numpy(), interaction_index = None, x_jitter = 0, feature_names = ['OctApr Precip Sum CDM Sum', 'OctApr_tmeanCDMSum', 'elevation', 'slope', 'aspect', 'landcover_triclass'])

fasttreeshap.dependence_plot(4, shap_values = vars_head_shap_output.values, features = vars_head.to_numpy(), interaction_index = None, x_jitter = 0, feature_names = ['OctApr Precip Sum CDM Sum', 'OctApr_tmeanCDMSum', 'elevation', 'slope', 'aspect', 'landcover_triclass'])

fasttreeshap.dependence_plot(5, shap_values = vars_head_shap_output.values, features = vars_head.to_numpy(), interaction_index = None, x_jitter = 0, feature_names = ['OctApr Precip Sum CDM Sum', 'OctApr_tmeanCDMSum', 'elevation', 'slope', 'aspect', 'landcover_triclass'])

poopypants = pl.DataFrame(vars_head_shap_output.values)


