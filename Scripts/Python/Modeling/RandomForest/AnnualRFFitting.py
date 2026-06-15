##### Fitting Random Forest Models of peak SWE #####

import os
import polars as pl
import pandas as pd
# import shap
import numpy as np
import geopandas as gpd
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import train_test_split, ShuffleSplit, cross_validate
from sklearn.metrics import root_mean_squared_error, r2_score
# import fasttreeshap
from datetime import datetime
import random