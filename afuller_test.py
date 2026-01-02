#!/usr/bin/env python3


import pandas as pd
from statsmodels.tsa.stattools import adfuller
import numpy as np

def perform_adf_test(time_series_data, regression='c', autolag='AIC'):
    """
    Performs the Augmented Dickey-Fuller test on a given time series.

    Args:
        time_series_data (pd.Series or list): The data points of the time series.

    Returns:
        None: Prints the test results and interpretation.
    """
    print("--- Running Augmented Dickey-Fuller Test ---")
    
    # Ensure the input is a pandas Series for consistency
    if isinstance(time_series_data, list):
        data = pd.Series(time_series_data)
    else:
        data = time_series_data
        
    # Perform the ADF test
    # print(data.dropna())
    result = adfuller(data.dropna(), regression = regression, autolag = autolag) # .dropna() is crucial if you have missing values
    
    print(f'ADF Statistic: {result[0]:.16f}')
    print(f'p-value: {result[1]:.16f}')
    print('Critical Values:')
    for key, value in result[4].items():
        print(f'\t{key}: {value:.16f}')
        
    # Interpretation based on the p-value
    if result[1] <= 0.05:
        print("\nResult: Reject the null hypothesis (H0).")
        print("Conclusion: The time series is likely stationary and has reached equilibrium.")
    else:
        print("\nResult: Fail to reject the null hypothesis (H0).")
        print("Conclusion: The time series is likely non-stationary (e.g., has a trend/random walk) and has not reached equilibrium.")





df_ = pd.read_csv('alpha_diversity_output_001relab_5prev.tsv',
                  sep='\t',
                  index_col = False)
perform_adf_test(df_['shannon'].to_list(), regression='ctt', autolag='AIC')
perform_adf_test(df_['observed'].to_list(), regression='c', autolag='AIC')
