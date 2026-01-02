#!/usr/bin/env python3

import numpy as np
import pandas as pd

"""
NAME: calc_smooth_curve_slopes.py
DATE: 05.11.2025
AUTHOR: Kun D. HUANG
DESCRIPTION: This script calculates the slopes of smoothed curves from input data.
Algorithm: 1) it takes input data points in a list as response variable.
           2) optionally, it takes a list of x values as predictor variable. Otherwise, it uses the index of the response variable as x values.
           3) it applies a smoothing function (e.g., spline) to the response
           4) it computes the slopes of the smoothed curve at each x value.
"""


def calc_smooth_curve_slopes(y_values, x_values=None, smoothing_factor=2, method = 'gaus'):
    """
    Calculate the slopes of a smoothed curve from input data points.

    Parameters:
    y_values (list or np.array): The response variable data points.
    x_values (list or np.array, optional): The predictor variable data points. If None, indices of y_values are used.
    smoothing_factor (float): The smoothing factor for the spline.

    Returns:
    np.array: Slopes of the smoothed curve at each x value.
    """

    # Convert input to numpy arrays
    y = np.array(y_values)
    if x_values is None:
        x = np.arange(len(y))
    else:
        x = np.array(x_values)

    # Fit a smoothing spline to the data
    from scipy.ndimage import gaussian_filter1d
    if method == 'gaus':    
        smoothed = gaussian_filter1d(y, sigma=smoothing_factor)
        slopes = np.gradient(smoothed, x)
        
    if method == 'spline':
        from scipy.interpolate import UnivariateSpline
        spline = UnivariateSpline(x, y, s=smoothing_factor)
        smoothed = spline(x)
        # Calculate the derivative of the spline
        # derivative = spline.derivative()
        slopes = np.gradient(smoothed, x)
        # slopes = derivative(x)
        
    # spline = UnivariateSpline(x, y, s=smoothing_factor)

    # Calculate the first derivative (slope) of the spline

    # return slopes
    return smoothed, slopes

# Example usage
if __name__ == "__main__":
    response_df = pd.read_csv("CompleteGAMData_DiversitySGB.tsv",
                              sep = "\t",
                              index_col = False)
    foods = open("tmp_foods.txt").read().splitlines()
    sgbs = ["Shannon", "Richness", "t__SGB5057",
            "t__SGB6310", "t__SGB1814", "t__SGB6460",
            "t__SGB1588", "t__SGB714", "t__SGB380",
            "t__SGB2108", "t__SGB15315" , "t__SGB4644",
            "t__SGB15236", "t__SGB15340" , "t__SGB4874",
            "t__SGB15318", "t__SGB101324", "t__SGB14306",
            "t__SGB4882", "t__SGB15013" , "t__SGB4303",
            "t__SGB5082"]

    # sgbs = [i for i in response_df.columns if i.startswith("t__SGB")]
    matrix = []
    for food in foods:
        sgb_perc_list = []
        for sgb in sgbs:
            cured_meat_consumption = response_df[food].tolist()
            # Calculate slopes
            sgb_curve, sgb_slopes = calc_smooth_curve_slopes(response_df[sgb].tolist(), smoothing_factor=2, method='gaus')
            consumption_curve, consumption_slopes = calc_smooth_curve_slopes(cured_meat_consumption, smoothing_factor=2, method='gaus')

            # Calculate the percentage of slopes that are either both positive or both negative
            matching_signs = sum(
                (sgb_slope > 0 and consumption_slope > 0) or (sgb_slope < 0 and consumption_slope < 0)
                for sgb_slope, consumption_slope in zip(sgb_slopes, consumption_slopes)
            )
            percentage_matching = (matching_signs / len(sgb_slopes)) * 100
            sgb_perc_list.append(percentage_matching)
        matrix.append(sgb_perc_list)
    
    df_ = pd.DataFrame(matrix, columns=sgbs)
    df_.insert(0, "food", foods)
    import pprint
    pprint.pprint(df_)        
    df_.to_csv("SGB_food_consump_mathced_perc.tsv", sep="\t", index=False)
            
            

      


    
