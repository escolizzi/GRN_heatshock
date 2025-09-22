#!/usr/bin/python3
"""
Plotting the output of HSPAR_SANDRO.py
Usage: 
./plot_HSPR.py -parfile [parfile] -datafile [data_file]
"""

import matplotlib as mpl
try:
    import PyQt6   # Adjust this as needed for your PyQt version compatibility
    mpl.use('QtAgg')  # Ensures that matplotlib uses Qt5 backend if available
except ImportError:
    pass
import matplotlib.pyplot as plt
import sys
import pandas as pd
import numpy as np
import seaborn as sns
from HSPR_parameters import *

par=InitialisePar() #empty initialises par
par=ReadCommandLine(sys.argv, par)   #gives value via command line   

# data_file = sys.argv[1]
# parfile = sys.argv[2]
# print(sys.argv)
# print(len(sys.argv))

if '-data' in sys.argv:
    indexdata = sys.argv.index('-data') + 1
    dataframe = pd.read_csv(sys.argv[indexdata], sep=' ')
else:
    print("Error, give data with format -data path/to/file")

dataframe['totHSP70'] = dataframe['free_HSP70']+ dataframe['C_HSFA1_HSP70']+dataframe['C_HSP70_misfprot']
dataframe['totHSFA1'] = dataframe['HSFA1']+ dataframe['C_HSFA1_HSP70']

other_cols = dataframe.columns[1:10] #includes time
other_cols=np.append( ['totHSP70','totHSFA1'], other_cols)
other_cols = [item for item in other_cols if item not in ['free_HSP70','HSFA1','C_HSFA1_HSP70','C_HSP70_misfprot','folded_prot']]

# Create a new DataFrame with only the columns in 'other_cols'
df2 = dataframe[other_cols].copy()

# Define your target time points
start_time = 600
end_time = 630

# Find the closest times in the "Time" column
start_index = (df2['Time'] - start_time).abs().idxmin()
end_index = (df2['Time'] - end_time).abs().idxmin()

# Add the new column with 0s
df2['HeatShock'] = 0

# Set the values to 1 between the closest indices
df2.loc[start_index:end_index, 'HeatShock'] = 1

df2.to_csv("time_plot.csv")