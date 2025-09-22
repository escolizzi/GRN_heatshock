#!/usr/bin/python3
"""
Plotting the output of HSPAR_SANDRO.py
Usage: 
./plot_HSPR.py -parfile [parfile] -wtfile [wt_file] -deltafile [delta_file]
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

# Check for WT and DeltaA2 files in the command line arguments
if '-wtfile' in sys.argv and '-deltafile' in sys.argv:
    wt_index = sys.argv.index('-wtfile') + 1
    delta_index = sys.argv.index('-deltafile') + 1

    wt_dataframe = pd.read_csv(sys.argv[wt_index], sep=' ')
    delta_dataframe = pd.read_csv(sys.argv[delta_index], sep=' ')
else:
    print("Error, provide both -wtfile and -deltafile arguments with file paths")
    sys.exit(1)

print("WT Columns:", wt_dataframe.columns)
print("DeltaA2 Columns:", delta_dataframe.columns)

iteration_col = 'Iteration'
time_col = "Time"

# Default time plot
print('Hello')
if True:
    # List of target times
    target_times = [400, 630, 650]
    # Initialize a list to store results for all target times
    results = []

    # Loop through each target time and both backgrounds
    for background, dataframe in zip(["wildtype", "DeltaA2"], [wt_dataframe, delta_dataframe]):
        for i, target_time in enumerate(target_times):
            print(f"Processing target time: {target_time} for {background}")
            
            # Find the closest time for each iteration
            def closest_row(group):
                if not group.empty:
                    # Check if 'Time' column exists and has valid values
                    if 'Time' in group.columns and not group['Time'].isna().all():
                        closest_idx = (group['Time'] - target_time).abs().idxmin()
                        return group.loc[closest_idx]
                    else:
                        print(f"No valid 'Time' values in group for Iteration {group['Iteration'].iloc[0]}")
                        return None
                else:
                    print("Empty group encountered.")
                    return None

            closest_rows = dataframe.groupby('Iteration').apply(closest_row)
            
            # Drop groups that returned None
            closest_rows = closest_rows.dropna(how="any")

            # Extract HSP70 transcription rates values for the current target time
            lrr_HSP70_values = closest_rows['rr2']

            # Create a DataFrame for this target time and background
            target_df = pd.DataFrame({
                "Imaging_time": [target_time] * len(lrr_HSP70_values),
                "Background": [background] * len(lrr_HSP70_values),
                "CFP": lrr_HSP70_values.values,
                "Label": list(range(1, len(lrr_HSP70_values) + 1))
            })

            # Append to results
            results.append(target_df)

    # Combine all results into a single DataFrame
    final_dataframe = pd.concat(results, ignore_index=True)

    print(final_dataframe)
    

final_dataframe.to_csv("scatter_plot.csv")