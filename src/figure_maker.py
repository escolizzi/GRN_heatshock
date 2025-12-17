#!/usr/bin/python3
"""
Makes figure
Usage: 
./figure_maker.py -parfile [parfile] -data [data_file]
"""

import matplotlib as mpl
try:
    import PyQt6   # Adjust this as needed for your PyQt version compatibility
    mpl.use('QtAgg')  # Ensures that matplotlib uses Qt5 backend if available
except ImportError:
    try:
        import PyQt5   # Adjust this as needed for your PyQt version compatibility
        mpl.use('QtAgg')  # Ensures that matplotlib uses Qt5 backend if available
    except ImportError:
        pass
    pass
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
import sys
import pandas as pd
import numpy as np
import seaborn as sns
from HSPR_parameters import *

# Find the closest time for each iteration
def closest_row(group):
    if not group.empty:
        # Debug: Check the content of the group
        # print(f"Group for Iteration {group['Iteration'].iloc[0]}:\n{group}")
        # Debug: Check calculation of the absolute difference
        # print(f"Absolute differences for Time:\n{(group['Time'] - target_time).abs()}")
        
        # Check if 'Time' column exists and has valid values
        if 'Time' in group.columns and not group['Time'].isna().all():
            closest_idx = (group['Time'] - target_time).abs().idxmin()
            # print(f"Closest index: {closest_idx}")
            return group.loc[closest_idx]
        else:
            print(f"No valid 'Time' values in group for Iteration {group['Iteration'].iloc[0]}")
            return None
    else:
        print("Empty group encountered.")
        return None

# The figure has two main columns: 
# left column has three timeplots same as totHSP70 etc below, chosen so that they show low, medium, high variability at target times
# the right oclumn has four subcolumns: WT sims, A1 mutant sims, A2 mutant sims, B mutant sims

tags = ['-WT','-A1','-A2','-B']
ddataframe = {}
dpar={}

for tag in tags:
    # get dirname after at position of tag + 1
    if tag in sys.argv:
        indexdata = sys.argv.index(tag) + 1
        dirname = sys.argv[indexdata]
        tag = tag[1:]  # Remove the leading '-'
        
        dpar[tag] = InitialisePar() #empty initialises par
        # extend command line with -parfile dirname + '/parfile.txt'
        this_argv = sys.argv + ['-parfile', dirname + '/HSPR_parameters.txt']
        dpar[tag] = ReadCommandLine(this_argv, dpar[tag])   #gives value via command line 
        ddataframe[tag] = pd.read_csv(dirname + '/HSPR_output_SA0.txt', sep=' ') 
    else:
        print("Warning: tag", tag, "not found in command line arguments. Skipping.")

iteration_col = 'Iteration'
time_col = "Time"

# Let's start by making a figure as specified above
fig = plt.figure(figsize=(16, 4), layout="constrained")

gs_main = fig.add_gridspec(
    nrows=1, ncols=2,
    width_ratios=[1, 2]
)

gs_left  = gs_main[0, 0].subgridspec(3, 1)
gs_right = gs_main[0, 1].subgridspec(1, 4)

# Create axes explicitly
axt = []

ref_left = None # we use this ugly stuff for sharing y axes
ref_right = None

for i in range(3):
    gs_row = gs_left[i].subgridspec(1, 2)

    ax_l = fig.add_subplot(gs_row[0], sharey=ref_left)
    ax_r = fig.add_subplot(gs_row[1], sharey=ref_right, sharex=ax_l)

    if ref_left is None:
        ref_left = ax_l
        ref_right = ax_r

    axt.append((ax_l, ax_r))

daxt = {}
for i, tag in enumerate(tags):
    daxt[tag[1:]] = fig.add_subplot(gs_right[i])

#######################################
###   Left side: timeplots for WT   ###
########################################

legend_labels = {
    'totHSP70': 'HSP70',
    'totHSFA1': 'HSFA1',
    'misfolded_prot': 'misfolded prot.'
}

dataframe = ddataframe['WT']
# dataframe['totM'] = dataframe['misfolded_prot']+ dataframe['C_HSP70_misfprot'] <- we don't care about these, they will get fixed and so are not in the 'bad' pool
dataframe['totHSP70'] = dataframe['free_HSP70']+ dataframe['C_HSFA1_HSP70']+dataframe['C_HSP70_misfprot']
dataframe['totHSFA1'] = dataframe['HSFA1']+ dataframe['C_HSFA1_HSP70']
    
other_cols = dataframe.columns[2:10]
other_cols=np.append( ['totHSP70','totHSFA1'], other_cols)
other_cols = [item for item in other_cols if item not in ['free_HSP70','C_HSFA1_HSP70','C_HSP70_misfprot','folded_prot']]
    
# we are going to plot three iterations herem two with high HSP70 at 650 AUT, one with low
# so let's find two iterations with high HSP70 at 650 AUT
target_time = 650
# let's find max value of all runs at target time
closest_rows = dataframe.groupby(iteration_col).apply(closest_row)
closest_rows = closest_rows.dropna(how="any")
max_HSP70 = closest_rows['totHSP70'].max()
min_HSP70 = closest_rows['totHSP70'].min()

print("Max HSP70 at", target_time, "AUT:", max_HSP70)
print("Min HSP70 at", target_time, "AUT:", min_HSP70)

# define high as > 85% of max, 
# low as within 10% of min,
# and medium as in between 15% and 50% of max
high_HSP70_iters = closest_rows[closest_rows['totHSP70'] > 0.9 * max_HSP70][iteration_col].tolist()
mid_HSP70_iters = closest_rows[(closest_rows['totHSP70'] >= 1.3 * min_HSP70) & (closest_rows['totHSP70'] <= 0.5 * max_HSP70)][iteration_col].tolist()
low_HSP70_iters = closest_rows[closest_rows['totHSP70'] < 1.3 * min_HSP70][iteration_col].tolist()
# print how many of each we have
print("Number of high HSP70 iterations:", len(high_HSP70_iters))
print("Number of mid HSP70 iterations:", len(mid_HSP70_iters))
print("Number of low HSP70 iterations:", len(low_HSP70_iters))

# now pick one random high, one random low and one random medium
import random
chosen_iterations = random.sample(high_HSP70_iters, 1) + random.sample(mid_HSP70_iters, 1) + random.sample(low_HSP70_iters, 1)
print('Chosen iterations for timeplots:', chosen_iterations)
# Subset dataframe and refresh bookkeeping
dataframe = dataframe[dataframe[iteration_col].isin(chosen_iterations)].copy()
par= dpar['WT']
for i, iteration in enumerate(chosen_iterations):
    iteration_data = dataframe[dataframe[iteration_col] == iteration]
        
    # Drop col1 and col2 from the DataFrame
    # iteration_data = iteration_data.drop(['free_HSP70','C_HSFA1_HSP70','C_HSP70_misfprot'], axis=1)
    
    for j, col in enumerate(other_cols):
        if col in ['misfolded_prot','totHSP70']:
            # print(col, '-> 0')
            a = axt[i][0]
        elif col in ['totHSFA1','HSFA2','HSFB']:
            # print(col, '-> 1')
            a = axt[i][1]
        else: 
            continue
        label = legend_labels.get(col, col) # if col in legend_labels else col
        legend_label = legend_labels.get(col, col)
        if legend_label == 'misfolded prot.': label = 'misfolded'
        a.plot(iteration_data[time_col], iteration_data[col], label=label)
        # a.set_title(f"Iteration {iteration}: {col}")
        # a.set_xlabel("Time")
        # a.set_ylabel(col)
        # a.grid()
    for b in axt:
        for a in b:
            a.axvspan(par['hss'], par['hss']+par['hsd'], color='grey', alpha=0.2)#, label=label)
            # a.legend(loc='upper right')
            a.legend(loc='upper left', framealpha=0.8, fancybox=True, labelspacing=0.2, handletextpad=0.4, borderpad=0.3)
            a.set_xlabel('Time [AUT]')
            a.set_ylabel('Nr. proteins')
axt[0][0].set_title('Time course HSP70')
axt[0][1].set_title('Time course others')

target_times = [400, 630, 650]
for tag in ddataframe:
    dataframe = ddataframe[tag]
    dataframe['totHSP70'] = dataframe['free_HSP70']+ dataframe['C_HSFA1_HSP70']+dataframe['C_HSP70_misfprot']
    
    # --- Collect data for each target time ---
    rr_groups = []
    for target_time in target_times:
        print(f"  Processing target time: {target_time}")
        closest_rows = dataframe.groupby(iteration_col).apply(closest_row)
        closest_rows = closest_rows.dropna(how='any')
        vals = np.asarray(closest_rows['totHSP70'].to_numpy(), dtype=float)
        rr_groups.append(vals)

        # --- Figure setup (just one axis) ---
    centers = np.arange(len(rr_groups))
    jitter_width = 0.2
    box_width = 0.4

    for idx, vals in enumerate(rr_groups):
        if vals.size == 0 or np.all(np.isnan(vals)):
            continue

        # jittered darkgrey points
        xj = centers[idx] + np.random.uniform(-0.2 * jitter_width, 0.2 * jitter_width, size=vals.size)
        daxt[tag].scatter(xj, vals, s=2, alpha=0.7, color='darkgrey')

        # boxplots, same styling as your middle panel
        c = 'dimgrey'
        daxt[tag].boxplot(
            [vals], positions=[centers[idx]], widths=box_width,
            showfliers=False, patch_artist=True,
            boxprops=dict(facecolor='none', color=c),
            capprops=dict(color=c),
            whiskerprops=dict(color=c),
            flierprops=dict(color=c, markeredgecolor=c),
            medianprops=dict(color=c)
        )

    # --- Axis styling consistent with original middle panel ---
    daxt[tag].set_xlim(-0.5, len(rr_groups) - 0.5)
    # daxt[tag].set_ylim(0, 75)
    daxt[tag].set_xticks(centers, [str(t) for t in target_times])
    if len(target_times) == 3:
        daxt[tag].set_xticklabels(['Before HS', '0 AUT', '20 AUT'])
    # daxt[tag].set_xlabel('target time [AUT]')
    daxt[tag].set_ylabel('transcr rate HSP70')
    # ax_mid.set_title('HSP70 transcription rate (middle panel only)')
    
    # set title for each subplot as tag
    daxt[tag].set_title(tag)
    
plt.show()

# plot_MMP=False
# if '-plot_MMP' in sys.argv:
#     plot_MMP=True
#     print("Plotting MMP")

# #default time plot
# print('Hello')

# if '-timeplot' in sys.argv:
#     print('Hello1')
#     other_cols = dataframe.columns[2:10]
    
#     # --- Optional: randomly downselect runs to plot ---
#     if '-plot_one_run' in sys.argv:
#         # Plot exactly one random iteration
#         import random
#         # Make sure we can sample from it as a list
#         _iters = sorted(unique_iterations.tolist() if hasattr(unique_iterations, 'tolist') else list(unique_iterations))
#         rand_iteration = random.choice(_iters)
#         print('one random iteration chosen:', rand_iteration)

#         # Subset dataframe and refresh bookkeeping
#         dataframe = dataframe[dataframe[iteration_col] == rand_iteration].copy()
#         unique_iterations = [rand_iteration]
#         num_iterations = 1

#     elif '-plot_five_runs' in sys.argv:
#         # Plot up to five random iterations (without replacement)
#         import random
#         _iters = sorted(unique_iterations.tolist() if hasattr(unique_iterations, 'tolist') else list(unique_iterations))
#         k = min(5, len(_iters))
#         chosen_iterations = random.sample(_iters, k)
#         print(f'{k} random iterations chosen:', chosen_iterations)

#         # Subset dataframe and refresh bookkeeping
#         dataframe = dataframe[dataframe[iteration_col].isin(chosen_iterations)].copy()
#         unique_iterations = chosen_iterations
#         num_iterations = len(unique_iterations)
    
#     fig,ax = plt.subplots(num_iterations,2, constrained_layout=True,sharey='col')

#     # fig, axes = plt.subplots(num_iterations, len(dataframe.columns[2:]), figsize=(15, 5 * num_iterations), sharex=True)

#     # Ensure axes is a 2D array for consistent indexing
#     if num_iterations == 1:
#         ax = [ax]

#     for i, iteration in enumerate(unique_iterations):
#         print("i, iteration:",i, iteration)
#         iteration_data = dataframe[dataframe[iteration_col] == iteration]

#         for j, col in enumerate(other_cols):
#             a = ax[i][0] if (col == 'misfolded_prot' or col == 'folded_prot') else ax[i][1]

#             a.plot(iteration_data[time_col], iteration_data[col], label=f"{col}")
#             a.set_title(f"Iteration {iteration}: {col}")
#             # a.set_xlabel("Time")
#             # a.set_ylabel(col)
#             a.grid()
#     for b in ax:
#         for a in b:
#             a.axvspan(par['hss'], par['hss']+par['hsd'], color='red', alpha=0.2)
#             # a.legend(loc='upper right')
#             a.legend(loc='upper left', bbox_to_anchor=(1, 1))
#             a.set_xlabel('Time')
#             a.set_ylabel('Nr. proteins')
#     plt.suptitle(data_filename)
#     plt.show()
    
# elif '-totHSP70vsrest' in sys.argv:
#     print('Hello2')
#     figsize = None # use default figsize, unless changed below in plot_one_run  
#     legend_labels = {
#         'totHSP70': 'HSP70',
#         'totHSFA1': 'HSFA1',
#         'misfolded_prot': 'misfolded prot.'
#     }
    
#     # dataframe['totM'] = dataframe['misfolded_prot']+ dataframe['C_HSP70_misfprot'] <- we don't care about these, they will get fixed and so are not in the 'bad' pool
#     dataframe['totHSP70'] = dataframe['free_HSP70']+ dataframe['C_HSFA1_HSP70']+dataframe['C_HSP70_misfprot']
#     dataframe['totHSFA1'] = dataframe['HSFA1']+ dataframe['C_HSFA1_HSP70']
    
    
#     other_cols = dataframe.columns[2:10]
#     other_cols=np.append( ['totHSP70','totHSFA1'], other_cols)
#     other_cols = [item for item in other_cols if item not in ['free_HSP70','C_HSFA1_HSP70','C_HSP70_misfprot','folded_prot']]
    
#     # --- Optional: randomly downselect runs to plot ---
#     if '-plot_one_run' in sys.argv:
#         # Plot exactly one random iteration
#         import random
#         # Make sure we can sample from it as a list
#         _iters = sorted(unique_iterations.tolist() if hasattr(unique_iterations, 'tolist') else list(unique_iterations))
#         rand_iteration = random.choice(_iters)
#         print('one random iteration chosen:', rand_iteration)

#         # Subset dataframe and refresh bookkeeping
#         dataframe = dataframe[dataframe[iteration_col] == rand_iteration].copy()
#         unique_iterations = [rand_iteration]
#         num_iterations = 1
#         # Change figure size (width, height) in inches
#         figsize = (9, 3)
    
#     elif '-plot_five_runs' in sys.argv:
#         # Plot up to five random iterations (without replacement)
#         import random
#         _iters = sorted(unique_iterations.tolist() if hasattr(unique_iterations, 'tolist') else list(unique_iterations))
#         k = min(5, len(_iters))
#         chosen_iterations = random.sample(_iters, k)
#         print(f'{k} random iterations chosen:', chosen_iterations)

#         # Subset dataframe and refresh bookkeeping
#         dataframe = dataframe[dataframe[iteration_col].isin(chosen_iterations)].copy()
#         unique_iterations = chosen_iterations
#         num_iterations = len(unique_iterations)
    
#     # tot HSP70 on the left - might work together with fold and misfold pr, 
#     # other proteins with the right (useful because of smaller amount)
#     fig,ax = plt.subplots(num_iterations,2, figsize=figsize, constrained_layout=True,sharey='col') #has to stay here because we set num_iterations dynamically
    
#     # Ensure axes is a 2D array for consistent indexing
#     if num_iterations == 1:
#         ax = [ax]
    
#     for i, iteration in enumerate(unique_iterations):
#         print("i, iteration:",i, iteration)
#         iteration_data = dataframe[dataframe[iteration_col] == iteration]
        
#         # Drop col1 and col2 from the DataFrame
#         # iteration_data = iteration_data.drop(['free_HSP70','C_HSFA1_HSP70','C_HSP70_misfprot'], axis=1)
        
#         for j, col in enumerate(other_cols):
#             if col in ['misfolded_prot','totHSP70']:
#                 print(col, '-> 0')
#                 a = ax[i][0]
#             elif col in ['totHSFA1','HSFA2','HSFB']:
#                 print(col, '-> 1')
#                 a = ax[i][1]
#             else: 
#                 continue
#             label = legend_labels.get(col, col) # if col in legend_labels else col
#             legend_label = legend_labels.get(col, col)
#             a.plot(iteration_data[time_col], iteration_data[col], label=label)
#             # a.set_title(f"Iteration {iteration}: {col}")
#             # a.set_xlabel("Time")
#             # a.set_ylabel(col)
#             # a.grid()

#     for b in ax:
#         for a in b:
#             a.axvspan(par['hss'], par['hss']+par['hsd'], color='grey', alpha=0.2, label='heat shock')
#             print(par['hsd'])
#             # a.legend(loc='upper right')
#             a.legend(loc='upper left', framealpha=0.8, fancybox=True)
#             a.set_xlabel('Time [AUT]')
#             a.set_ylabel('Nr. proteins')
#     # plt.suptitle(data_filename)
#     # plt.tight_layout() - already done with constrained_layout=True
#     # plt.savefig("results_for_Ritu/timeplot.svg")
#     # save figure using file name 
#     save_plot = ('-save_plot' in sys.argv)  # <-- flag
#     if save_plot:
#         savefigename = data_filename.replace('/HSPR_output_SA0.txt','_totHSP70vsrest.svg')
#         plt.savefig("results_for_Ritu/" + savefigename)
#     plt.show()
    
# elif '-forJames' in sys.argv:
#     print('Hello2')
#     figsize = None # use default figsize, unless changed below in plot_one_run  
#     legend_labels = {
#         'totHSP70': 'HSP70',
#         'totHSFA1': 'HSFA1',
#         'misfolded_prot': 'misfolded prot.'
#     }
    
#     # dataframe['totM'] = dataframe['misfolded_prot']+ dataframe['C_HSP70_misfprot'] <- we don't care about these, they will get fixed and so are not in the 'bad' pool
#     dataframe['totHSP70'] = dataframe['free_HSP70']+ dataframe['C_HSFA1_HSP70']+dataframe['C_HSP70_misfprot']
#     dataframe['totHSFA1'] = dataframe['HSFA1']+ dataframe['C_HSFA1_HSP70']
    
    
#     other_cols = dataframe.columns[2:10]
#     other_cols=np.append( ['totHSP70','totHSFA1'], other_cols)
#     other_cols = [item for item in other_cols if item not in ['free_HSP70','C_HSFA1_HSP70','C_HSP70_misfprot','folded_prot']]
#     # Plot exactly two random iterations
#     import random
#     # Make sure we can sample from it as a list
#     _iters = sorted(unique_iterations.tolist() if hasattr(unique_iterations, 'tolist') else list(unique_iterations))
#     k = min(2, len(_iters))
#     chosen_iterations = random.sample(_iters, k)
#     print(f'{k} random iterations chosen:', chosen_iterations)

#     # Subset dataframe and refresh bookkeeping
#     dataframe = dataframe[dataframe[iteration_col].isin(chosen_iterations)].copy()
#     unique_iterations = chosen_iterations
#     num_iterations = len(unique_iterations)
#     # Change figure size (width, height) in inches
#     figsize = (12, 6)
    
#     # tot HSP70 on the left - might work together with fold and misfold pr, 
#     # other proteins with the right (useful because of smaller amount)
#     fig,ax = plt.subplots(num_iterations,2, figsize=figsize, sharey='row') #has to stay here because we set num_iterations dynamically
#     fig.subplots_adjust(hspace=0)

#     # Ensure axes is a 2D array for consistent indexing
#     if num_iterations == 1:
#         ax = [ax]
    
#     for i, iteration in enumerate(unique_iterations):
#         print("i, iteration:",i, iteration)
#         iteration_data = dataframe[dataframe[iteration_col] == iteration]
        
#         # Drop col1 and col2 from the DataFrame
#         # iteration_data = iteration_data.drop(['free_HSP70','C_HSFA1_HSP70','C_HSP70_misfprot'], axis=1)
        
#         for j, col in enumerate(other_cols):
#             if col in ['totHSP70']:
#                 print(col, '-> 0')
#                 a = ax[0][i]
#             elif col in ['totHSFA1','HSFA2','HSFB']:
#                 print(col, '-> 1')
#                 a = ax[1][i]
#             else: 
#                 continue
#             label = legend_labels.get(col, col) # if col in legend_labels else col
#             legend_label = legend_labels.get(col, col)
            
#             t = iteration_data[time_col]
#             y = iteration_data[col]
#             mask = t >= 200 # nicely zoom in on the interesting part
#             a.plot(t[mask], y[mask], label=label)
    
    
    
#     for b in ax:
#         for a in b:
#             a.axvspan(par['hss'], par['hss']+par['hsd'], color='salmon', alpha=0.2, label='heat shock')
#             print(par['hsd'])
#             # a.legend(loc='upper right')
#             a.legend(loc='upper left', framealpha=0.8, fancybox=True)
#             a.set_xlabel('Time [AUT]')
#             a.set_ylabel('Nr. proteins')
#             a.tick_params(labelleft=True)
            
#             ticks = a.get_xticks()
#             new_labels = [f"{t - par['hss']:.0f}" for t in ticks]
#             a.set_xticks(ticks)
#             a.set_xticklabels(new_labels)
#             a.set_xlabel("Time relative to heat shock [AUT]")
            
#     # plt.suptitle(data_filename)
#     # plt.tight_layout() - already done with constrained_layout=True
#     # plt.savefig("results_for_Ritu/timeplot.svg")
#     # save figure using file name 
#     # save_plot = ('-save_plot' in sys.argv)  # <-- flag
#     # if save_plot:
#     #     savefigename = data_filename.replace('/HSPR_output_SA0.txt','_totHSP70vsrest.svg')
#     #     plt.savefig("results_for_Ritu/" + savefigename)
    
#     # bit of a hack to set xlim after setting xticks
#     for b in ax:
#         for a in b:
#             a.set_xlim([180, 1020])
#     plt.show()

# elif '-hist' in sys.argv:
#     # List of target times
#     target_times = [400, 630, 650,700, 800]
#     dataframe['totHSP70'] = dataframe['free_HSP70']+ dataframe['C_HSFA1_HSP70']+dataframe['C_HSP70_misfprot']
#     # Create subplots
#     num_plots = len(target_times)
#     fig, axes = plt.subplots(num_plots, 2, figsize=(8, 6 * num_plots), sharex='col')

#     # Ensure axes is always iterable
#     if num_plots == 1:
#         axes = [axes]

#     # sys.exit(1)
#     # Loop through each target time
#     for i,target_time in enumerate(target_times):
#         print(f"Processing target time: {target_time}")
        
#         closest_rows = dataframe.groupby('Iteration').apply(closest_row)
        
#         # Drop groups that returned None
#         closest_rows = closest_rows.dropna(how="any")

#         # Extract totHSP70 values for the current target time
#         totHSP70_values = closest_rows['totHSP70']
#         lrr_HSP70_values = closest_rows['rr2']
        
#         # # Find the closest time for each iteration
#         # closest_rows = dataframe.groupby('Iteration').apply(
#         #     lambda group: group.iloc[(group['Time'] - target_time).abs().idxmin()]
#         # )
#         # closest_rows = closest_rows.reset_index(drop=True)  # Reset index

#         # # Extract feature2 values for the current target time
#         # totHSP70_values = closest_rows['totHSP70']

#         # Plot the histogram for the current target time
#         # plt.figure(figsize=(8, 6))
#         axes[i][0].hist(totHSP70_values, bins=20, alpha=0.7, color='blue', edgecolor='black')
        
#         axes[i][0].set_ylabel('Frequency')
#         axes[i][0].set_title(f'HSP70 Time: {target_time}')
#         axes[i][1].hist(lrr_HSP70_values, bins=20, alpha=0.7, color='blue', edgecolor='black')
#         axes[i][1].set_ylabel('Frequency')
#         axes[i][1].set_title(f'Transcr rate HSP70 Time {target_time}')
        
#         # plt.grid()
#     axes[-1][0].set_xlabel('totHSP70 Values')
#     axes[-1][1].set_xlabel('transcr rate HSP70')
#     plt.suptitle(data_filename)
#     plt.tight_layout()
#     plt.show()
    
# elif '-jitter' in sys.argv:
#     # List of target times
#     target_times = [400, 630, 650,700, 800]
#     dataframe['totHSP70'] = dataframe['free_HSP70']+ dataframe['C_HSFA1_HSP70']+dataframe['C_HSP70_misfprot']
#     # dataframe['totHSFA1'] = dataframe['HSFA1']+ dataframe['C_HSFA1_HSP70'] Not needed here
#     # Create subplots
#     num_plots = len(target_times)
#     fig, axes = plt.subplots(num_plots, 2, figsize=(8, 6 * num_plots), sharex='col')

#     # Ensure axes is always iterable
#     if num_plots == 1:
#         axes = [axes]

#     # sys.exit(1)
#     # Loop through each target time
#     for i,target_time in enumerate(target_times):
#         print(f"Processing target time: {target_time}")

#         closest_rows = dataframe.groupby('Iteration').apply(closest_row)
        
#         # Drop groups that returned None
#         closest_rows = closest_rows.dropna(how="any")

#         # Extract totHSP70 values for the current target time
#         totHSP70_values = closest_rows['totHSP70']
#         lrr_HSP70_values = closest_rows['rr2']
        
#         # # Find the closest time for each iteration
#         # closest_rows = dataframe.groupby('Iteration').apply(
#         #     lambda group: group.iloc[(group['Time'] - target_time).abs().idxmin()]
#         # )
#         # closest_rows = closest_rows.reset_index(drop=True)  # Reset index

#         # # Extract feature2 values for the current target time
#         # totHSP70_values = closest_rows['totHSP70']

#         # Plot the histogram for the current target time
#         # plt.figure(figsize=(8, 6))
#         # axes[i][0].hist(totHSP70_values, bins=20, alpha=0.7, color='blue', edgecolor='black')
#         sns.stripplot(data=totHSP70_values, jitter=.2 ,ax=axes[i][0],orient='h', alpha=0.7, color='black')
#         PROPS = {
#             'boxprops':{'facecolor':'none', 'edgecolor':'darkgray'},
#             'medianprops':{'color':'darkgray'},
#             'whiskerprops':{'color':'darkgray'},
#             'capprops':{'color':'darkgray'}
#         }

#         b = sns.boxplot(data=totHSP70_values,ax=axes[i][0],orient='h',showfliers=False,**PROPS)
        
        
#         # REACTION RATES
#         sns.stripplot(data=lrr_HSP70_values, jitter=.2 ,ax=axes[i][1],orient='h', alpha=0.7, color='black')
#         PROPS = {
#             'boxprops':{'facecolor':'none', 'edgecolor':'black'},
#             'medianprops':{'color':'black'},
#             'whiskerprops':{'color':'black'},
#             'capprops':{'color':'black'}
#         }

#         b = sns.boxplot(data=lrr_HSP70_values,ax=axes[i][1],orient='h',showfliers=False,**PROPS)
        
#         # axes[i][1].hist(lrr_HSP70_values, bins=20, alpha=0.7, color='blue', edgecolor='black')
#         axes[i][1].set_ylabel('Frequency')
#         axes[i][1].set_title(f'Transcr rate HSP70 Time {target_time}')
        
#         # plt.grid()
#     axes[-1][0].set_xlabel('totHSP70 Values')
#     axes[-1][1].set_xlabel('transcr rate HSP70')
#     plt.suptitle(data_filename)
#     plt.tight_layout()
#     plt.show()
# elif '-rainplot' in sys.argv:
#     save_plot = ('-save_plot' in sys.argv) or ('-saveplot' in sys.argv)
#     save_middle_only = ('-save_middle_only' in sys.argv)

#     # ============================
#     # === middle-only version ===
#     # ============================
#     if save_middle_only:
#         target_times = [400, 630, 650]
#         print("Generating middle-only rainplot (same layout/colors, no violins).")

#         # --- Collect data for each target time ---
#         rr_groups = []
#         for target_time in target_times:
#             print(f"  Processing target time: {target_time}")
#             closest_rows = dataframe.groupby(iteration_col).apply(closest_row)
#             closest_rows = closest_rows.dropna(how='any')
#             vals = np.asarray(closest_rows['rr2'].to_numpy(), dtype=float)
#             rr_groups.append(vals)

#         # --- Figure setup (just one axis) ---
#         fig, ax_mid = plt.subplots(1, 1, figsize=(4, 6))
#         centers = np.arange(len(rr_groups))
#         jitter_width = 0.2
#         box_width = 0.4

#         for idx, vals in enumerate(rr_groups):
#             if vals.size == 0 or np.all(np.isnan(vals)):
#                 continue

#             # jittered darkgrey points
#             xj = centers[idx] + np.random.uniform(-0.2 * jitter_width, 0.2 * jitter_width, size=vals.size)
#             ax_mid.scatter(xj, vals, s=2, alpha=0.7, color='darkgrey')

#             # boxplots, same styling as your middle panel
#             c = 'dimgrey'
#             ax_mid.boxplot(
#                 [vals], positions=[centers[idx]], widths=box_width,
#                 showfliers=False, patch_artist=True,
#                 boxprops=dict(facecolor='none', color=c),
#                 capprops=dict(color=c),
#                 whiskerprops=dict(color=c),
#                 flierprops=dict(color=c, markeredgecolor=c),
#                 medianprops=dict(color=c)
#             )

#         # --- Axis styling consistent with original middle panel ---
#         ax_mid.set_xlim(-0.5, len(rr_groups) - 0.5)
#         ax_mid.set_ylim(0, 75)
#         ax_mid.set_xticks(centers, [str(t) for t in target_times])
#         if len(target_times) == 3:
#             ax_mid.set_xticklabels(['Before HS', '0 AUT after HS', '20 AUT after HS'])
#         # ax_mid.set_xlabel('target time [AUT]')
#         ax_mid.set_ylabel('transcr rate HSP70')
#         # ax_mid.set_title('HSP70 transcription rate (middle panel only)')
#         plt.tight_layout()

#         # --- Save or show ---
#         if save_plot:
#             outdir = "results_for_Ritu/"
#             os.makedirs(outdir, exist_ok=True)
#             savefilename = data_filename.replace('/HSPR_output_SA0.txt', '_rainplot_mid.svg')
#             fig.savefig(outdir + savefilename, bbox_inches='tight')
#             print(f"Saved middle-only rainplot to {outdir + savefilename}")
#         else:
#             plt.show()

#         sys.exit(0)

#     # --- full 3-panel path (unchanged from your version, but without the middle-only replot) ---
#     # target_times = [200, 300, 400, 500, 600, 610, 630, 650, 700, 800, 900, 1000]
#     target_times = [400, 630, 650, 700, 800]
#     # target_times = [400, 650]

#     # from the list of target times, find the minimum time difference, we'll use it to scale scatter and half violins
#     min_deltat = min([abs(x - y) for x, y in zip(target_times[1:], target_times[:-1])])
#     dataframe['totHSP70'] = dataframe['free_HSP70'] + dataframe['C_HSFA1_HSP70'] + dataframe['C_HSP70_misfprot']

#     # --- 3 panels (values, rates, CV) ---
#     num_plots = 1
#     fig, axes = plt.subplots(num_plots, 3, figsize=(12, 6 * num_plots), sharey='col')
#     if num_plots == 1:
#         axes = [axes]

#     cv_totHSP70_by_time = []
    
#     # save data for Ritu
#     export_rows = []
    
#     # Loop over target times
#     for i, target_time in enumerate(target_times):
#         print(f"Processing target time: {target_time}")
#         closest_rows = dataframe.groupby[iteration_col].apply(closet_row) if False else dataframe.groupby(iteration_col).apply(closest_row)
#         closest_rows = closest_rows.dropna(how='any')

#         totHSP70_values = closest_rows['totHSP70'].to_numpy()
        
#         # collect per-iteration totHSP70 for CSV
#         export_chunk = pd.DataFrame({
#             'iteration': closest_rows[iteration_col].to_numpy(),
#             'target_time': target_time,
#             'totHSP70': totHSP70_values,
#         })
#         export_rows.append(export_chunk)
        
        
        
#         lrr_HSP70_values = closest_rows['rr2'].to_numpy()

#         # --- compute CV for totHSP70 (for right panel) ---
#         mean_val = np.nanmean(totHSP70_values)
#         std_val  = np.nanstd(totHSP70_values, ddof=1) if np.size(totHSP70_values) > 1 else 0.0
#         cv_val   = (std_val / mean_val) if (mean_val not in (0, np.nan)) else np.nan
#         cv_totHSP70_by_time.append(cv_val)

#         # --- left panel: totHSP70 rain/half-violin ---
#         main_position = i
#         min_deltat_local = 0.45 if plot_MMP else 1.0
#         offset = 0.45 * min_deltat_local if plot_MMP else 0.0
#         pos_forscatter = main_position + 0.2 * min_deltat_local - offset
#         pos_violinplot = main_position - 0.05 * min_deltat_local - offset

#         totHSP70_values_jitter = [pos_forscatter + np.random.uniform(-0.2 * min_deltat_local, 0.2 * min_deltat_local)
#                                   for _ in totHSP70_values]
#         axes[0][0].scatter(totHSP70_values_jitter, totHSP70_values, s=2, alpha=0.7, color='darkgrey')
#         c = 'dimgrey'
#         axes[0][0].boxplot(
#             totHSP70_values,
#             positions=[pos_forscatter],
#             widths=0.4 * min_deltat_local,
#             showfliers=False,
#             patch_artist=True,
#             boxprops=dict(facecolor='none', color=c),
#             capprops=dict(color=c),
#             whiskerprops=dict(color=c),
#             flierprops=dict(color=c, markeredgecolor=c),
#             medianprops=dict(color=c)
#         )
#         v1 = axes[0][0].violinplot(totHSP70_values, positions=[pos_violinplot], widths=0.4,
#                                    showmeans=False, showextrema=False, showmedians=False)
#         for b in v1['bodies']:
#             m = np.mean(b.get_paths()[0].vertices[:, 0])
#             b.get_paths()[0].vertices[:, 0] = np.clip(b.get_paths()[0].vertices[:, 0], -np.inf, m)
#             b.set_color('darkred')
#             b.set_edgecolor('0.4')

#         if plot_Major := False:  # keep your original block; placeholder to avoid accidental exec here
#             pass
#         else:
#             if plot_MMP:
#                 pos_forscatter_M = main_position + 0.2 * min_deltat_local + offset
#                 pos_violinplot_M = main_position - 0.05 * min_deltat_local + offset
#                 totM_values = closest_rows['misfolded_prot'].to_numpy()
#                 totM_values_jitter = [pos_forscatter_M + (np.random.rand() - .5) * 2 * 0.2 * min_deltat_local
#                                       for _ in totM_values]
#                 axes[0][0].scatter(totM_values_jitter, totM_values, s=2, alpha=0.7, color='#ffbb70')
#                 c = '#ffb000'
#                 axes[0][0].boxplot([totM_values], positions=[pos_forscatter_M], widths=0.4 * min_deltat_local,
#                                    showfliers=False, patch_artist=True,
#                                    boxprops=dict(facecolor='none', edgecolor=c),
#                                    medianprops=dict(color=c),
#                                    whiskerprops=dict(color=c),
#                                    flierprops=dict(color=c, markeredgecolor=c),
#                                    capprops=dict(color=c))

#         # --- middle panel: reaction rates (with violin as you had) ---
#         min_deltat_local = 1.0; offset = 0.0
#         pos_forscatter = main_position + 0.2 * min_deltat_local - offset
#         pos_violinplot = main_multiplier if False else (main_position - 0.05 * min_datalt_local if False else main_position - 0.05 * min_deltat_local)

#         rr_j = [pos_forscatter + (np.random.rand() - .5) * 2 * 0.2 * min_deltat_local for _ in lrr_HSP70_values]
#         axes[0][1].scatter(rr_j, lrr_HSP70_values, s=2, alpha=0.7, color='darkgrey')
#         c='dimgrey'
#         axes[0][1].boxplot([lrr_HSP70_values], positions=[pos_forscatter], widths=0.4 * min_deltat_local,
#                            showfliers=False, patch_artist=True,
#                            boxprops=dict(facecolor='none', edgecolor=c),
#                            medianprops=dict(color=c),
#                            whiskerprops=dict(color=c),
#                             flierprops=dict(color=c, markeredgecolor=c),
#                             capprops=dict(color=c))
#         v1 = axes[0][1].violinplot(lrr_HSP70_values, positions=[pos_forscatter - 0.25], widths=0.4,
#                                    showmeans=False, showextrema=False, showmedians=False)
#         for b in v1['bodies']:
#             m = np.mean(b.get_paths()[0].vertices[:, 0])
#             b.get_paths()[0].vertices[:, 0] = np.clip(b.get_paths()[0].vertices[:, 0], -np.inf, m)
#             b.set_color('darkred'); b.set_edgecolor('0.4')

#     # --- right panel: CV vs time (totHSP70) ---
#     x_positions = list(range(len(target_times)))
#     axes[0][2].plot(x_positions, cv_totHSP70_by_time, marker='o')
#     axes[0][2].set_ylabel('CV of HSP70 total (std/mean)')
#     axes[0][2].set_title('Inter-iteration CV at each time')
#     axes[0][2].set_ylim(0.1, 0.7)
    
#     # print time and corresponding cv values, with only three decimal places
#     # time should be t - par['hss']+par['hsd'] to get time after heat shock
#     # add a header to print statement
#     print("Time before beginning of / after the end of HS [AUT] - CV of totHSP70")
#     for t, cv in zip([t - par['hss'] - par['hsd'] for t in target_times], cv_totHSP70_by_time):
#         print(f"Time: {t}, CV: {cv:.3f}")
    
#     for k in range(3):
#         axes[0][k].set_xticks(range(len(target_times)), [str(t) for t in target_times])
#         axes[0][k].set_xlabel('target time [AUT]')
#     axes[0][0].set_ylabel('totHSP70')
#     axes[0][1].set_ylabel('transcr rate HSP70')

#     plt.suptitle(data_filename)
#     plt.tight_layout()
    
#     outdir = "results_for_Ritu/"
#     os.makedirs(outdir, exist_ok=True)
#     export_df = pd.concat(export_rows, ignore_index=True)
#     csv_filename = data_filename.replace(
#         '/HSPR_output_SA0.txt',
#         '_totHSP70_at_target_times.csv'
#     )
#     export_path = os.path.join(outdir, csv_filename)
#     export_df.to_csv(export_path, index=False)
#     print(f"Saved totHSP70 values to {export_path}")
    
#     if save_plot:
#         outdir = "results_for_Ritu/"
#         os.makedirs(outdir, exist_ok=True)
#         savefilename = data_filename.replace('/HSPR_output_SA0.txt', '_rainplot.svg')
#         fig.savefig(outdir + savefilename, bbox_inches='tight')
#         print(f"Saved rainplot to {outdir + savefilename}")
#     else:
#         plt.show()

#     sys.exit(0)

# elif '-beforeafter' in sys.argv:
#     save_plot = ('-save_plot' in sys.argv) or ('-saveplot' in sys.argv)

#     # ============================
#     # === HSFA2 before vs HSP70 after HS ===
#     # ============================

#     # HS starts at 600 AUT:
#     time_hs = 600

#     # Times you care about (first is "before", others are "after")
#     target_times = [600, 630]

#     # totHSP70 = free + bound + misfold complexes
#     dataframe['totHSP70'] = (
#         dataframe['free_HSP70']
#         + dataframe['C_HSFA1_HSP70']
#         + dataframe['C_HSP70_misfprot']
#     )

#     # ----------------------------------------
#     # 1) Get HSFA2 per iteration at t = 600
#     # ----------------------------------------
#     print("Getting HSFA2 at time 600 (before HS) per iteration")
#     target_time = time_hs  # used inside closest_row
#     before_rows = dataframe.groupby(iteration_col).apply(closest_row)
#     before_rows = before_rows.dropna(how='any')

#     # HSFA2 before HS, indexed by iteration
#     hsfa2_before = before_rows['HSFA2']

#     # ----------------------------------------
#     # 2) For each time > 600, get totHSP70 per iteration
#     # ----------------------------------------
#     times_after = [t for t in target_times if t > time_hs]
#     num_plots = len(times_after)

#     fig, axes = plt.subplots(1, num_plots, figsize=(6 * num_plots, 6), sharey=False)
#     if num_plots == 1:
#         axes = [axes]

#     for ax, t_after in zip(axes, times_after):
#         print(f"Processing totHSP70 at time {t_after}")

#         target_time = t_after  # used inside closest_row
#         after_rows = dataframe.groupby(iteration_col).apply(closest_row)
#         after_rows = after_rows.dropna(how='any')

#         totHSP70_after = after_rows['totHSP70']

#         # Align by iteration: make sure we only compare iterations present in both
#         common_iters = hsfa2_before.index.intersection(totHSP70_after.index)
#         x_vals = hsfa2_before.loc[common_iters]
#         y_vals = totHSP70_after.loc[common_iters]

#         ax.scatter(x_vals, y_vals, s=5, alpha=0.7)
#         ax.set_xlabel('HSFA2 before HS (t = 600 AUT)')
#         ax.set_ylabel('totHSP70 after HS')
#         ax.set_title(f'totHSP70 at t = {t_after} vs HSFA2 at 600')

#         # optional: add identity line or correlation fit
#         # if len(x_vals) > 1:
#         #     m, b = np.polyfit(x_vals, y_vals, 1)
#         #     x_fit = np.linspace(x_vals.min(), x_vals.max(), 100)
#         #     y_fit = m * x_fit + b
#         #     ax.plot(x_fit, y_fit, linestyle='--')

#     plt.suptitle(data_filename)
#     plt.tight_layout()

#     if save_plot:
#         outdir = "results_for_Ritu/"
#         os.makedirs(outdir, exist_ok=True)
#         savefilename = data_filename.replace(
#             '/HSPR_output_SA0.txt',
#             '_beforeafter_HSFA2vsHSP70.svg'
#         )
#         fig.savefig(os.path.join(outdir, savefilename), bbox_inches='tight')
#         print(f"Saved before-after plot to {os.path.join(outdir, savefilename)}")
#     else:
#         plt.show()

#     sys.exit(0)

# elif '-subsample' in sys.argv:
#     # the idea here is to partition the data into n groups, and then make histograms like above to compare randomly chosen groups
#     #Choose one time point
#     # target_times = [400, 630, 650,700, 800]
    
#     how_many_subsamples = 5
    
#     target_time = 630
#     dataframe['totHSP70'] = dataframe['free_HSP70']+ dataframe['C_HSFA1_HSP70']+dataframe['C_HSP70_misfprot']
#     # Create subplots
#     num_plots = 1 #len(target_times)
#     fig, axes = plt.subplots(num_plots, 2, figsize=(8, 6 * num_plots), sharex='col')

#     # Ensure axes is always iterable
#     if num_plots == 1:
#         axes = [axes]
    
#     closest_rows = dataframe.groupby('Iteration').apply(closest_row)
    
#     # Drop groups that returned None
#     closest_rows = closest_rows.dropna(how="any")

#     # Extract totHSP70 values for the current target time
#     totHSP70_values = closest_rows['totHSP70'].to_numpy()
#     lrr_HSP70_values = closest_rows['rr2'].to_numpy()
#     import random
#     random.shuffle(totHSP70_values)
#     random.shuffle(lrr_HSP70_values)
    
#     #First for HSP70
#     l_subsampled = [totHSP70_values[i::how_many_subsamples] for i in range(how_many_subsamples)]
#     for i,sample in enumerate(l_subsampled):
#         axes[0][0].scatter( [i + random.uniform(-0.25,0.25) for _ in range(len(sample))],sample, s=4, alpha=0.7)
#     axes[0][0].boxplot(l_subsampled, positions=[i for i in range(how_many_subsamples)], showfliers=False)
    
#     # Now for reaction rates
#     l_subsampled_rr = [lrr_HSP70_values[i::how_many_subsamples] for i in range(how_many_subsamples)]
#     for i,sample in enumerate(l_subsampled_rr):
#         axes[0][1].scatter( [i + random.uniform(-0.25,0.25) for _ in range(len(sample))],sample, s=4, alpha=0.7)
#     axes[0][1].boxplot(l_subsampled_rr, positions=[i for i in range(how_many_subsamples)], showfliers=False)
    
    
#     # plt.grid()
#     axes[0][0].set_ylabel('totHSP70 Values')
#     axes[0][1].set_ylabel('transcr rate HSP70')
#     axes[0][0].set_xlabel('subsampled groups')
#     axes[0][1].set_xlabel('subsampled groups')
#     plt.suptitle(data_filename)
#     plt.tight_layout()
#     plt.show()
# else:
#     print("Specify what kind of plot you want")
#     print("Available options for now: -timeplot -hist -rainplot -totHSP70vsrest -plot_one_run [only works with timeplot and totHSP70vsrest]")
#     sys.exit(1)
