#!/usr/bin/python3
"""
Makes figure

Usage: 
./figure_maker.py -WT [path/to/WT/sims] -A1 [path/to/A1/sims] -A2 [path/to/A2/sims] -B [path/to/B/sims]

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
fig = plt.figure(figsize=(18, 5), layout="constrained")
fig.suptitle(sys.argv[sys.argv.index('-WT') + 1])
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

# THIS BELOW WORKS, makes a single box plot per group, i.e. without split axes
ref_ax = None
daxt = {}
for i, tag in enumerate(tags):
    ax = fig.add_subplot(gs_right[i], sharey=ref_ax)
    if ref_ax is None:
        ref_ax = ax
    daxt[tag[1:]] = ax

# # Makes split axes
# ref_top = None
# ref_bot = None
# daxt = {}

# y_high_max = 1500
# y_high_min = 250 
# y_low_max=150
# y_low_min=0

# for i, tag in enumerate(tags):
#     # split each right-column cell vertically
#     gs_cell = gs_right[i].subgridspec(2, 1, height_ratios=[1, 0.7])

#     ax_top = fig.add_subplot(gs_cell[0], sharey=ref_top)
#     ax_bot = fig.add_subplot(gs_cell[1], sharey=ref_bot, sharex=ax_top)
        
#     if ref_top is None:
#         ref_top = ax_top
#         ref_bot = ax_bot

#     # set your y-limits here
#     ax_top.set_ylim(y_high_min, y_high_max)
#     ax_bot.set_ylim(y_low_min, y_low_max)
    
#     # cosmetics
#     ax_top.spines.bottom.set_visible(False)
#     ax_bot.spines.top.set_visible(False)
#     ax_top.tick_params(labelbottom=False)
    
    
#     # break marks
#     d = 0.015
#     kwargs = dict(transform=ax_top.transAxes, color='k', clip_on=False)
#     ax_top.plot((-d, +d), (-d, +d), **kwargs)
#     ax_top.plot((1 - d, 1 + d), (-d, +d), **kwargs)

#     kwargs.update(transform=ax_bot.transAxes)
#     ax_bot.plot((-d, +d), (1 - d, 1 + d), **kwargs)
#     ax_bot.plot((1 - d, 1 + d), (1 - d, 1 + d), **kwargs)

#     daxt[tag[1:]] = (ax_top, ax_bot)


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
mid_HSP70_iters = closest_rows[(closest_rows['totHSP70'] >= 5.0 * min_HSP70) & (closest_rows['totHSP70'] <= 0.5 * max_HSP70)][iteration_col].tolist()
low_HSP70_iters = closest_rows[closest_rows['totHSP70'] < 5.0 * min_HSP70][iteration_col].tolist()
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

################################
###   Right side: boxplots   ###
################################

target_times = [400, 630, 650]
for tag in ddataframe:
    dataframe = ddataframe[tag]
    dataframe['totHSP70'] = dataframe['free_HSP70']+ dataframe['C_HSFA1_HSP70']+dataframe['C_HSP70_misfprot']
    
    ax =daxt[tag] # THIS IS FOR SINGLE AXES IN BOXPLOT
    
    if True:
    # for ax in daxt[tag]:
        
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
            ax.scatter(xj, vals, s=2, alpha=0.7, color='darkgrey')

            # boxplots, same styling as your middle panel
            c = 'dimgrey'
            ax.boxplot(
                [vals], positions=[centers[idx]], widths=box_width,
                showfliers=False, patch_artist=True,
                boxprops=dict(facecolor='none', color=c),
                capprops=dict(color=c),
                whiskerprops=dict(color=c),
                flierprops=dict(color=c, markeredgecolor=c),
                medianprops=dict(color=c)
            )
            

        # --- Axis styling consistent with original middle panel ---
        ax.set_xlim(-0.5, len(rr_groups) - 0.5)
        # ax.set_ylim(0, 75)
        ax.set_xticks(centers, [str(t) for t in target_times])
        if len(target_times) == 3:
            ax.set_xticklabels(['Before HS', '0 AUT', '20 AUT'])
        # ax.set_xlabel('target time [AUT]')
        ax.set_ylabel('HSP70')
        # ax_mid.set_title('HSP70 transcription rate (middle panel only)')
    
    # set title for each subplot as tag
    # daxt[tag][0].set_title(tag) # for split axes
    daxt[tag].set_title(tag)
    
plt.savefig("HSP70_boxplots_and_timeplots.svg")
plt.show()

