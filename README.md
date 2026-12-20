This repo contains figure data and model for the preprint: Goswami et al., 2026, Regulatory architecture tunes gene expression noise in the plant heat shock response. Link: https://www.biorxiv.org/content/10.64898/2026.10.22.760979v1  
1. For data, see directory Microscopy_data_and_code
2. The code to simulate and plot the model of stochastic GRN dynamics of plants heat shock response, which is part of the same manuscript.

To run the code, open a terminal and run:
./src/HSPR_SANDRO.py -parfile HSPR_highHSP70leak_higherA1activationHSP70.par -despath HSPR_hHSP70leak_hA1actHSP_250reps -nr_processes 15 -numberofiteration 250

where ./src/HSPR_SANDRO.py is the python script 
-parfile points to the location of a parfile
-despath is the destination folder in which data and parameters are saved
-nr_processes is how many cores you want to use (one core per run)
-numberofiteration is how repeates you want - useful for statistics :)

One your code has run, you get data that you can plot with:
./src/plot_HSPR.py -rainplot -data HSPR_hHSP70leak_hA1actHSP_250reps/HSPR_output_SA0.txt -parfile HSPR_hHSP70leak_hA1actHSP/HSPR_output.par

there are a few options you can use, -timeplot -jitter etc. (see plot_HSPR.py)

Another useful plotting script is figure_maker.py. If you have a bunch of directories each with a run simulating wild type or mutants, you can use the -WT, -A1, -A2 and -B tags to tell the program to make boxpots with them, like this:
./src/figure_maker.py -WT path/to/wildtype/dir/ -A1 path/to/A1mut/dir/ -A2 path/to/A2mut/dir/ -B path/to/Bmut/dir/

This above will run happily, but if you want FAST do:
## Installation & Performance Setup

The code can run without any special dependencies, but for **maximum performance**, you should install [Numba](https://numba.pydata.org/) and run the script from a **Python virtual environment**.

### 1. Create and activate a virtual environment
```bash
python3 -m venv .venv
source .venv/bin/activate
```

### 2. Install dependencies
```bash
pip install --upgrade pip
pip install numpy matplotlib pandas numba #install whatever else as needed, like seaborn etc 
```

### 3. Run the script
Example:
```bash
./src/HSPR_SANDRO_v3.py \
  -parfile HSPR_highHSP70leak_higherA1activationHSP70_50p_highera3_simplified.par \
  -despath results_dir \
  -numberofiteration 10
```

When Numba is successfully installed, you’ll see:
```
Numba enabled: True
```

This enables just-in-time (JIT) compilation of the Gillespie algorithm’s inner loop, typically yielding a **2.5× speedup** depending on your parameters and number of reactions.

Have fun!
