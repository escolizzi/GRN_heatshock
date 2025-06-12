this code simulates ( and plots ) the stochastic dynamics of plants heat shock response GRN. 
to run the code, open a terminal and run:
./src/HSPR_SANDRO.py -parfile HSPR_highHSP70leak_higherA1activationHSP70.par -despath HSPR_hHSP70leak_hA1actHSP_250reps -nr_processes 15 -numberofiteration 250

where ./src/HSPR_SANDRO.py is the python script 
-parfile points to the location of a parfile
-despath is the destination folder in which data and parameters are saved
-nr_processes is how many cores you want to use (one core per run)
-numberofiteration is how repeates you want - useful for statistics :)

One your code has run, you get data that you can plot with:
./src/plot_HSPR.py -jitter -data HSPR_hHSP70leak_hA1actHSP_250reps/HSPR_output_SA0.txt -parfile HSPR_hHSP70leak_hA1actHSP/HSPR_output.par

there are a few options you can use, -timeplot -jitter etc. (see plot_HSPR.py)

Have fun!
