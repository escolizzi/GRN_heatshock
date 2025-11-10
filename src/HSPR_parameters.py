import sys,os
import pandas as pd
from pathlib import Path
import numpy as np

names_to_exlude = ['Figure','name/S','Time','hstart','hduration','end_time','model_name']

def InitialisePar():
    '''
    Initialise par dict with default values
    '''
    par={}
    par['max_time'] = 1000 #default 1000
    par['save_period'] = 1
    par['hss']=600 #default 600
    par['hsd']=30 #default 30
    par['nr_rounds_of_SA'] = 1
    par['numberofiteration']=10
    par['init_temperature'] = 20.
    par['nr_processes'] = par['numberofiteration'] if par['numberofiteration'] < os.cpu_count() else os.cpu_count()
    par['despath'] = 'bla_deleteme'
    par['despath_file'] = par['despath']+'/HSPR_output.par'
    
    par['a1']=0.        # max A1 auto-transcription rate
    par['a2']=0.        # max HSPR upregulation from A1
    par['a3']=0.        # max HSPR upregulation from A2
    par['a4']=0.        # max upregulation of A2 from A1
    par['a5']=0.        # max HSFB transcription rate
    par['a6']=0.        # refolding rate from MMP-HSPR
    par['a7']=0.        # Not used currently
    par['h1']=0.        # A1 auto-regulation
    par['h2']=0.        # HSPR auto-regulation
    par['h3']=0.        # regulation from A2 to both A1 and HSPR
    par['h4']=0.        # regulation from A1 to A2
    par['h5']=0.        # regulation from A1 to B
    par['c1']=0.        # complex formation rate A1*HSPR
    par['c2']=0.        # transfer rate MMP_replace_A1HSPR
    par['c3']=0.        # complex formation rate HSPR MMP
    par['c4']=0.        # transfer rate A1_replace_MMPHSPR
    par['d1']=0.        # dissociation rate A1 HSPR
    par['d3']=0.        # dissociation rate MMP HSPR
    par['Decay1']=0.    # decay A1
    par['Decay2']=0.    # decay HSPR
    par['Decay3']=0.    # decay A2
    par['Decay4']=0.    # decay B
    par['Decay5']=0.    # decay MMP
    par['Decay6']=0.    # decay FMP
    par['Decay7']=0.    # decay complex C_HSFA1_HSPR
    par['Decay8']=0.    # decay complex C_HSPR_MMP
    par['leakage_A1']=0.# leakage_A1
    par['leakage_A2']=0.# leakage_A2
    par['leakage_B']=0. # leakage B
    par['leakage_HSPR']=0. # leakage HSPR
    par['hillcoeff']=0. # exponent of the hill function
    par['d4_norm']=0.   # misfolding rate not during heat shock
    par['d4_heat']=0.   # misfolding rate during heat shock
    
    par["init_HSFA1"] = 0
    par["init_HSPR"] = 0
    par["init_C_HSFA1_HSPR"] = 0
    par["init_MMP"] = 0
    par["init_FMP"] = 0
    par["init_C_HSPR_MMP"] = 0
    par["init_HSFA2"] = 0
    par["init_HSFB"] = 0
    return par

def print_usage_and_exit(par):
    # prog = os.path.basename(sys.argv[0])
    prog = sys.argv[0]
    msg = f"""
        Usage:
        {prog} -parfile <params.par|.txt|.xlsx> -despath <output_dir> [options]

        Required:
        -parfile <file>        Parameter file (.par/.txt/.xlsx)
        -despath <dir>         Output directory to create

        Common options (defaults shown):
        -numberofiteration <int>   (default: {par['numberofiteration']})
        -nr_processes <int>         (default: {par['nr_processes']})
        -hss <float>               (default: {par['hss']})
        -hsd <float>               (default: {par['hsd']})
        -save_period <float>       (default: {par['save_period']})
        
        Examples:
        {prog} -parfile configs/HSPR_default.par -despath runs/test1
        {prog} -parfile params.xlsx -despath runs/a3_scan -numberofiteration 250 -nr_processes 15
        """
    print(msg.strip(), file=sys.stderr)
    sys.exit(2)


def ReadCommandLine( sys_argv, par ):
    '''
    Very minimal check that parameter names are the ones actually used 
    '''
    argv=sys_argv[:] #so that it doesn't actually change the command line sys.argv
    
    if 'HSPR_SANDRO' in argv[0]:
        # ---- NEW: basic CLI guardrails / help ----
        if len(argv) == 1 or "-h" in argv or "--help" in argv:
            print_usage_and_exit(par)

        # Require both -parfile and -despath to be present
        if "-parfile" not in argv or "-despath" not in argv:
            print("[ERROR] Missing required arguments: -parfile and -despath are required.", file=sys.stderr)
            print_usage_and_exit(par)
        # ------------------------------------------
    
    if '-parfile' in argv[1:]:
        commandline_loc = argv.index('-parfile')
        input_parfile = argv[ commandline_loc  + 1  ]
        print("reading parameters from: ", input_parfile )
        
        par_iterable = []
        if '.xlsx' in input_parfile:
            param2 = pd.read_excel(open(input_parfile,'rb'), sheet_name=0).to_numpy() #read parameter file
            par_iterable = zip(param2[26],param2[-1])
        elif '.txt' in input_parfile:
            # print("HEELEO")
            param2 = pd.read_csv(input_parfile  , sep = '\t', header='infer' ) #read parameter file
            par_iterable = zip( param2.columns, param2.to_numpy()[0] ) #for some reason param2.to_numpy() makes [[ a nested list ]]
            # print(param2.columns, param2.to_numpy())
            # sys.exit(1)
        elif '.par' in input_parfile:
            with open(input_parfile, 'r') as fin:
                columns = []
                svals = []
                for line in fin:
                    if '=' in line:
                        line=line.split('=')
                        columns.append(line[0])
                        svals.append(line[1])
                par_iterable = zip(columns,svals)
                # print(par_iterable)
                # sys.exit(1)
        for p,v in par_iterable:   #make par dictionary, line 26 has the par names, last line has the values
            if p in names_to_exlude: 
                continue
            # print('p:',p,', v:',v)
            # Skip if value is NaN or empty
            if pd.isna(v) or v == '':
                print("p:",p, ", v:",v)
                print('NaN or empty value')
                sys.exit(1)
                # continue
            # Use pandas to_numeric to convert to numeric type if possible
            try:
                numeric_value = pd.to_numeric(v, errors='raise')  # Try to convert to numeric type (int or float)
                if p in par: par[p] = numeric_value
                else: raise KeyError
            except ValueError:
                # If conversion fails, keep the value as a string
                print("Warning, conversion of ",p," to numeric value failed")
                # par.get(p, v.strip() )
            except KeyError:
                print("KeyError")
                print(par)
                print(p,v)
                sys.exit(1)
        argv.pop( commandline_loc )
        argv.pop( commandline_loc ) # Twice because we remove both '-parfile' and the parfile name
        
        
    # Only after we read the par file, do we start reading the remainig args 
    for name,val in zip( argv[1:-1:2], argv[2::2] ):
        
        # print('name,val:',name,val)
        if name[0]=='-': 
            name=name[1:]
        #Last few things and checks before we start
        #Make output dir
        if name == 'despath':
            if os.path.exists(val):
                print("Despath folder is already there: ", val)
                sys.exit(1)
            else:
                par['despath']=val
                par['despath_file'] = par['despath']+'/HSPR_output.par'
                Path(par['despath']).mkdir(parents=True, exist_ok=True)
                print("Folder was created: ", par['despath'])
                continue
        try:
            numeric_value = pd.to_numeric(val, errors='raise')  # Try to convert to numeric type (int or float)
            # print('name,val:',name,numeric_value)
            if name in par: par[name] = numeric_value
            else: raise KeyError
        except ValueError:
            par.get( name , val )
        except KeyError:
            print("Could not find this key in par dictionary", name)
            print(par)
            # print(p,v)
            sys.exit(1)
                
    #Check how many cores
    if par['nr_processes'] > os.cpu_count():  par['nr_processes'] = os.cpu_count()
    
    # print(par)
    # sys.exit(1)
    
    return par

def unpack_param_dict(param_dict):
    a1 = float(param_dict['a1'])
    a2 = float(param_dict['a2'])
    a3 = float(param_dict['a3'])
    a4 = float(param_dict['a4'])
    a5 = float(param_dict['a5'])
    a6 = float(param_dict['a6'])
    a7 = float(param_dict['a7'])
    h1 = float(param_dict['h1'])
    h2 = float(param_dict['h2'])
    h3 = float(param_dict['h3'])
    h4 = float(param_dict['h4'])
    h5 = float(param_dict['h5'])
    c1 = float(param_dict['c1'])
    c2 = float(param_dict['c2'])
    c3 = float(param_dict['c3'])
    c4 = float(param_dict['c4'])
    d1 = float(param_dict['d1']) 
    d3 = float(param_dict['d3'])
    Decay1 = float(param_dict['Decay1'])
    Decay2 = float(param_dict['Decay2'])
    Decay3 = float(param_dict['Decay3'])
    Decay4 = float(param_dict['Decay4'])
    Decay5 = float(param_dict['Decay5'])
    Decay6 = float(param_dict['Decay6'])
    Decay7 = float(param_dict['Decay7'])
    Decay8 = float(param_dict['Decay8'])
    leakage_A1 = float(param_dict['leakage_A1'])
    leakage_A2 = float(param_dict['leakage_A2'])
    leakage_B = float(param_dict['leakage_B'])
    leakage_HSPR = float(param_dict['leakage_HSPR'])
    n = float(param_dict['hillcoeff'])
    
    return a1, a2, a3, a4, a5, a6, a7, h1, h2, h3, h4, h5, c1, c2, c3, c4, d1, d3, Decay1, Decay2, Decay3, Decay4, Decay5, Decay6, Decay7, Decay8, leakage_A1, leakage_A2, leakage_B, leakage_HSPR, n

def get_stoich():
    Stoich = np.array([[1,0,0,0,0,0,0,0], 
              [-1,0,0,0,0,0,0,0], 
              [0,1,0,0,0,0,0,0], 
              [0,-1,0,0,0,0,0,0], 
              [-1,-1,1,0,0,0,0,0], 
              [1,1,-1,0,0,0,0,0], 
              [0,0,-1,0,0,0,0,0], 
              [0,0,0,1,-1,0,0,0], 
              [0,0,0,-1,0,0,0,0], 
              [0,0,0,0,1,0,0,0], 
              [0,0,0,0,-1,0,0,0], 
              [0,-1,0,-1,0,1,0,0], 
              [0,1,0,1,0,-1,0,0], 
              [0,1,0,0,1,-1,0,0], 
              [0,0,0,0,0,-1,0,0], 
              [0,0,0,0,0,0,0,1], 
              [0,0,0,0,0,0,0,-1],
              [0,0,0,0,0,0,1,0], 
              [0,0,0,0,0,0,-1,0], 
              [1,0,-1,-1,0,1,0,0], #MMP_replace_A1HSPR
              [-1,0,1,1,0,-1,0,0], #A1_replace_MMPHSPR
             ], dtype=np.int64)
    return Stoich
