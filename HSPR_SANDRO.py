#!/usr/bin/env python3
import matplotlib as mpl
try:
    import PyQt6   # Adjust this as needed for your PyQt version compatibility
    mpl.use('Qt5Agg')  # Ensures that matplotlib uses Qt5 backend if available
except ImportError:
    pass

from multiprocessing import Process, Manager, Pool
import random
import math
import matplotlib.pyplot as plt #for my sanity
import pandas as pd
import sys,os,copy
import numpy as np
from functools import partial

def save_iter(listM2, listtime, rr_list, listM4, listtime2, rr_list2, Time, param_dict):
    listM4.append(listM2)
    listtime2.append(listtime)
    rr_list2.append(rr_list)
    end_time = Time
    param_dict['end_time'] = end_time
    return listM4, listtime2, rr_list2, end_time, param_dict

def get_d1_d4(param_dict, Time):
    
    d1 = param_dict['d1']
    if Time >= par['hss'] and Time <= par['hss'] + par['hsd']: 
        d4 = param_dict['d4_heat']
    else: 
        d4 = param_dict['d4_norm']
    return d1, d4

def  get_init_listM(param_dict):
    
    listM = np.array([param_dict["init_HSFA1"],
                      param_dict["init_HSPR"],
                      param_dict["init_C_HSFA1_HSPR"],
                      param_dict["init_MMP"],
                      param_dict["init_FMP"],
                      param_dict["init_C_HSPR_MMP"],
                      param_dict["init_HSFA2"],
                      param_dict["init_HSFB"]]
                    )
    return listM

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
    opt_wa2 = True
    Stoich = [[1,0,0,0,0,0,0,0], 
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
             ]
    return Stoich


def cal_basic_rate_withA2(Time, listM, param_dict):
    
    # Get rates here  - whatch for time differences furing HS for d4 etc
    
    a1, a2, a3, a4, a5, a6, a7, h1, h2, h3, h4, h5, c1, c2, c3, c4, d1, d3, Decay1, Decay2, Decay3, Decay4, Decay5, Decay6, Decay7, Decay8, leakage_A1, leakage_A2, leakage_B, leakage_HSPR, n = unpack_param_dict(param_dict)
    
    d1, d4 = get_d1_d4(param_dict, Time)
    HSFA1, HSPR, C_HSFA1_HSPR, MMP, FMP, C_HSPR_MMP, HSFA2, HSFB = listM
    
    
    R_HSFA1_inc=leakage_A1+a1*HSFA1**n/(h1**n+HSFA1**n)#+HSFB**n) + a3*HSFA2**n/(h3**n+HSFA2**n+HSFB**n)  Turns out that these connections might not be there
    R_HSFA1_dec= Decay1*HSFA1
    R_HSPR_inc= leakage_HSPR+a2*HSFA1**n/(h2**n+HSFA1**n+HSFB**n) + a3*HSFA2**n/(h3**n+HSFA2**n+HSFB**n)
    R_HSPR_dec= Decay2*HSPR
    R_C_HSFA1_HSPR_inc=c1*HSFA1*HSPR
    R_C_HSFA1_HSPR_dec1=d1*C_HSFA1_HSPR
    R_C_HSFA1_HSPR_dec2=Decay7*C_HSFA1_HSPR
    R_MMP_inc= d4*FMP
    R_MMP_dec= Decay5*MMP
    R_FMP_inc=a7
    R_FMP_dec= Decay6*FMP
    R_C_HSPR_MMP_inc=c3*HSPR*MMP
    R_C_HSPR_MMP_dec1=d3*C_HSPR_MMP
    R_C_HSPR_MMP_dec2=a6*C_HSPR_MMP
    R_C_HSPR_MMP_dec3=Decay8*C_HSPR_MMP
    R_HSFB_inc=leakage_B+a5*HSFA1**n/(h5**n+HSFA1**n+HSFB**n)
    R_HSFB_dec=Decay4*HSFB
    R_HSFA2_inc=leakage_A2+a4*HSFA1**n/(h4**n+HSFA1**n+HSFB**n)
    R_HSFA2_dec=Decay3*HSFA2
    MMP_replace_A1HSPR = c2*C_HSFA1_HSPR*MMP
    A1_replace_MMPHSPR = c4*C_HSPR_MMP*HSFA1
        
    listR = np.array([R_HSFA1_inc, R_HSFA1_dec, R_HSPR_inc, R_HSPR_dec, R_C_HSFA1_HSPR_inc, R_C_HSFA1_HSPR_dec1,R_C_HSFA1_HSPR_dec2,R_MMP_inc,R_MMP_dec,R_FMP_inc,R_FMP_dec,R_C_HSPR_MMP_inc,R_C_HSPR_MMP_dec1, R_C_HSPR_MMP_dec2, R_C_HSPR_MMP_dec3,R_HSFB_inc,R_HSFB_dec,R_HSFA2_inc,R_HSFA2_dec,MMP_replace_A1HSPR,A1_replace_MMPHSPR])
    # print(listR)
    return listR
 
def gillespie(par, iteration): 
    '''
    Iteration of the network dynamics based on provided parameters
    '''
    print("Iteration:",iteration)
    
    Time = 0.
    next_save_time,next_print_time = 0.,0.
    Stoich = get_stoich()    
    listM = get_init_listM(par)
    
    listtime,listM2,rr_list = [],[],[] # output
    
    while Time <= par['max_time']: 
        
        listR = cal_basic_rate_withA2(Time, listM, par)
        
        if Time >= next_save_time:
            next_save_time += par['save_period']
            listtime.append(Time) #this is to add stuff to the list
            listM2.append(listM)
            rr_list.append(listR)
        if Time >= next_print_time:
            next_print_time+=100
            # print("it:",iteration, 'Time:',Time)
            print(f"it: {iteration},  Progress: {Time}, listM {listM}", end='\r')
        # Gillespie step                  
        Tau = -math.log(random.random())/sum(listR) 
        Outcome = random.choices(Stoich, weights = listR, k=1)
        listM = listM+Outcome[0] 
        Time += Tau 
        # end Gillespie step
       
    return listtime,listM2,rr_list

def SA_score(results):
    '''
    In current version - we minimise score, so maybe MMP and HSFA1, which should be low throughout - can be returned
    NOTE: we are only caring for the free MMP and HDSFA1, so not those bound in complex
    '''
    SA_score=0.
    SA_score_MMP_nohs = 0.
    SA_score_MMP_hs = 0.
    SA_score_A1_nohs = 0.
    SA_score_A1_hs = 0.
    # results has par['numberofiteration'] entries
    for i,(ltime, ldata, lrr) in enumerate(results):
        ldata=np.array(ldata).transpose()
        #find heat shock beginning-end?
        values=np.array([par['hss'],par['hss']+par['hsd']])
        idxs = np.searchsorted(ltime, values, side="left")
        
        #use these indices to calculate averages - FMP
        # l_FPM_nohs = np.concatenate( ldata[4][:idxs[0]] , ldata[4][idxs[1]:] )
        # l_FPM_hs = np.concatenate( ldata[4][ idxs[0]:idxs[1] ] )
        # SA_score_FMP_nohs = np.mean( l_FPM_nohs ) #FMP
        # SA_score_FMP_hs = np.mean( l_FPM_hs )
        
        # MMP
        l_MMP_nohs = np.concatenate( (ldata[3][:idxs[0]] , ldata[3][idxs[1]:]) )
        l_MMP_hs = ldata[3][ idxs[0]:idxs[1] ]
        SA_score_MMP_nohs+=np.mean( l_MMP_nohs ) #FMP
        SA_score_MMP_hs += np.mean( l_MMP_hs )
        
        #HSFA1
        l_A1_nohs = np.concatenate( (ldata[0][:idxs[0]] , ldata[0][idxs[1]:]) )
        l_A1_hs = ldata[0][ idxs[0]:idxs[1] ] 
        SA_score_A1_nohs=+np.mean( l_A1_nohs ) #FMP
        SA_score_A1_hs = +np.mean( l_A1_hs )
    SA_score = SA_score_MMP_nohs + SA_score_MMP_hs + SA_score_A1_nohs + SA_score_A1_hs
    
    # high nr of folded proteins
    # low number of misfolded proteins
    # low numbers of HSP70
    return SA_score

def MutateMe(val,maxv,minv,factor=1.):
    val += factor*random.uniform(-1.,1.)
    if(val>maxv): val=maxv
    elif(val<minv): val=minv
    return val

def MutateParameters(param_dict):
    #start_t = time.time()
    #print(" update param start")
    param_dict['a1'] = MutateMe(param_dict['a1'],1, 30, 2.) # max A1 transcription rate, default = 10, search range 1-30
    param_dict['a2'] = MutateMe(param_dict['a2'],10, 200, 10.) # max HSPR transcription rate, default = 100, search range 10-200
    param_dict['a5'] = MutateMe(param_dict['a5'],1, 30, 2.) # max HSFB transcription rate, default = 5, search range 1-30
    param_dict['a6'] = MutateMe(param_dict['a6'],0.01, 1.0, 0.05) # refolding rate from MMP-HSPR, default = 0.2, search range = 0.01-1
    #param_dict['a7'] = 10*random.randint(1, 11) # folded protein production rate, default = 10, search range = 10-100
    param_dict['h1'] = MutateMe(param_dict['h1'], 0.1, 50.0, 5.) 
    param_dict['h2'] = MutateMe(param_dict['h2'], 0.1, 50.0, 5.) 
    param_dict['h5'] = MutateMe(param_dict['h2'], 0.1, 50.0, 5.) 
    param_dict['c1'] = MutateMe(param_dict['c1'], 5., 30.0, 2.) # random.randint(5,30) # 5-30
    param_dict['c3'] = MutateMe(param_dict['c3'], 1., 6.0, .1) # random.randint(1,6)
    param_dict['d1'] = MutateMe(param_dict['d1'], 0.01, 1.0, 0.05) # 10**(random.randint(-2,1)) #search range = 0.01-1
    param_dict['d3'] = MutateMe(param_dict['d3'], 0.01, 1.0, 0.05) # 10**(random.randint(-2,1))#search range = 0.01-1
    #param_dict['d4_norm'] = 10**(random.randint(-2,1)) # search range = 0.01-1
    #param_dict['d4_heat'] = param_dict['d4_norm']*5
    #param_dict['Decay1'] = param_dict['Decay2'] = param_dict['Decay4'] = param_dict['Decay6'] = param_dict['Decay7'] = param_dict['Decay8'] = 10**random.randint(-3, 0)
    #param_dict['Decay5'] = param_dict['Decay1']*(10**random.randint(1,3))#MMP decay rate
    param_dict['hillcoeff']  = random.randint(1,3)
    # param_dict['leakage'] = 0.001
    #time_used = time.time()-start_t
    #print(f" update param, time used = {time_used}")

    # R_sum = 0
    # list = ['a1','a2','a5','a6','a7','h1','h2','h5','c1','c3','d1','d3','Decay1','Decay2','Decay4','Decay5','Decay6','Decay7','Decay8','leakage','hillcoeff']
    # for it in list:
    #     R_sum += param_dict[it]
    # print(f"R_sum: {R_sum}")
    return param_dict
    
###############################################################
######################## THIS IS MAIN  ########################
###############################################################
if __name__ == "__main__":
    par={}
    print("Hello")
    param2 = pd.read_excel(open('NST3SB Research Project_P11_Appendix.xlsx','rb'), sheet_name=0).to_numpy() #read parameter file
    for p,v in zip(param2[26],param2[-1]):   #make par dictionary, line 26 has the par names, last line has the values
        # print('name:',p,', value:',v, end=' ')
        
        # Skip if value is NaN or empty
        if pd.isna(v) or v == '':
            print('NaN or empty value')
            sys.exit(1)
            # continue
        
            # Use pandas to_numeric to convert to numeric type if possible
        try:
            numeric_value = pd.to_numeric(v, errors='raise')  # Try to convert to numeric type (int or float)
            par[p] = numeric_value
            # if isinstance(numeric_value, int):
            #     print('converted to int')
            # elif isinstance(numeric_value, float):
            #     print('converted to float')
        except ValueError:
            # If conversion fails, keep the value as a string
            par[p] = v.strip()
            # print('converted to string')
    # sys.exit(1)
    
    par['max_time'] = 1000 #default 1000
    par['save_period'] = 1
    par['hss']=600 #default 600
    par['hsd']=30 #default 30
    
    #### SPECIFIED EXPERIMENT ####
    # for key in par:
    #     if 'init_' in key:
    #         par[key]=0
    # par['init_FMP'] = 10
    
    # print(par['Decay6'])
    # sys.exit(1)
    
    par['nr_rounds_of_SA'] = 20
    par['numberofiteration']=5
    init_temperature = 20.
    #### END SPECIFIED EXPERIMENT ####
    
    #Spanws a few processes to run gillespie in parallel
    n_processes = par['numberofiteration'] if par['numberofiteration'] < os.cpu_count() else os.cpu_count()
    # n_processes=2
    prev_sa_score = np.inf
    par_SA_prev=copy.deepcopy(par)
    par_SA_current=copy.deepcopy(par)
    temperature = init_temperature
    
    dresults={}
    
    #### SIMULATED ANNEALING ####
    for round_of_SA in range(par['nr_rounds_of_SA']):
        print('\n\n Round of SA:',round_of_SA,'\n')
        with Pool(processes=n_processes) as pool: 
            results = pool.map(partial(gillespie, par_SA_current), range(par_SA_current['numberofiteration']))
        sa_score=SA_score(results)
        Delta_sa_score = sa_score - prev_sa_score
        if Delta_sa_score<=0. or random.random() < math.exp(-Delta_sa_score/temperature) : # == sa_score-prev_sa_score < 0
            print(sa_score,"<",prev_sa_score,': therefore we accept (maybe also because random)')
            #accept
            par_SA_prev = copy.deepcopy(par_SA_current)
            prev_sa_score = sa_score
            dresults[round_of_SA]={ }
            dresults[round_of_SA]['SA_score']=sa_score
            dresults[round_of_SA]['par']= copy.deepcopy(par_SA_current)
            dresults[round_of_SA]['data']=results[:]
            
            with open('HSPR_output.txt','w') as fout:
                # print(dresults[round_of_SA]['SA_score'])
                # f'it: {iteration},  Progress: {Time}'
                fout.write(f'round_of_SA:{round_of_SA} SA_score:{sa_score}\n')
                for key,val in par_SA_current.items():
                    fout.write(f'{key},{val}\n')
                # for i,(ltime, ldata, lrr) in enumerate(results):
                #     fout.write()
        else:
            # reject
            print(sa_score,">",prev_sa_score,': therefore we do not accept')
            par_SA_current = par_SA_prev
        par_SA_current = MutateParameters(par_SA_current)
        temperature *= 0.9
        
      
    #### FOR NOW PLOTTING - plots the last iteration of SA - BUT LATER SAVE TO FILE
    fig,ax = plt.subplots(par['numberofiteration'],2, constrained_layout=True)
    labels=['HSFA1','free HSP70','C_HSFA1_HSP70','misfolded prot.','folded prot.','C_HSP70_misfprot','HSFA2','HSFB']
    with open('HSPR_output.txt','w'):
        for i,(ltime, ldata, lrr) in enumerate(results):
            ldata=np.array(ldata).transpose()
            for j,data in enumerate(ldata):
                if j==3 or j==4:
                    column=0
                else:
                    column=1
                ax[i][column].plot(ltime,data,label=labels[j])
            # print(ltime)
            # print(ldata)
            # print()
            # print(lrr)
    for b in ax:
        for a in b:
            a.axvspan(par['hss'], par['hss']+par['hsd'], color='red', alpha=0.2)
            # a.legend(loc='upper right')
            a.legend(loc='upper left', bbox_to_anchor=(1, 1))
            a.set_xlabel('Time')
            a.set_ylabel('Nr. proteins')
    plt.suptitle('Network model with Alexis\' parameters')
    # To make room for legends outside the subplots
    plt.subplots_adjust(right=0.85, wspace=0.3, hspace=0.3) 
    # plt.constrained
    plt.show()
    # with open('HSPR_output.txt','w'):
    # print(results)
    print("Done")
    