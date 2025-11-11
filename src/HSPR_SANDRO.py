#!/usr/bin/env python3
import matplotlib as mpl
try:
    import PyQt6   # Adjust this as needed for your PyQt version compatibility
    mpl.use('QtAgg')  # Ensures that matplotlib uses Qt5 backend if available
except ImportError:
    pass
try:
    import PyQt5   # Adjust this as needed for your PyQt version compatibility
    mpl.use('QtAgg')  # Ensures that matplotlib uses Qt5 backend if available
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
from HSPR_parameters import *



print("Use HSPR_SANDRO_v3.py")
sys.exit(1)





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

def cal_basic_rate_withA2_newregORactANDinh(Time, listM, param_dict):
    print("DO NOT USE ME")
    sys.exit(1)
    # # Get rates here  - whatch for time differences furing HS for d4 etc
    
    # a1, a2, a3, a4, a5, a6, a7, h1, h2, h3, h4, h5, c1, c2, c3, c4, d1, d3, Decay1, Decay2, Decay3, Decay4, Decay5, Decay6, Decay7, Decay8, leakage_A1, leakage_A2, leakage_B, leakage_HSPR, n = unpack_param_dict(param_dict)
    
    # h6, h7, h8 = (10.,10.,10.) # these are fixed in this version
    
    # d1, d4 = get_d1_d4(param_dict, Time)
    # HSFA1, HSPR, C_HSFA1_HSPR, MMP, FMP, C_HSPR_MMP, HSFA2, HSFB = listM
    
    
    # R_HSFA1_inc=leakage_A1+a1*HSFA1**n/(h1**n+HSFA1**n) # +HSFB**n) #+ a3*HSFA2**n/(h3**n+HSFA2**n+HSFB**n) # Turns out that HSFB -| A1 and A2 -> A1 might not actually exist
    # R_HSFA1_dec= Decay1*HSFA1
    # A1 = (HSFA1/h2)**n ; A2= (HSFA2/h3)**n; B= (HSFB/h6)**n
    # R_HSPR_inc= leakage_HSPR + ((a2*A1 + a3*A2 )/(1 + A1 + A2))*(1/(1+B))
    # R_HSPR_dec= Decay2*HSPR
    
    # R_C_HSFA1_HSPR_inc=c1*HSFA1*HSPR
    # R_C_HSFA1_HSPR_dec1=d1*C_HSFA1_HSPR
    # R_C_HSFA1_HSPR_dec2=Decay7*C_HSFA1_HSPR
    # R_MMP_inc= d4*FMP
    # R_MMP_dec= Decay5*MMP
    # R_FMP_inc=a7
    # R_FMP_dec= Decay6*FMP
    # R_C_HSPR_MMP_inc=c3*HSPR*MMP
    # R_C_HSPR_MMP_dec1=d3*C_HSPR_MMP
    # R_C_HSPR_MMP_dec2=a6*C_HSPR_MMP
    # R_C_HSPR_MMP_dec3=Decay8*C_HSPR_MMP
    
    # R_HSFB_inc=leakage_B+a5*HSFA1**n/(h5**n+HSFA1**n)*(1/(1+(HSFB/h7)**n))
    # R_HSFB_dec=Decay4*HSFB
    # R_HSFA2_inc=leakage_A2+a4*HSFA1**n/(h4**n+HSFA1**n)*(1/(1+(HSFB/h8)**n))
    # R_HSFA2_dec=Decay3*HSFA2
    
    # MMP_replace_A1HSPR = c2*C_HSFA1_HSPR*MMP
    # A1_replace_MMPHSPR = c4*C_HSPR_MMP*HSFA1
        
    # listR = np.array([R_HSFA1_inc, R_HSFA1_dec, R_HSPR_inc, R_HSPR_dec, R_C_HSFA1_HSPR_inc, R_C_HSFA1_HSPR_dec1,R_C_HSFA1_HSPR_dec2,R_MMP_inc,R_MMP_dec,R_FMP_inc,R_FMP_dec,R_C_HSPR_MMP_inc,R_C_HSPR_MMP_dec1, R_C_HSPR_MMP_dec2, R_C_HSPR_MMP_dec3,R_HSFB_inc,R_HSFB_dec,R_HSFA2_inc,R_HSFA2_dec,MMP_replace_A1HSPR,A1_replace_MMPHSPR])
    # # print(listR)
    # return listR

def cal_basic_rate_withA2(Time, listM, param_dict):
    
    # Get rates here  - whatch for time differences furing HS for d4 etc
    
    a1, a2, a3, a4, a5, a6, a7, h1, h2, h3, h4, h5, c1, c2, c3, c4, d1, d3, Decay1, Decay2, Decay3, Decay4, Decay5, Decay6, Decay7, Decay8, leakage_A1, leakage_A2, leakage_B, leakage_HSPR, n = unpack_param_dict(param_dict)
    
    d1, d4 = get_d1_d4(param_dict, Time)
    HSFA1, HSPR, C_HSFA1_HSPR, MMP, FMP, C_HSPR_MMP, HSFA2, HSFB = listM
    
    # amplifier = 10.0 # increases all rates (likely slows down simulation bc more reactions happen)
    R_HSFA1_inc=leakage_A1+a1*HSFA1**n/(h1**n+HSFA1**n) # +HSFB**n) #+ a3*HSFA2**n/(h3**n+HSFA2**n+HSFB**n) # Turns out that HSFB -| A1 and A2 -> A1 might not actually exist
    R_HSFA2_inc=leakage_A2+a4*HSFA1**n/(h4**n+HSFA1**n+HSFB**n)
    R_HSPR_inc= leakage_HSPR+a2*HSFA1**n/(h2**n+HSFA1**n+HSFB**n) + a3*HSFA2**n/(h3**n+HSFA2**n+HSFB**n)
    R_HSFB_inc=leakage_B+a5*HSFA1**n/(h5**n+HSFA1**n+HSFB**n)
    
    R_HSFA1_dec= Decay1*HSFA1
    R_HSPR_dec = Decay2*HSPR
    R_HSFA2_dec= Decay3*HSFA2
    R_HSFB_dec = Decay4*HSFB
    
    R_C_HSFA1_HSPR_inc=c1*HSFA1*HSPR
    R_C_HSFA1_HSPR_dec1=d1*C_HSFA1_HSPR
    R_C_HSFA1_HSPR_dec2=Decay7*C_HSFA1_HSPR
    R_MMP_inc= d4*FMP
    R_MMP_dec= Decay5*MMP
    R_FMP_inc=a7
    R_FMP_dec= Decay6*FMP
    R_C_HSPR_MMP_inc=c3*HSPR*MMP
    R_C_HSPR_MMP_dec1=d3*C_HSPR_MMP #dissoc
    R_C_HSPR_MMP_dec2=a6*C_HSPR_MMP #refolding
    R_C_HSPR_MMP_dec3=Decay8*C_HSPR_MMP # decay
    
    MMP_replace_A1HSPR = c2*C_HSFA1_HSPR*MMP
    A1_replace_MMPHSPR = c4*C_HSPR_MMP*HSFA1
        
    listR = np.array([R_HSFA1_inc, R_HSFA1_dec, R_HSPR_inc, R_HSPR_dec, R_C_HSFA1_HSPR_inc, R_C_HSFA1_HSPR_dec1,R_C_HSFA1_HSPR_dec2,R_MMP_inc,R_MMP_dec,R_FMP_inc,R_FMP_dec,R_C_HSPR_MMP_inc,R_C_HSPR_MMP_dec1, R_C_HSPR_MMP_dec2, R_C_HSPR_MMP_dec3,R_HSFB_inc,R_HSFB_dec,R_HSFA2_inc,R_HSFA2_dec,MMP_replace_A1HSPR,A1_replace_MMPHSPR])
    # multiply all rates by amplifier
    # listR = listR * amplifier
    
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
        # listR = cal_basic_rate_withA2_newregORactANDinh(Time, listM, par) # to check if rates are the same
        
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
    
    print('SA_score_MMP_nohs:',SA_score_MMP_nohs,
          ', SA_score_MMP_hs: ',SA_score_MMP_hs, 
          ', SA_score_A1_nohs: ',SA_score_A1_nohs,
          ', SA_score_A1_hs',SA_score_A1_hs)
    print('SA_score:',SA_score)
    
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
    param_dict['a1'] = MutateMe(param_dict['a1'],1, 30, 2.)       # max A1 transcription rate, default = 10, search range 1-30
    param_dict['a2'] = MutateMe(param_dict['a2'],10, 200, 10.)    # max HSPR transcription rate, default = 100, search range 10-200
    param_dict['a5'] = MutateMe(param_dict['a5'],1, 30, 2.)       # max HSFB transcription rate, default = 5, search range 1-30
    param_dict['a6'] = MutateMe(param_dict['a6'],0.01, 1.0, 0.05) # refolding rate from MMP-HSPR, default = 0.2, search range = 0.01-1
    #param_dict['a7'] = 10*random.randint(1, 11)                  # folded protein production rate, default = 10, search range = 10-100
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

def SaveData(round_of_SA):
    output_filename = par['despath']+'/HSPR_output_SA'+str(round_of_SA)+'.txt'
    print('Output filename: ', output_filename)
    with open(output_filename ,'w') as fout:
        labels=['HSFA1','free_HSP70','C_HSFA1_HSP70','misfolded_prot','folded_prot','C_HSP70_misfprot','HSFA2','HSFB']
        # print("len(results):",len(results))
        labels += [ 'rr'+str(i) for i in range(len(results[0][2][0])) ]
        if round_of_SA == 0:
            fout.write('Iteration Time')
            for l in labels:
                fout.write(' '+l)
            fout.write('\n')
        for iteration,(ltime, ldata, lrr) in enumerate(results):
            for t,data,rr in zip(ltime, ldata, lrr):
                fout.write(str(iteration)+' '+str(t))
                for d in data: 
                    fout.write(' '+str(d))
                for r in rr:
                    fout.write(' '+str(r))
                fout.write('\n')

def SaveParameters(par):
    output_filename = par['despath']+'/HSPR_parameters.txt'
    print('Parameters filename: ', output_filename)
    with open(output_filename ,'w') as fout:
        for key,val in par.items():
            fout.write(f'{key}={val}\n')
    

###############################################################
######################## THIS IS MAIN  ########################
###############################################################
if __name__ == "__main__":
    par=InitialisePar() #empty initialises par
    par=ReadCommandLine(sys.argv, par)   #gives value via command line - CHECKS THAT COMMANDS ARE CORRECT
    
    #Spanws a few processes to run gillespie in parallel
    par['nr_processes'] = par['numberofiteration'] if par['numberofiteration'] < os.cpu_count() -1  else os.cpu_count() -1 
    n_processes = par['nr_processes']
    # n_processes=2
    
    dresults={}
    
    # print("hsd:",par['hsd'], "hss:",par['hss'])
    # print("par:",par)
    
    # ---- RUN SIMULATIONS WITHOUT SA ---- #
    if par['nr_rounds_of_SA'] == 1:
        ProfileOn = True
        if ProfileOn:
            print("Running one round of simulations with profiling without SA")
            import cProfile, pstats

            i = 0  # one iteration index
            pr = cProfile.Profile()
            pr.enable()

            result = gillespie(par, i)

            pr.disable()
            pstats.Stats(pr).strip_dirs().sort_stats("cumulative").print_stats(30)
            # And save for later exploration in Snakeviz:
            pstats.Stats(pr).dump_stats("gillespie_one.prof")
            
            
        else:
            print("Running one round of simulations without SA")
            with Pool(processes=n_processes) as pool: 
                results = pool.map(partial(gillespie, par), range(par['numberofiteration']))
            # save simulation data
            SaveData(0)
            SaveParameters(par)
        
    # ---- RUN SIMULATIONS WITH SA ---- #
    else:
        prev_sa_score = np.inf
        par_SA_prev=copy.deepcopy(par)
        par_SA_current=copy.deepcopy(par)
        temperature = par['init_temperature']
        
        for round_of_SA in range(par['nr_rounds_of_SA']):
            print('\n\n Round of SA:',round_of_SA,'\n')
            print( "before actually going: ", par['nr_processes'] )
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
                
                with open(par['despath_file'],'a') as fpar:
                    # print(dresults[round_of_SA]['SA_score'])
                    # f'it: {iteration},  Progress: {Time}'
                    fpar.write(f'round_of_SA:{round_of_SA} SA_score:{sa_score}\n')
                    for key,val in par_SA_current.items():
                        fpar.write(f'{key}={val}\n')
                            
            else:
                # reject
                print(sa_score,">",prev_sa_score,': therefore we do not accept')
                par_SA_current = par_SA_prev
            par_SA_current = MutateParameters(par_SA_current)
            temperature *= 0.9
            
            # save simulation data
            SaveData(round_of_SA)
        
    print("Done")
    