#!/usr/bin/env python3

from multiprocessing import Process, Manager, Pool
import random
import math
# import matplotlib.pyplot as plt  # for my sanity
# import pandas as pd
import sys, os, copy, math
import numpy as np

try:
    from numba import njit
    _HAS_NUMBA = True
except Exception:
    def njit(*args, **kwargs):
        def deco(f): return f
        return deco
    _HAS_NUMBA = False

print("Numba enabled:", _HAS_NUMBA)

from functools import partial
from HSPR_parameters import *

def save_iter(listM2, listtime, rr_list, listM4, listtime2, rr_list2, Time, param_dict):
    listM4.append(listM2)
    listtime2.append(listtime)
    rr_list2.append(rr_list)
    end_time = Time
    param_dict['end_time'] = end_time
    return listM4, listtime2, rr_list2, end_time, param_dict

def get_d1_d4(param_dict, Time):
    # bugfix: reference param_dict, not free 'par'
    d1 = param_dict['d1']
    if Time >= param_dict['hss'] and Time <= param_dict['hss'] + param_dict['hsd']:
        d4 = param_dict['d4_heat']
    else:
        d4 = param_dict['d4_norm']
    return d1, d4

def get_init_listM(param_dict):
    listM = np.array([
        param_dict["init_HSFA1"],
        param_dict["init_HSPR"],
        param_dict["init_C_HSFA1_HSPR"],
        param_dict["init_MMP"],
        param_dict["init_FMP"],
        param_dict["init_C_HSPR_MMP"],
        param_dict["init_HSFA2"],
        param_dict["init_HSFB"]
    ], dtype=np.int64)
    return listM

def cal_basic_rate_withA2_newregORactANDinh(Time, listM, param_dict):
    print("DO NOT USE ME")
    sys.exit(1)

# -------- Optimised hot path helpers --------

def _prepare_constants(par):
    """
    Unpack once and precompute constants used every step.
    Returns a tuple of primitives/arrays to avoid dict lookups in the loop.
    """
    (a1, a2, a3, a4, a5, a6, a7, h1, h2, h3, h4, h5,
     c1, c2, c3, c4, d1_const, d3,
     Decay1, Decay2, Decay3, Decay4, Decay5, Decay6, Decay7, Decay8,
     leakage_A1, leakage_A2, leakage_B, leakage_HSPR, n) = unpack_param_dict(par)

    # Cache powers that are constant across steps
    h1n = h1**n
    h2n = h2**n
    h3n = h3**n
    h4n = h4**n
    h5n = h5**n

    return (a1, a2, a3, a4, a5, a6, a7,
            h1n, h2n, h3n, h4n, h5n,
            c1, c2, c3, c4, d1_const, d3,
            Decay1, Decay2, Decay3, Decay4, Decay5, Decay6, Decay7, Decay8,
            leakage_A1, leakage_A2, leakage_B, leakage_HSPR, n)


def _ensure_prepared_consts(par):
    if '_prepared_consts' in par:
        return par
    # make a local copy so we don't mutate the caller's dict across processes
    par = par.copy()
    par['_prepared_consts'] = _prepare_constants(par)
    return par

# from numba import njit
# import numpy as np, math

@njit(cache=True, fastmath=True)
def _gillespie_step_numba(listM, Stoich,
                          d1, d4,
                          a1, a2, a3, a4, a5, a6, a7,
                          h1n, h2n, h3n, h4n, h5n,
                          c1, c2, c3, c4, d3,
                          Decay1, Decay2, Decay3, Decay4, Decay5, Decay6, Decay7, Decay8,
                          leakage_A1, leakage_A2, leakage_B, leakage_HSPR,
                          n, u1, u2, rates, cum):
    # ---- rates (same math as your numba kernel) ----
    HSFA1 = float(listM[0]); HSPR = float(listM[1]); C_HSFA1_HSPR = float(listM[2])
    MMP   = float(listM[3]); FMP  = float(listM[4]); C_HSPR_MMP   = float(listM[5])
    HSFA2 = float(listM[6]); HSFB = float(listM[7])

    # this is not concpetually any better than n^2. 
    # HSFA1_n = HSFA1*(HSFA1-1)#*(HSFA1-2)
    # HSFA2_n = HSFA2*(HSFA2-1)
    # HSFB_n  = HSFB*(HSFB-1)
    
    HSFA1_n = HSFA1**n
    HSFA2_n = HSFA2**n
    HSFB_n  = HSFB**n
    
    den1 = h1n + HSFA1_n
    den2 = h2n + HSFA1_n + HSFB_n
    den3 = h3n + HSFA2_n + HSFB_n
    den4 = h4n + HSFA1_n + HSFB_n
    den5 = h5n + HSFA1_n + HSFB_n

    rates[0]  = leakage_A1 + a1 * HSFA1_n / den1
    rates[1]  = Decay1 * HSFA1
    rates[2]  = leakage_HSPR + a2 * HSFA1_n / den2 + a3 * HSFA2_n / den3
    rates[3]  = Decay2 * HSPR
    rates[4]  = c1 * HSFA1 * HSPR
    rates[5]  = d1 * C_HSFA1_HSPR
    rates[6]  = Decay7 * C_HSFA1_HSPR
    rates[7]  = d4 * FMP
    rates[8]  = Decay5 * MMP
    rates[9]  = a7
    rates[10] = Decay6 * FMP
    rates[11] = c3 * HSPR * MMP
    rates[12] = d3 * C_HSPR_MMP
    rates[13] = a6 * C_HSPR_MMP
    rates[14] = Decay8 * C_HSPR_MMP
    rates[15] = leakage_B + a5 * HSFA1_n / den5
    rates[16] = Decay4 * HSFB
    rates[17] = leakage_A2 + a4 * HSFA1_n / den4
    rates[18] = Decay3 * HSFA2
    rates[19] = c2 * C_HSFA1_HSPR * MMP
    rates[20] = c4 * C_HSPR_MMP * HSFA1

    # ---- sum and tau with u1 ----
    R_sum = 0.0
    for i in range(21):
        R_sum += rates[i]
    if not np.isfinite(R_sum) or R_sum <= 0.0:
        return -1.0, -1

    Tau = -math.log(u1) / R_sum

    # ---- pick reaction with u2; also fill cum for output snapshot ----
    target = u2 * R_sum
    total = 0.0
    pick = 0
    for i in range(21):
        total += rates[i]
        cum[i] = total
        if total >= target:
            pick = i
            break

    # in-place integer update
    for j in range(8):
        listM[j] += Stoich[pick, j]

    return Tau, pick

def gillespie(par, iteration):
    par = _ensure_prepared_consts(par)
    print("Iteration:", iteration)

    # RNG
    seed = par.get('seed')
    rng = np.random.default_rng() if seed is None else np.random.default_rng(seed + int(iteration))

    Time = 0.0
    next_save_time, next_print_time = 0.0, 0.0

    # Ensure NumPy int64 stoichiometry (2D)
    Stoich = np.asarray(get_stoich(), dtype=np.int64)

    # Integer state
    listM = get_init_listM(par)

    # Unpack prepared constants ONCE (always available now)
    (a1, a2, a3, a4, a5, a6, a7,
     h1n, h2n, h3n, h4n, h5n,
     c1, c2, c3, c4, d1_const, d3,
     Decay1, Decay2, Decay3, Decay4, Decay5, Decay6, Decay7, Decay8,
     leakage_A1, leakage_A2, leakage_B, leakage_HSPR, n) = par['_prepared_consts']

    # Inline get_d1_d4 constants
    hss, hsd = par['hss'], par['hsd']
    d4_heat, d4_norm = par['d4_heat'], par['d4_norm']

    # Warmup (optional; safe no-op after first time)
    if _HAS_NUMBA and not par.get('_numba_warmed', False):
        dummy_rates = np.empty(21, np.float64)
        dummy_cum   = np.empty(21, np.float64)
        _ = _gillespie_step_numba(
            listM, Stoich,
            d1_const,            # any float is fine
            d4_norm,             # any float is fine; no need to “enter HS” here
            a1, a2, a3, a4, a5, a6, a7,
            h1n, h2n, h3n, h4n, h5n,
            c1, c2, c3, c4, d3,
            Decay1, Decay2, Decay3, Decay4, Decay5, Decay6, Decay7, Decay8,
            leakage_A1, leakage_A2, leakage_B, leakage_HSPR,
            n, 0.5, 0.5,         # u1, u2 – any floats in (0,1)
            dummy_rates, dummy_cum
        )
        par['_numba_warmed'] = True
        # optional debug:
        # print("Numba signatures:", _cal_basic_rate_withA2_fast.signatures)
    
    # Scratch
    rates = np.empty(21, dtype=np.float64)
    cum   = np.empty(21, dtype=np.float64)

    listtime, listM2, rr_list = [], [], []

    while Time <= par['max_time']:
        d1 = d1_const
        d4 = d4_heat if (Time >= hss and Time <= hss + hsd) else d4_norm

        # Save PRE-STEP state if needed (preserves original behavior)
        save_now = Time >= next_save_time
        if save_now:
            prev_listM = listM.copy()   # snapshot BEFORE step

        # One fused numba step: computes rates & updates listM in place
        u1 = rng.random(); u2 = rng.random()
        Tau, idx = _gillespie_step_numba(listM, Stoich,
                                         d1, d4,
                                         a1, a2, a3, a4, a5, a6, a7,
                                         h1n, h2n, h3n, h4n, h5n,
                                         c1, c2, c3, c4, d3,
                                         Decay1, Decay2, Decay3, Decay4, Decay5, Decay6, Decay7, Decay8,
                                         leakage_A1, leakage_A2, leakage_B, leakage_HSPR,
                                         n, u1, u2, rates, cum)
        if idx < 0:
            break

        # Now record the PRE-STEP snapshot
        if save_now:
            next_save_time += par['save_period']
            listtime.append(Time)
            listM2.append(prev_listM)
            rr_list.append(rates.copy())

        # Progress print
        if Time >= next_print_time:
            next_print_time += 100.0
            print(f"it: {iteration},  Progress: {Time}, listM {listM}", end='\r', flush=True)

        Time += Tau

    return listtime, listM2, rr_list


def SA_score(results):
    '''
    In current version - we minimise score, so maybe MMP and HSFA1, which should be low throughout - can be returned
    NOTE: we are only caring for the free MMP and HDSFA1, so not those bound in complex
    '''
    SA_score = 0.
    SA_score_MMP_nohs = 0.
    SA_score_MMP_hs = 0.
    SA_score_A1_nohs = 0.
    SA_score_A1_hs = 0.
    # results has par['numberofiteration'] entries
    for i, (ltime, ldata, lrr) in enumerate(results):
        ldata = np.array(ldata).transpose()
        # find heat shock beginning-end
        values = np.array([par['hss'], par['hss'] + par['hsd']])
        idxs = np.searchsorted(ltime, values, side="left")

        # MMP
        l_MMP_nohs = np.concatenate((ldata[3][:idxs[0]], ldata[3][idxs[1]:]))
        l_MMP_hs = ldata[3][idxs[0]:idxs[1]]
        SA_score_MMP_nohs += np.mean(l_MMP_nohs)
        SA_score_MMP_hs  += np.mean(l_MMP_hs)

        # HSFA1
        l_A1_nohs = np.concatenate((ldata[0][:idxs[0]], ldata[0][idxs[1]:]))
        l_A1_hs   = ldata[0][idxs[0]:idxs[1]]
        SA_score_A1_nohs += np.mean(l_A1_nohs)
        SA_score_A1_hs   += np.mean(l_A1_hs)

    SA_score = SA_score_MMP_nohs + SA_score_MMP_hs + SA_score_A1_nohs + SA_score_A1_hs

    print('SA_score_MMP_nohs:', SA_score_MMP_nohs,
          ', SA_score_MMP_hs: ', SA_score_MMP_hs,
          ', SA_score_A1_nohs: ', SA_score_A1_nohs,
          ', SA_score_A1_hs', SA_score_A1_hs)
    print('SA_score:', SA_score)

    return SA_score

def MutateMe(val, maxv, minv, factor=1.):
    val += factor * random.uniform(-1., 1.)
    if (val > maxv): val = maxv
    elif (val < minv): val = minv
    return val

def MutateParameters(param_dict):
    param_dict['a1'] = MutateMe(param_dict['a1'], 1, 30, 2.)
    param_dict['a2'] = MutateMe(param_dict['a2'], 10, 200, 10.)
    param_dict['a5'] = MutateMe(param_dict['a5'], 1, 30, 2.)
    param_dict['a6'] = MutateMe(param_dict['a6'], 0.01, 1.0, 0.05)
    param_dict['h1'] = MutateMe(param_dict['h1'], 0.1, 50.0, 5.)
    param_dict['h2'] = MutateMe(param_dict['h2'], 0.1, 50.0, 5.)
    param_dict['h5'] = MutateMe(param_dict['h5'], 0.1, 50.0, 5.)
    param_dict['c1'] = MutateMe(param_dict['c1'], 5., 30.0, 2.)
    param_dict['c3'] = MutateMe(param_dict['c3'], 1., 6.0, .1)
    param_dict['d1'] = MutateMe(param_dict['d1'], 0.01, 1.0, 0.05)
    param_dict['d3'] = MutateMe(param_dict['d3'], 0.01, 1.0, 0.05)
    param_dict['hillcoeff'] = random.randint(1, 3)
    return param_dict

def SaveData(round_of_SA):
    output_filename = par['despath'] + '/HSPR_output_SA' + str(round_of_SA) + '.txt'
    print('Output filename: ', output_filename)
    with open(output_filename, 'w') as fout:
        labels = ['HSFA1', 'free_HSP70', 'C_HSFA1_HSP70', 'misfolded_prot', 'folded_prot', 'C_HSP70_misfprot', 'HSFA2', 'HSFB']
        labels += ['rr' + str(i) for i in range(len(results[0][2][0]))]
        if round_of_SA == 0:
            fout.write('Iteration Time')
            for l in labels:
                fout.write(' ' + l)
            fout.write('\n')
        for iteration, (ltime, ldata, lrr) in enumerate(results):
            for t, data, rr in zip(ltime, ldata, lrr):
                fout.write(str(iteration) + ' ' + str(t))
                for d in data:
                    fout.write(' ' + str(d))
                for r in rr:
                    fout.write(' ' + str(r))
                fout.write('\n')

def SaveParameters(par):
    output_filename = par['despath'] + '/HSPR_parameters.txt'
    print('Parameters filename: ', output_filename)
    with open(output_filename, 'w') as fout:
        for key, val in par.items():
            if key == '_prepared_consts':
                continue  # skip internal cache
            fout.write(f'{key}={val}\n')

###############################################################
######################## THIS IS MAIN  ########################
###############################################################
if __name__ == "__main__":
    par = InitialisePar()  # empty initialises par
    par = ReadCommandLine(sys.argv, par)   # gives value via command line - CHECKS THAT COMMANDS ARE CORRECT

    # Spawn a few processes to run gillespie in parallel
    par['nr_processes'] = par['numberofiteration'] if par['numberofiteration'] < os.cpu_count() - 1 else os.cpu_count() - 1
    n_processes = par['nr_processes']

    dresults = {}
    
    # print()
    # print("Warning, we are assuming n=2, and calculate HSFA1*(HSFA1-1)")
    # print()
    
    # ---- RUN SIMULATIONS WITHOUT SA ---- #
    if par['nr_rounds_of_SA'] == 1:
        # --- PROFILING OPTION ---- #
        ProfileOn = False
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
        # --- NORMAL OPTION ---- #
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
        par_SA_prev = copy.deepcopy(par)
        par_SA_current = copy.deepcopy(par)
        temperature = par['init_temperature']

        for round_of_SA in range(par['nr_rounds_of_SA']):
            print('\n\n Round of SA:', round_of_SA, '\n')
            print("before actually going: ", par['nr_processes'])
            with Pool(processes=n_processes) as pool:
                results = pool.map(partial(gillespie, par_SA_current), range(par_SA_current['numberofiteration']))
            sa_score = SA_score(results)
            Delta_sa_score = sa_score - prev_sa_score
            if Delta_sa_score <= 0. or random.random() < math.exp(-Delta_sa_score / temperature):
                print(sa_score, "<", prev_sa_score, ': therefore we accept (maybe also because random)')
                # accept
                par_SA_prev = copy.deepcopy(par_SA_current)
                prev_sa_score = sa_score
                dresults[round_of_SA] = {}
                dresults[round_of_SA]['SA_score'] = sa_score
                dresults[round_of_SA]['par'] = copy.deepcopy(par_SA_current)
                dresults[round_of_SA]['data'] = results[:]

                with open(par['despath_file'], 'a') as fpar:
                    fpar.write(f'round_of_SA:{round_of_SA} SA_score:{sa_score}\n')
                    for key, val in par_SA_current.items():
                        if key == '_prepared_consts':
                            continue  # avoid dumping internal cache
                        fpar.write(f'{key}={val}\n')

            else:
                # reject
                print(sa_score, ">", prev_sa_score, ': therefore we do not accept')
                par_SA_current = par_SA_prev
            par_SA_current = MutateParameters(par_SA_current)
            temperature *= 0.9

            # save simulation data
            SaveData(round_of_SA)

    print("Done")
