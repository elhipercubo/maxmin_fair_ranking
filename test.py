#%load_ext autoreload
#%autoreload 2
from itertools import *
import numpy as np
from math import log, exp
from pprint import pprint
from gurobipy import *
from functools import *
from scipy.stats.mstats import gmean
from scipy.stats import entropy
import sys

from util import *

##############################
# Common stuff using data
#############################
np.set_printoptions(precision=4, threshold=10000, linewidth=150, suppress=True)

def is_valid(p):
    num = np.zeros(groups)
    for (i, v) in enumerate(p): # (position, user)
        l = sex[v]
        num[l] += 1
        if num[l] > limits[l][i]: return False
    return True

# Return probs, chosen    
def unzip(distr):    
    return tuple(zip(*distr))

# sum of (v - position[v])
# p[i] is the user at position i, not the position of user i
def utils(p):
    assert(is_valid(p))
    ret = [0] * len(p)
    for (i, v) in enumerate(p):
        if   util_func == 0: ret[v] = v - i
        elif util_func == 1: ret[v] = log( (v+1) / (i+1))
        elif util_func == 2: ret[v] = 1 if i <= 4 else 0
    return np.array(ret)

def cum_util(sols, weights=None):
    if weights is None: weights=np.ones(len(sols))
    u = np.array(list(map(utils, sols)))
    return u.T.dot(weights) 

def oracle(w):
    n = len(w)

    users = list(np.argsort(-w))
    num = np.zeros(groups)
    perm = []
    for i in range(n):
        best = -1
        # Look for the highest-weight user that can be placed at position i
        for u in users:
            if num[ sex[u] ] < limits[sex[u]][i]:
                best = u
                break
        assert best >= 0
        num[ sex[u] ] += 1

        # Keep order but remove best
        users = [ u for u in users if u != best ]
        perm.append(best)
    assert(is_valid(perm))
    return perm

def use_multiplicity(sols):
    dif_sols = list(set(map(tuple, sols)))
    sols_ids = [ dif_sols.index(tuple(S)) for S in sols ]
    times = np.bincount(sols_ids)
    g = reduce(gcd, times)
    times = np.array(times) / g
#    print("gcd =", g, "sumtimes =", np.sum(times))
    print([utils(S) for S in dif_sols])
    return list(zip(times, dif_sols))

class Statistics:
    def __init__(self):
        None

##############################
# Algo-specific functions    
##############################
def find_all_sols():    
    num_valid = 0
    maxmin_det_util = -n
    sols = []
    for p in permutations(U):
        if is_valid(p):
            num_valid = num_valid + 1
            m = min(utils(p))
            if m > maxmin_det_util:
#                print(p)
#                print(utils(p))
                maxmin_det = p
                maxmin_det_util = m
            #sols.append((np.array(p), utils(p)))
            sols.append(p)
    print("optimal deterministic:", maxmin_det, "value =", maxmin_det_util)
    print("valid solutions:", num_valid)
    return sols

# Find the exact maxmin-fair distribution using only solutions in Sols, by solving the explicit LP
def large_lp(sols):
    sols = [ (np.array(p), utils(p))  for p in sols ]
    print("\n======================================================================================")
    print("Using only %i sols" % len(sols))
    indices = range(len(sols))

    known_sat = [-GRB.INFINITY] * len(U)
    last = None
    while True:
        model = Model()
        model.setParam("OutputFlag", False)

        bound = model.addVar(vtype=GRB.CONTINUOUS, lb=-GRB.INFINITY, name="bound")
        p = model.addVars(len(indices), lb=0, vtype=GRB.CONTINUOUS, name="p")
        model.update()

        constr_sum = model.addConstr(quicksum(p[i] for i in indices) == 1, name = "sumprob")
        constr = [0] * len(U)
        done = True
        for u in U:
            if known_sat[u] <= -GRB.INFINITY:
                constr[u] = model.addConstr(quicksum(p[i] * sols[i][1][u] for i in indices) >= bound, name = "user%i" %u)
#                print("sat[%i] >= bound" % u)
                done = False
            else:
                constr[u] = model.addConstr(quicksum(p[i] * sols[i][1][u] for i in indices) >= known_sat[u], name = "user%i" %u)
#                print("sat[%i] = %lf" % (u, known_sat[u]))

        if done: break

        model.modelSense = GRB.MAXIMIZE
        model.setObjective(bound)

        model.optimize()
        value = bound.x
        print("value =", value, approx2(value, 1000))

        coef = np.array([p[j].x for j in indices])
        perms = coef.nonzero()[0]
        last = [ (coef[p], sols[p][0]) for p in perms ]

        print(constr_sum.Pi)
        for u in U:
            if constr[u].Pi != 0 and known_sat[u] <= -GRB.INFINITY:
                print("new", u, constr[u].Pi)
                known_sat[u] = value
        print("=========================")
    print(last)
    print(known_sat)
    return unzip(last)

def lp_solution(sols=None):    
    if sols is None: sols = find_all_sols()            
    return large_lp(sols)

#####################
# Evaluation
####################
def sat_vector(sol):
    probs, sols = sol
    return cum_util(sols, probs) / np.sum(probs)

def evaluate(sol, opt_sol):
    improved = large_lp(sol[1])
    print("this solution     =", sat_vector(sol))
    print("improved with lp  =", sat_vector(improved))
    if opt_sol is None: opt_sol = improved

    sat = sat_vector(sol)
    opt = sat_vector(opt_sol)
    print("known opt         =", sat_vector(opt_sol))
    print("error =", max(-np.sort(-opt) - -np.sort(-sat)) )
    print("error improved =", max(-np.sort(-opt) - -np.sort(-sat_vector(improved))) )

    stats.error = max(-np.sort(-opt) - -np.sort(-sat))
    stats.error_improved = max(-np.sort(-opt) - -np.sort(-sat_vector(improved))) 
    stats.vector = list( sat_vector(sol) )
    stats.improved_vector = list( sat_vector(improved) )


###################
# Code
###################
def unweighted():    
    sols = []
    T = 0
    print("bound =",  0.2 * math.log(n) / epsilon ** 2)
    print("epsilon =", epsilon)

    lamb = np.zeros(n)
    K = []

    block = 0
    while len(K) != n:
        alpha = np.copy(lamb)
        alpha[K] = alpha[K] - epsilon

        w = np.exp(-epsilon / 2 * (cum_util(sols) - alpha * T) )
        S = oracle(w)
        sols.append(S)
        T = T + 1

        # Magic optimization
        order = np.argsort(-w)
        X = (cum_util([S])-alpha)[order]
        number = 1 + np.argmin( np.cumsum(X)/range(1, len(X) + 1) )
        new_w = np.zeros(n); new_w[ order[:number] ] = 1;# new_w /= sum(new_w)
        w = new_w

        noK = list(set(U)-set(K))
        tau = np.min(cum_util(sols)/T-alpha)
        tau = min((cum_util(sols)/T-alpha)) 
        tau2 = min((cum_util(sols)/T-alpha)[noK]) 
        mu = sum((cum_util([S])-alpha)*w)/sum(w)
        assert tau <= mu+1e-9

        print(T, mu,tau,mu-tau)
        if mu - tau <= epsilon / 2:
            print("good case, good precision", tau - epsilon)
            for u in noK: lamb[u] = lamb[u] + tau2
        elif tau >= epsilon:
            print("good case, large tau", tau, tau-epsilon)
            for u in noK: lamb[u] = lamb[u] + tau

        if mu - tau <= epsilon / 2:
            V = cum_util(sols)/T-lamb-(epsilon/2)      # good but not precise?

            Kprime = np.where(V <= 0)[0]
            block = block + 1
            if len(set(K).union( set(Kprime) )) > len(K):
                print()
                print("iteration =", T, "epsilon =", epsilon)
                print("diff. sols =", len(set(map(tuple, sols))))
                print("lambda =", lamb)
                print("alpha =", alpha)
                print("w =", w, "norm w =", w / np.sum(w) * n)
                print("S =", S)
                print("dif sol #=", list(set(map(tuple, sols))).index(tuple(S)))
                print("utils(S) =", utils(S))
#                print("current =")
#                pprint(use_multiplicity(sols))
                print("cum_utils =", cum_util(sols))
                print("avg utils =", cum_util(sols) / T)

                v = -np.sort(-cum_util(sols) / T)
                print("opt =", opt)
                print("sorted       opt =", -np.sort(-opt))
                print("sorted avg utils =", v )
                print("diff with opt =", opt - v)
                print("diff2 with opt =", -np.sort(-opt) - -np.sort(-v))
                print("sorted diff with opt =", opt - v, max(opt - v), max(-np.sort(-opt) - -np.sort(-v)) )

                print("tau =", tau, "tau2 =", tau2)
                print("mu =", mu)
                print("error =", mu - tau)
                print("softmin =", softmin(cum_util(sols) - alpha * T) / T)
                print("block =", block)
                print("Kprime =", Kprime)
            K = list(set(K).union( set(Kprime) ))

    stats.iterations = len(sols)
    standard = unzip( use_multiplicity(sols) )
    return standard

        
def weighted():       
    sols = []
    weights = []

    for epsilon in [ 0.01 ]:
        print("bound =",  0.2 * math.log(n) / epsilon ** 2)
        print("epsilon =", epsilon)

        lamb = np.zeros(n)
        K = []

        block = 0
        itern = 0
        T = 0
        stupid_its = 0
        while len(K) != n:
            itern = itern + 1
            alpha = np.copy(lamb)
            alpha[K] = alpha[K] - epsilon


            T = np.sum(weights)
            w = np.exp(-epsilon / 2 * (cum_util(sols, weights) - alpha * T) )
            S = oracle(w)

            t = 1.0 # unweighted but not scaled
            t = 1.0 / np.abs(cum_util([S], [1])-alpha).max()    # correct
    #        print("t =", t)

            if len(sols) > 0 and sols[-1] == S:
                print("same S! step is too small")
                stupid_its += 1

            sols.append(S)
            weights.append(t)
            T = np.sum(weights)

            # Magic optimization
            order = np.argsort(-w)
            X = (cum_util([S], [1])-alpha)[order]
            number = 1 + np.argmin( np.cumsum(X)/range(1, len(X) + 1) )
            new_w = np.zeros(n); new_w[ order[:number] ] = 1;# new_w /= sum(new_w)
            w = new_w


            noK = list(set(U)-set(K))
            tau = np.min(cum_util(sols, weights)/T-alpha)
            tau2 = min((cum_util(sols, weights)/T-alpha)[noK])

            mu = sum((cum_util([S], [1])-alpha)*w)/sum(w)
    #        print(tau, mu, mu - tau)
            assert tau <= mu+1e-9

            if mu - tau <= epsilon / 2:
                print("good case, good precision", tau - epsilon)
                for u in noK: lamb[u] = lamb[u] + tau2
            elif tau >= epsilon:
                print("good case, large tau", tau, tau-epsilon)
                for u in noK: lamb[u] = lamb[u] + tau

            if mu - tau <= epsilon / 2:
                V = cum_util(sols, weights)/T-lamb-(epsilon/2)      # good but not precise?

                Kprime = np.where(V <= 0)[0]
                block = block + 1
                if len(set(K).union( set(Kprime) )) > len(K):
                    print()
                    print("iteration =", itern, itern-stupid_its, "epsilon =", epsilon, "T =", T)
                    print("diff. sols =", len(set(map(tuple, sols))))
                    print("lambda =", lamb)
                    print("alpha =", alpha)
                    print("w =", w, "norm w =", w / np.sum(w) * n)
                    print("S =", S)
                    print("dif sol #=", list(set(map(tuple, sols))).index(tuple(S)))
                    print("utils(S) =", utils(S))
    #                print("current =")
    #                pprint(use_multiplicity(sols))
                    print("cum_utils =", cum_util(sols, weights))
                    print("avg utils =", cum_util(sols, weights) / T)

                    v = -np.sort(-cum_util(sols, weights) / T)
                    print("sorted avg utils =", v )
                    print("diff with opt =", opt - v)
                    print("diff2 with opt =", -np.sort(-opt) - -np.sort(-v))
                    print("sorted diff with opt =", opt - v, max(opt - v), max(-np.sort(-opt) - -np.sort(-v)) )

                    print("tau =", tau, "tau2 =", tau2)
                    print("mu =", mu)
                    print("error =", mu - tau)
                    print("softmin =", softmin(cum_util(sols, weights) - alpha * T) / T)
                    print("nash (u+1) =", gmean(cum_util(sols, weights) / T + 1))
                    print("block =", block)
                    print("Kprime =", Kprime)
                K = list(set(K).union( set(Kprime) ))
    stats.iterations = itern - stupid_its
    return weights, sols















####################
# Test        
####################
import os.path
import time

def run(input_name, _util_func, _epsilon, method):
    global sex, limits, groups, n, U, stats, util_func, opt, epsilon
    util_func = _util_func
    epsilon = _epsilon

    input_file = "input/" + input_name
    sol_file = "input/sol_f%i_%s" % (util_func, input_name)
    output_file = "output/sol_%s_f%i_e%i_%s" % (method, util_func, epsilon * 1e4, input_name)
    stats_file = "output/stats_%s_f%i_e%i_%s" % (method, util_func, epsilon * 1e4, input_name)
    print(input_file, sol_file, output_file, stats_file)

    if method == "unweighted": call = unweighted
    if method == "weighted": call = weighted
    if method == "current": call = current

    stats = Statistics()
    stats.input_file = input_file
    stats.sol_fol = sol_file
    stats.output_file = output_file
    stats.stats_file = stats_file

    # Load input
    sex, limits = load_data("input/" + input_name)
    n = len(sex); U = range(n); groups = int(max(sex)) + 1
    print(n, limits.shape)

    # Load reference solution for convenience
    if os.path.exists(sol_file):
        # Load reference solution
        opt_sol = load_sol(sol_file)
        opt = sat_vector(opt_sol)
    elif True:    
        # Compute reference solution
        opt_sol = lp_solution()
        save_sol(sol_file, opt_sol)

    # Run algo
    t0 = time.time()        
    sols = call()        
    t1 = time.time()

    # Evaluate    
    print("\ntime =", t1 - t0)
    print("iterations =", stats.iterations)
    evaluate(sols, opt_sol)
    save_sol(output_file, sols)
    save_stats(stats_file, stats)

run("test1.pk", 0, 0.01, "unweighted")
