#%load_ext autoreload
#%autoreload 2
from itertools import *
import numpy as np
from math import log, exp, sqrt
from pprint import pprint
from gurobipy import *
from functools import *
from scipy.stats.mstats import gmean
from scipy.stats import entropy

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

# alpha = 30
# nice combinations: 
#   u=0  0.05
#   u=2  0.01   (-1 to 0.3), three groups
#   u=3  0.2   (-60 to -16), two groups
#l  u=3  0.05   (-0.19 to -0.05), two groups
#   u=4  0.1    (0 to 0.27)    
# error time python3 algo.py -i -l 4 0.2 approx input/jee100_30.pk    

# time python3 algo.py -i 6 0.2 approx input/jee100_30.pk
# time python3 algo.py -i -l 7 0.2 approx input/jee100_30.pk
# time ipython -- algo.py -n 11 3 approx input/jee100_30.pk
    
# sum of (v - position[v])
# p[i] is the user at position i, not the position of user i
def utils(p):
    global util_func, score
    n = len(p)
#    assert(is_valid(p))
    ret = [0] * len(p)
    for (i, v) in enumerate(p):
        if   util_func == 0: ret[v] = v - i
        elif util_func == 1: ret[v] = log( (v+1) / (i+1))
        elif util_func == 2: 
            k = 19   # top k + 1
            if v > k and i <= k: ret[v] = 1
            elif v <= k and i > k: ret[v] = -1
            else: ret[v] = 0
        elif util_func == 3: ret[v] = score[i] - score[v]
        elif util_func == 4: ret[v] = (n - (i + 1)) / score[v]
        elif util_func == 5: ret[v] = (v - i + (n - 1)) / score[v]
        elif util_func == 6: ret[v] = score[i] /  score[v]
        elif util_func == 7: ret[v] = score[i] / score[v]
        elif util_func == 8: ret[v] = (score[i] - score[v]) / score[v]
        elif util_func == 9: ret[v] = log( (v+1) / (i+1)) / score[v]
        elif util_func == 10: ret[v] = (np.max(score) - score[v])
        elif util_func == 11: ret[v] = np.log (score[v] / score[i]) / score[v] #    to maximize -R[u] log(R[u] / R[i])
    return np.array(ret)

def cum_util(sols, weights=None):
    if weights is None: weights=np.ones(len(sols))
    u = np.array(list(map(utils, sols)))
    return u.T.dot(weights)

def good_order(w):
    #users = list(np.argsort(-w))
#    w = np.array(w) / score

    # Improvement: sort by decreasing weight, but break ties in favor of low-relevance (high-index) users
    w2 = np.flip(w)
    users = len(w) - 1 - np.argsort(-w2, kind='stable')
    for i in range(1, len(users) ):
        assert w[ users[i] ] < w[ users[i - 1] ] or w[ users[i] ] == w[ users[i-1] ] and users[i] < users[i - 1]
    return users

def oracle(w):
    n = len(w)

    users = good_order(w)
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
    #assert(is_valid(perm))
    return np.array(perm)

def use_multiplicity(sols):
    dif_sols = list(set(map(tuple, sols)))
    sols_ids = [ dif_sols.index(tuple(S)) for S in sols ]
    times = np.bincount(sols_ids)
    g = reduce(gcd, times)
    times = np.array(times) / g
#    print("gcd =", g, "sumtimes =", np.sum(times))
#    print([utils(S) for S in dif_sols])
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

def large_lp2(sols, verbose=True):
    sols = [ (np.array(p), utils(p))  for p in sols ]
#    print("\n======================================================================================")
#    print("Using only %i sols" % len(sols))

    indices = range(len(sols))

    known_sat = [-GRB.INFINITY] * len(U)
    last = None
    iteration = 0
    old_sum = 0
    old_num = 0
    while True:
        iteration = iteration + 1

        model = Model()
        model.setParam("OutputFlag", False)

        bound = model.addVar(vtype=GRB.CONTINUOUS, lb=-GRB.INFINITY, name="bound")
        p = model.addVars(len(indices), lb=0, vtype=GRB.CONTINUOUS, name="p")
        model.update()

        constr_sum = model.addConstr(quicksum(p[i] for i in indices) == 1, name = "sumprob")
        constr = [0] * len(U)
        done = True
        known = []
        for u in U:
            if known_sat[u] <= -GRB.INFINITY:
                constr[u] = model.addConstr(quicksum(p[i] * sols[i][1][u] for i in indices) >= bound, name = "user%i" %u)
#                print("sat[%i] >= bound" % u)
                done = False
            else:
                known.append(u)
#                constr[u] = model.addConstr(quicksum(p[i] * sols[i][1][u] for i in indices) >= known_sat[u], name = "user%i" %u)
#                print("sat[%i] = %lf" % (u, known_sat[u]))

        if done: break
        print("known =", known, [ known_sat[u] for u in known ])
        new_sum = sum(known_sat[u] for u in known)
        new_num = len(known)
        if new_num != old_num: print("sum =", new_sum, "old_sum =", old_sum, "dif =", new_sum - old_sum, "ratio =", (new_sum-old_sum)/(new_num-old_num))
        old_sum = new_sum
        old_num = new_num
        model.addConstr( quicksum( quicksum(p[i] * sols[i][1][u] for i in indices) for u in known) >= sum(known_sat[u] for u in known))

        model.modelSense = GRB.MAXIMIZE
        model.setObjective(bound)

        model.optimize()
        if model.status != GRB.OPTIMAL: print("status =", model.status)
        value = bound.x
        if iteration <= 9 or iteration % 20 == 10: print("iteration =", iteration, "value =", value, approx2(value, 1000))

        coef = np.array([p[j].x for j in indices])
        perms = coef.nonzero()[0]
        last = [ (coef[p], sols[p][0]) for p in perms ]

#        print(constr_sum.Pi)
        for u in U:
            if known_sat[u] <= -GRB.INFINITY and constr[u].Pi != 0:
#                print("new", u, constr[u].Pi)
                known_sat[u] = value
#        print("=========================")
#    print(last)
#    print(known_sat)
    return unzip(last)

def lorenz_lp(sols):
    sols = [ (np.array(p), utils(p))  for p in sols ]
#    print("\n======================================================================================")
#    print("Using only %i sols" % len(sols))
    indices = range(len(sols))

    known_sat = [-GRB.INFINITY] * len(U)
    last = None

    summary = []
    for num_r in range(1, n + 1):
        model = Model()
        model.setParam("OutputFlag", False)
        p = model.addVars(len(sols), lb=0, vtype=GRB.CONTINUOUS, name="p")
        t = model.addVar(vtype=GRB.CONTINUOUS, lb=-GRB.INFINITY, name="bound")
        y = model.addVars(U, lb=0, vtype=GRB.CONTINUOUS, name="p")
        model.update()

        constr_sum = model.addConstr(quicksum(p[i] for i in indices) == 1, name = "sumprob")
        constr = [0] * len(U)
        done = True
        for u in U:
            constr[u] = model.addConstr(quicksum(p[i] * sols[i][1][u] for i in indices) + y[u] >= t, name = "user%i" %u)

        model.modelSense = GRB.MAXIMIZE
        model.setObjective(num_r * t - quicksum(y[i] for i in U))

        model.optimize()
        value = model.objVal
        print("num_r =", num_r, "value =", value, approx2(value, 1000))

        coef = np.array([p[j].x for j in indices])
        perms = coef.nonzero()[0]
        r = 0
        for p in perms:
#            print("\n", coef[p], approx2(coef[p], 1000) )
#            print_perm(sols[p][0])
#            print(sols[p][1])
            r += sols[p][1] * coef[p]
#        print("final vector =", r)
#        print("sorted =", list(reversed(sorted(r))) )
#        print("value, value2 =", value, sum( sorted(r)[:num_r]) )

#        print("=========================")
        summary.append(value)

    summary = np.array(summary)
    return summary

# Find the exact maxmin-fair distribution using only solutions in Sols, by solving the explicit LP
def large_lp(sols, verbose=True):
    sols = [ (np.array(p), utils(p))  for p in sols ]
#    print("\n======================================================================================")
#    print("Using only %i sols" % len(sols))

    indices = range(len(sols))

    known_sat = [-GRB.INFINITY] * len(U)
    last = None
    accuracy = 0.001
    iteration = 0
    while True:
        iteration = iteration + 1

        model = Model()
        model.setParam("OutputFlag", True)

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
        if model.status != GRB.OPTIMAL: print("status =", model.status)
        value = bound.x
        if iteration <= 9 or iteration % 20 == 10: print("iteration =", iteration, "value =", value, approx2(value, 1000))

        coef = np.array([p[j].x for j in indices])
        perms = coef.nonzero()[0]
        last = [ (coef[p], sols[p][0]) for p in perms ]

#        print(constr_sum.Pi)
        for u in U:
            if constr[u].Pi != 0 and known_sat[u] <= -GRB.INFINITY:
#                print("new", u, constr[u].Pi)
                known_sat[u] = value - accuracy
#        print("=========================")
#    print(last)
#    print(known_sat)
    return unzip(last)

def lorenz_lp(sols):
    sols = [ (np.array(p), utils(p))  for p in sols ]
#    print("\n======================================================================================")
#    print("Using only %i sols" % len(sols))
    indices = range(len(sols))

    known_sat = [-GRB.INFINITY] * len(U)
    last = None

    summary = []
    for num_r in range(1, n + 1):
        model = Model()
        model.setParam("OutputFlag", False)
        p = model.addVars(len(sols), lb=0, vtype=GRB.CONTINUOUS, name="p")
        t = model.addVar(vtype=GRB.CONTINUOUS, lb=-GRB.INFINITY, name="bound")
        y = model.addVars(U, lb=0, vtype=GRB.CONTINUOUS, name="p")
        model.update()

        constr_sum = model.addConstr(quicksum(p[i] for i in indices) == 1, name = "sumprob")
        constr = [0] * len(U)
        done = True
        for u in U:
            constr[u] = model.addConstr(quicksum(p[i] * sols[i][1][u] for i in indices) + y[u] >= t, name = "user%i" %u)

        model.modelSense = GRB.MAXIMIZE
        model.setObjective(num_r * t - quicksum(y[i] for i in U))

        model.optimize()
        value = model.objVal
        print("num_r =", num_r, "value =", value, approx2(value, 1000))

        coef = np.array([p[j].x for j in indices])
        perms = coef.nonzero()[0]
        r = 0
        for p in perms:
#            print("\n", coef[p], approx2(coef[p], 1000) )
#            print_perm(sols[p][0])
#            print(sols[p][1])
            r += sols[p][1] * coef[p]
#        print("final vector =", r)
#        print("sorted =", list(reversed(sorted(r))) )
#        print("value, value2 =", value, sum( sorted(r)[:num_r]) )

#        print("=========================")
        summary.append(value)

    summary = np.array(summary)
    return summary

def lp_solution(sols=None):
    if sols is None: sols = find_all_sols()
    return large_lp(sols)

#####################
# Evaluation
####################
def sat_vector(sol):
    probs, sols = sol
    return cum_util(sols, probs) / np.sum(probs)

def is_better(a, b):
    # finds index of the first non matching element
    assert(len(a) == len(b))
    a = np.sort(a)
    b = np.sort(b)
    X = np.where( a != b)[0]
    if len(X) == 0: return False
    idx = X[0]
    return a[idx] > b[idx]

def lorenz_dominates(a, b):
    return is_better( np.cumsum(a), np.cumsum(b) )

def evaluate(sol, opt_sol=None, improve=True):
    print("this solution sorted    =", np.sum(sat_vector(sol)), np.sort(sat_vector(sol))[:200])
    if improve: improved = large_lp(sol[1])
    else: improved = sol
    print("improved with lp sorted =", np.sum(sat_vector(improved)), np.sort(sat_vector(improved))[:200])

    was_none = opt_sol is None
    if opt_sol is None: opt_sol = improved

    sat = sat_vector(sol)
    opt = sat_vector(opt_sol)
    print("known opt         =", np.sum(sat_vector(opt_sol)), sat_vector(opt_sol)[:200])
    print("error =", max(-np.sort(-opt) - -np.sort(-sat)) )
    print("error improved =", max(-np.sort(-opt) - -np.sort(-sat_vector(improved))) )

    if was_none or is_better(sat_vector(improved), opt):
        print("best solution improved! copying %s to %s\n" % (improved_file, sol_file))
        save_sol(sol_file, improved)

    stats.error = max(-np.sort(-opt) - -np.sort(-sat))
    stats.error_improved = max(-np.sort(-opt) - -np.sort(-sat_vector(improved)))
    stats.vector = list( sat_vector(sol) )
    stats.improved_vector = list( sat_vector(improved) )
    return improved

def unweighted():
    sols = []
    T = 0
    print("bound =", 0.2 * math.log(n) / epsilon ** 2)
    print("epsilon =", epsilon)

    lamb = np.zeros(n)
    K = []

    block = 0
    CU = 0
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
        new_w = np.zeros(n); new_w[ order[:number] ] = 1;
        w = new_w

        CU += cum_util([S])

        noK = list(set(U)-set(K))
        tau = np.min(CU/T-alpha)
        tau = min((CU/T-alpha))
        mu = sum((cum_util([S])-alpha)*w)/sum(w)
        assert tau <= mu+1e-9

        error = min
        print("iteration =", T, "diff. sols =", len(set(map(tuple, sols))), "index =", list(set(map(tuple, sols))).index(tuple(S)) )
        print("tau =", tau, "mu =", mu, "error =", mu - tau, "softmin(Tz)/T =", softmin(cum_util(sols) - alpha * T) / T)
        if opt is not None:
            print("softmin(T opt) / T =", softmin(opt - alpha, T), "diff =", softmin(opt - alpha, T) - softmin(cum_util(sols) - alpha * T) / T)
        if mu - tau <= epsilon / 2:
            print("good case, good precision", tau - epsilon)
            tau2 = min((CU/T-alpha)[noK])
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
                print("iteration =", T, "epsilon =", epsilon, "diff. sols =", len(set(map(tuple, sols))))
                print("lambda =", lamb)
                print("alpha =", alpha)
                print("w =", w, "norm w =", w / np.sum(w) * n)
                print("S =", S)
                print("dif sol #=", list(set(map(tuple, sols))).index(tuple(S)))
#                print("current =")
#                pprint(use_multiplicity(sols))
                print("avg utils =", cum_util(sols) / T)

                v = -np.sort(-cum_util(sols) / T)
                if opt is not None:
                    print("opt =", opt)
                    print("sorted       opt =", -np.sort(-opt))
                    print("diff with opt =", opt - v)
                    print("diff2 with opt =", -np.sort(-opt) - -np.sort(-v))
                    print("sorted diff with opt =", opt - v, max(opt - v), max(-np.sort(-opt) - -np.sort(-v)) )
                    print("sum(utils) = %lf sorted avg utils =" % np.sum(v), v )

                print("mu =", mu, "tau =", tau, "error =", tau - mu)
                print("softmin =", softmin(cum_util(sols) - alpha * T) / T)
                print("block =", block, "Kprime =", Kprime)
            K = list(set(K).union( set(Kprime) ))

    stats.iterations = len(sols)
    stats.num_dif = len(set(map(tuple, sols)))
    standard = unzip( use_multiplicity(sols) )
    return standard


###################
# Code
###################
def approx():
    print("bound =", 0.2 * math.log(n) / epsilon ** 2)
    print("epsilon =", epsilon)

    lamb = np.zeros(n)
    K = []

    block = 0
    CU = 0

    sols = []
    weights = []
    itern = 0
    stupid_its = 0
    T = 0
    bounds = []  # dual w, upper bound, lower bound achieved
    while len(K) != n:
        alpha = np.copy(lamb)
        alpha[K] = alpha[K] - epsilon

        w = np.exp(-epsilon / 2 * (cum_util(sols, weights) - alpha * T) )
        if (T == 0): w = -np.arange(n)   # force the first solution to be the best deterministic
        S = oracle(w)

        t = 1.0 / np.abs(cum_util([S], [1])-alpha).max()
        t /= 2

        sols.append(S)
        weights.append(t)
        T = np.sum(weights)
        itern += 1
        if len(sols) > 1 and all(sols[-2] == S):
            print("same S! step is too small")
            stupid_its += 1

        # Magic optimization
        order = good_order(w)
        X = (cum_util([S], [1])-alpha)[order]
        number = 1 + np.argmin( np.cumsum(X)/range(1, len(X) + 1) )
        new_w = np.zeros(n); new_w[ order[:number] ] = 1;
#        new_w *= score
        w = new_w

        CU += cum_util([S], [t])
       # CU = cum_util(sols, weights)
        #assert all( CU == cum_util(sols, weights) )

        noK = list(set(U)-set(K))
        tau = np.min(CU/T-alpha)
        tau = min((CU/T-alpha))
        mu = sum((cum_util([S], [1])-alpha)*w)/sum(w)
        assert tau <= mu+1e-9

        #softmin(cum_util(sols) - alpha * T) / T
        #obj = softmin(cum_util(sols) / T - alpha)
        #A=cum_util(sols)/T-alpha

        if itern % 100 == 1:
            print("t =", t)
            print("iteration =", itern, T, "diff. sols =", len(set(map(tuple, sols))), "index =", list(set(map(tuple, sols))).index(tuple(S)) )
            print("sum(utils) = %lf sorted avg utils =" % np.sum(cum_util(sols, weights) / T), np.sort(cum_util(sols, weights) / T))
            print("tau =", tau, "mu =", mu, "error =", mu - tau, "softmin(Tz)/T =", softmin(epsilon/2 * (cum_util(sols) - alpha * T) / T))
            if opt is not None: print("softmin(T opt) / T =", softmin(opt - alpha, T), "diff =", softmin(epsilon/2*(opt - alpha), T) - softmin(epsilon/2*(cum_util(sols) - alpha * T)) / T)
        if mu - tau <= epsilon / 4:
            print("good case, good precision", tau - epsilon)
            tau2 = min((CU/T-alpha)[noK])
            for u in noK: lamb[u] = lamb[u] + tau2
        elif tau >= epsilon:
            print("good case, large tau", tau, tau-epsilon)
            for u in noK: lamb[u] = lamb[u] + tau

        if mu - tau <= epsilon / 4:
            bounds.append((list(w), tau, mu))
            V = cum_util(sols, weights)/T-lamb-(epsilon/2)      # good but not precise?

            Kprime = np.where(V <= 0)[0]
            block = block + 1
            if len(set(K).union( set(Kprime) )) > len(K):
                print()
                print("iteration =", itern, "epsilon =", epsilon, "diff. sols =", len(set(map(tuple, sols))))
                print("lambda =", lamb)
#                print("alpha =", alpha)
#                print("w =", w, "norm w =", w / np.sum(w) * n)
#                print("S =", S)
                print("dif sol #=", list(set(map(tuple, sols))).index(tuple(S)))
#                print("current =")
#                pprint(use_multiplicity(sols))
                print("sorted avg utils =", -np.sort(cum_util(sols, weights) / T))

                v = -np.sort(-cum_util(sols, weights) / T)
                if opt is not None:
#                    print("opt =", opt)
#                    print("sorted       opt =", -np.sort(-opt))
#                    print("diff with opt =", opt - v)
#                    print("diff2 with opt =", -np.sort(-opt) - -np.sort(-v))
#                    print("sorted diff with opt =", opt - v, max(opt - v), max(-np.sort(-opt) - -np.sort(-v)) )
#                    print("sorted avg utils =", v )
                    print("sorted diff with opt =", max(opt - v), max(-np.sort(-opt) - -np.sort(-v)) )

                print("mu =", mu, "tau =", tau, "error =", tau - mu)
                print("softmin =", softmin(cum_util(sols, weights) - alpha * T) / T)
                print("block =", block, "Kprime =", Kprime)
            K = list(set(K).union( set(Kprime) ))

    weights = np.array(weights) / sum(weights)
    stats.iterations = len(sols)
    stats.num_dif = len(set(map(tuple, sols)))
    stats.bounds = bounds
    return weights, sols

    d = dict()
    for (p, S) in zip(weights, sols):
        S = tuple(S)
        d[S] = d.get(S, 0) + p
    standard = unzip([ (v, np.array(k) ) for k, v in sorted(d.items(), key=lambda item: -item[1])])                                                                                                                                                                
def slow():
    print("bound =", 0.2 * math.log(n) / epsilon ** 2)
    print("epsilon =", epsilon)

    lamb = np.zeros(n)
    K = []

    block = 0
    CU = 0

    sols = []
    weights = []
    itern = 0
    stupid_its = 0
    T = 0
    bounds = []  # dual w, upper bound, lower bound achieved
    while len(K) != n:
        alpha = np.copy(lamb)
        alpha[K] = alpha[K] - epsilon

        w = np.exp(-epsilon / 2 * (cum_util(sols, weights) - alpha * T) )
        if (T == 0): w = -np.arange(n)   # force the first solution to be the best deterministic
        S = oracle(w)

        t = 1.0 / np.abs(cum_util([S], [1])-alpha).max()
        t /= 2

        sols.append(S)
        weights.append(t)
        T = np.sum(weights)
        itern += 1
        if len(sols) > 1 and all(sols[-2] == S):
            print("same S! step is too small")
            stupid_its += 1

        # Magic optimization
#        order = good_order(w)
#        X = (cum_util([S], [1])-alpha)[order]
#        number = 1 + np.argmin( np.cumsum(X)/range(1, len(X) + 1) )
#        new_w = np.zeros(n); new_w[ order[:number] ] = 1;
#        new_w *= score
#        w = new_w

        CU += cum_util([S], [t])
       # CU = cum_util(sols, weights)
        #assert all( CU == cum_util(sols, weights) )

        noK = list(set(U)-set(K))
        tau = np.min(CU/T-alpha)
        tau = min((CU/T-alpha))
        mu = sum((cum_util([S], [1])-alpha)*w)/sum(w)
        assert tau <= mu+1e-9

        #softmin(cum_util(sols) - alpha * T) / T
        #obj = softmin(cum_util(sols) / T - alpha)
        #A=cum_util(sols)/T-alpha

        if itern % 100 == 1:
            print("t =", t)
            print("iteration =", itern, T, "diff. sols =", len(set(map(tuple, sols))), "index =", list(set(map(tuple, sols))).index(tuple(S)) )
            print("sum(utils) = %lf sorted avg utils =" % np.sum(cum_util(sols, weights) / T), np.sort(cum_util(sols, weights) / T))
            print("tau =", tau, "mu =", mu, "error =", mu - tau, "softmin(Tz)/T =", softmin(epsilon/2 * (cum_util(sols) - alpha * T) / T))
            if opt is not None: print("softmin(T opt) / T =", softmin(opt - alpha, T), "diff =", softmin(epsilon/2*(opt - alpha), T) - softmin(epsilon/2*(cum_util(sols) - alpha * T)) / T)
        if mu - tau <= epsilon / 4:
            print("good case, good precision", tau - epsilon)
            tau2 = min((CU/T-alpha)[noK])
            for u in noK: lamb[u] = lamb[u] + tau2
        elif tau >= epsilon:
            print("good case, large tau", tau, tau-epsilon)
            for u in noK: lamb[u] = lamb[u] + tau

        if mu - tau <= epsilon / 4:
            bounds.append((list(w), tau, mu))
            V = cum_util(sols, weights)/T-lamb-(epsilon/2)      # good but not precise?

            Kprime = np.where(V <= 0)[0]
            block = block + 1
            if len(set(K).union( set(Kprime) )) > len(K):
                print()
                print("iteration =", itern, "epsilon =", epsilon, "diff. sols =", len(set(map(tuple, sols))))
                print("lambda =", lamb)
#                print("alpha =", alpha)
#                print("w =", w, "norm w =", w / np.sum(w) * n)
#                print("S =", S)
                print("dif sol #=", list(set(map(tuple, sols))).index(tuple(S)))
#                print("current =")
#                pprint(use_multiplicity(sols))
                print("sorted avg utils =", -np.sort(cum_util(sols, weights) / T))

                v = -np.sort(-cum_util(sols, weights) / T)
                if opt is not None:
#                    print("opt =", opt)
#                    print("sorted       opt =", -np.sort(-opt))
#                    print("diff with opt =", opt - v)
#                    print("diff2 with opt =", -np.sort(-opt) - -np.sort(-v))
#                    print("sorted diff with opt =", opt - v, max(opt - v), max(-np.sort(-opt) - -np.sort(-v)) )
#                    print("sorted avg utils =", v )
                    print("sorted diff with opt =", max(opt - v), max(-np.sort(-opt) - -np.sort(-v)) )

                print("mu =", mu, "tau =", tau, "error =", tau - mu)
                print("softmin =", softmin(cum_util(sols, weights) - alpha * T) / T)
                print("block =", block, "Kprime =", Kprime)
            K = list(set(K).union( set(Kprime) ))

    weights = np.array(weights) / sum(weights)
    stats.iterations = len(sols)
    stats.num_dif = len(set(map(tuple, sols)))
    stats.bounds = bounds
    return weights, sols


def current():
    print("bound =", 0.2 * math.log(n) / epsilon ** 2)
    print("epsilon =", epsilon)

    lamb = np.zeros(n)
    K = []

    block = 0

    sols = []
    weights = []
    itern = 0
    stupid_its = 0
    T = 0
    bounds = []  # dual w, upper bound, lower bound achieved
    while len(K) != n:
        alpha = np.copy(lamb)
        alpha[K] = alpha[K] - epsilon

        w = np.exp(-epsilon / 2 * (cum_util(sols, weights) - alpha * T) )
        if (T == 0): w = -np.arange(n)   # force the first solution to be the best deterministic
        S = oracle(w)

        t = 1.0 / np.abs(cum_util([S], [1])-alpha).max()    # correct
        t /= 2

        sols.append(S)
        weights.append(t)
        T = np.sum(weights)
        itern += 1
        if len(sols) > 1 and all(sols[-2] == S):
            print("same S! step is too small")
            stupid_its += 1

        # Use LP to improve
        if False and itern % 10 == 0 and len(sols) > 0: 
            keys = list(map(tuple, sols))
            weights, sols = map(list, large_lp(sols))
            keys2 = list(map(tuple, sols))
            for k in set(keys) - set(keys2):
                sols.append(list(k))
                weights.append(0)
#        print(np.sort(cum_util(sols, weights))[:10])

        # Magic optimization
        order = np.argsort(-w)
        X = (cum_util([S], [1])-alpha)[order]
        number = 1 + np.argmin( np.cumsum(X)/range(1, len(X) + 1) )
        new_w = np.zeros(n); new_w[ order[:number] ] = 1;
        w = new_w

        CU = cum_util(sols, weights)
        #assert all( CU == cum_util(sols, weights) )

        noK = list(set(U)-set(K))
        tau = np.min(CU/T-alpha)
        tau = min((CU/T-alpha))
        mu = sum((cum_util([S], [1])-alpha)*w)/sum(w)
        assert tau <= mu+1e-9

        #softmin(cum_util(sols) - alpha * T) / T
        #obj = softmin(cum_util(sols) / T - alpha)
        #A=cum_util(sols)/T-alpha

        if itern % 100 == 1:
            print("t =", t)
            print("iteration =", itern, T, "diff. sols =", len(set(map(tuple, sols))), "index =", list(set(map(tuple, sols))).index(tuple(S)) )
            print("sorted avg utils =", np.sort(cum_util(sols, weights) / T))
            print("tau =", tau, "mu =", mu, "error =", mu - tau, "softmin(Tz)/T =", softmin(epsilon/2 * (cum_util(sols) - alpha * T) / T))
            if opt is not None: print("softmin(T opt) / T =", softmin(opt - alpha, T), "diff =", softmin(epsilon/2*(opt - alpha), T) - softmin(epsilon/2*(cum_util(sols) - alpha * T)) / T)
        if mu - tau <= epsilon / 4:
            print("good case, good precision", tau - epsilon)
            tau2 = min((CU/T-alpha)[noK])
            for u in noK: lamb[u] = lamb[u] + tau2
        elif tau >= epsilon:
            print("good case, large tau", tau, tau-epsilon)
            for u in noK: lamb[u] = lamb[u] + tau

        if mu - tau <= epsilon / 4:
            weights, sols = map(list, large_lp(sols))
            T = sum(weights)
            tau3 = np.min(cum_util(sols, weights) /T - alpha)
#            for u in noK: lamb[u] = lamb[u] + tau3 - tau2
            print("new_tau =", tau3, "new error =", mu - tau3)

            V = cum_util(sols, weights)/T-lamb-(epsilon/2)      # good but not precise?

            Kprime = np.where(V <= 0)[0]
            block = block + 1
            if len(set(K).union( set(Kprime) )) > len(K):
                print()
                print("iteration =", itern, "epsilon =", epsilon, "diff. sols =", len(set(map(tuple, sols))))
                print("lambda =", lamb)
                print("alpha =", alpha)
                print("w =", w, "norm w =", w / np.sum(w) * n)
                print("S =", S)
#                print("dif sol #=", list(set(map(tuple, sols))).index(tuple(S)))
#                print("current =")
#                pprint(use_multiplicity(sols))
                print("avg utils =", cum_util(sols, weights) / T)

                v = -np.sort(-cum_util(sols, weights) / T)
                if opt is not None:
                    print("opt =", opt)
                    print("sorted       opt =", -np.sort(-opt))
                    print("diff with opt =", opt - v)
                    print("diff2 with opt =", -np.sort(-opt) - -np.sort(-v))
                    print("sorted diff with opt =", opt - v, max(opt - v), max(-np.sort(-opt) - -np.sort(-v)) )
                    print("sorted avg utils =", v )

                print("mu =", mu, "tau =", tau, "error =", tau - mu)
                print("softmin =", softmin(cum_util(sols, weights) - alpha * T) / T)
                print("block =", block, "Kprime =", Kprime)
            K = list(set(K).union( set(Kprime) ))

    stats.iterations = len(sols)
    sols = large_lp(sols)
    stats.num_dif = len(sols[1])
    return sols

#    stats.iterations = itern
#    stats.num_dif = len(set(map(tuple, sols)))
#    standard = unzip( use_multiplicity(sols) )
    return standard

import subprocess

def fast():
    commandline = './fast option1 option2 ....'
    command = split(commandline)

    assert util_func == 0
    P = -np.arange(n)
    Q = -np.arange(n)
    T = np.zeros(n) + 1

    process = Popen(command, stdin=PIPE, stdout=PIPE, stderr=PIPE)
    output = process.stdin
#    output = open("input.txt", "wb")
    output.write( ("%i %i %lf\n" % (n, groups, epsilon) ).encode() )
    for x in sex:
        output.write( ("%i\n" % x).encode() )
    for g in range(groups):
        for x in limits[g]:
            output.write( ("%i\n" % x).encode() )
    for x in P:
        output.write( ("%lf\n" % x).encode() )
    for x in Q:
        output.write( ("%lf\n" % x).encode() )
    for x in T:
        output.write( ("%lf\n" % x).encode() )

    print(process.communicate())
    sys.exit(1)










####################
# Test
####################
import os.path
import time

# Best deterministic
def deterministic():    
    S = oracle(-np.arange(n))
    stats.iterations = 1
    return [1], [S]

# worst possible, gives more weight to the worst users    
def other():    
    S = oracle(np.arange(n))
    stats.iterations = 1
    return [1], [S]


def modified_plackett_luce(score):
    n = len(score)

    assert(all(score >= 0))
    users = list(range(n))
    num = np.zeros(groups)
    perm = []
    for i in range(n):
        best = -1
        # Pick a user with probability proportional to its value as long as it can be placed at position i
        while True:
            u = random.choice(users, p=score/np.sum(score))
            if num[ sex[u] ] < limits[sex[u]][i]:
                best = u
                break
        assert best >= 0
        score[best] = 0
        num[ sex[best] ] += 1

        # Keep order but remove best
        users = [ u for u in users if u != best ]
        perm.append(best)

    assert(is_valid(perm))
    return np.array(perm)


####################
# Test
####################
import os.path
import time
from subprocess import *
from shlex import split

def prepare(input_name, _util_func, _epsilon, method):
    global sex, limits, groups, n, U, stats, util_func, opt, epsilon, opt_sol, improved_file, score
    global stats, call, input_file, sol_file, output_file, stats_file, score_file
    util_func = _util_func
    epsilon = _epsilon

    output = "output/" + stats.options

    input_file = "input/" + input_name
    sol_file = "input/sol_f%i_%s" % (util_func, input_name)
    output_file = "%ssol_%s_f%i_e%i_%s" % (output, method, util_func, epsilon * 1e4, input_name)
    improved_file = "%simproved_sol_%s_f%i_e%i_%s" % (output, method, util_func, epsilon * 1e4, input_name)
    stats_file = "%sstats_%s_f%i_e%i_%s" % (output, method, util_func, epsilon * 1e4, input_name)
    a = input_name.split('_')[0] + '.pk'
    score_file = "input/scores_%s" % (a)

    print(input_file, sol_file, output_file, stats_file, score_file)

    if method == "unweighted": call = unweighted
    if method == "current": call = current
    if method == "approx": call = approx
    if method == "deterministic": call = deterministic
    if method == "slow": call = slow
    if method == "fast": call = fast

    stats.input_file = input_file
    stats.sol_fol = sol_file
    stats.output_file = output_file
    stats.stats_file = stats_file
    stats.score_file = score_file
    stats.epsilon = epsilon
    stats.util_func = util_func
    stats.method = method

    # Load input
    sex, limits = load_data("input/" + input_name)
    n = len(sex); U = range(n); groups = int(max(sex)) + 1
    print(n, limits.shape)

    # Load scores (if any)
    if os.path.exists(score_file):
        with open(score_file, "rb") as f:
            score = pickle.load(f)
    else:
        print("Warning! Inventing scores\n")
        assert util_func != 4
        score = np.ones(n)

    stats.n = n

    # Check that the input has a solution
    assert (np.cumsum(limits, axis=1) - (1 + np.arange(n)) >= 0).all()
    assert (np.bincount(sex) <= limits[:,-1]).all()

    # If a single solution is valid, the problem is trivial, don't bother
    assert not is_valid(U), "Trivial!"

    # Load reference solution for convenience
    opt = None
    opt_sol = None
    if os.path.exists(sol_file):
        # Load reference solution
        opt_sol = load_sol(sol_file)
    elif False:
        # Compute reference solution
        opt_sol = lp_solution()
        opt = sat_vector(opt_sol)
        save_sol(sol_file, opt_sol)

import sys
import getopt
options, args = getopt.getopt(sys.argv[1:], 'iln')

print(options)
will_improve = False
if len(args) > 1:
    scoring, epsilon, method, inp = args
    scoring = int(scoring)
    epsilon = float(epsilon)
    inp = os.path.basename(inp)
    if ('-i', '') in options:
        print("Will improve solution with LP")
        will_improve=True
    print("value function =", scoring, "epsilon =", epsilon, "method =", method, "file =", inp, "improve =", will_improve)

    stats = Statistics()
    stats.options = ""
    if ('-l', '') in options:
        print("Taking logs of scores")
        stats.options = "l"
    elif ('-n', '') in options:
        print("Inverting scores")
        stats.options = "n"

    prepare(inp, scoring, epsilon, method)

    if ('-l', '') in options:
        score = np.log(score)
    elif ('-n', '') in options:
        score = 1.0 / score
else:
    #prepare("test1.pk", 0, 0.01, "unweighted")
    #prepare("test1.pk", 0, 0.01, "approx")
    #prepare("test3.pk", 0, 0.2, "current")

    #prepare("test3.pk", 0, 0.1, "approx")
    #prepare("test3.pk", 0, 0.2, "unweighted")
    #prepare("test3.pk", 0, 0.2, "approx")

    #prepare("test1.pk", 0, 0.01, "deterministic")
    #prepare("jee100_10.pk", 0, 1, "current")

    #prepare("jee1000_10.pk", 0, 1, "deterministic")
#    prepare("jee1000_10.pk", 0, 10, "approx")
    #prepare("test1.pk", 0, 10, "approx")

#    prepare("jee100_30.pk", 0, 1, "current")
#    prepare("jee100_10.pk", 0, 1, "approx")
    #prepare("jee100_30.pk", 4, 0.1, "approx")
    stats = Statistics()
    stats.options = ""
    prepare("jee4_100_40.pk", 0, 0.1, "fast")
    prepare("jee4_1000_30.pk", 0, 0.1, "fast")
    will_improve = True

# Run algo
t0 = time.time(); sol = call(); t1 = time.time()
stats.time = t1 - t0

# Evaluate
save_sol(output_file, sol)
save_stats(stats_file, stats)
improved = evaluate(sol, opt_sol, improve=will_improve)
save_sol(improved_file, improved)





#print("probability, [ user at position #i ]")
#for p, S in unzip(improved): print(approx2(p, 1000), 1 + S)

if False:
    print("Checking Lorenz stuff\n")
    lorenz = lorenz_lp(sol[1])
    if opt is None: opt = sat_vector(improved)
    print("best =", np.cumsum(np.sort(opt)))
    print("lorenz =", lorenz)
    print(np.abs(np.cumsum(np.sort(opt))-lorenz).max() )
