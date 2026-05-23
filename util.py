from functools import *
import numpy as np
import pickle
import fractions
import json
from math import log, exp, gcd

def check_data(sex, limits):
    sex = np.array(sex).astype(int)
    limits = np.array(limits).astype(int)
    assert limits.shape == ( np.max(sex) + 1, len(sex) )

    # Check that the input has a solution
    assert (np.cumsum(limits, axis=1) - (1 + np.arange(len(sex))) >= 0).all()
    assert (np.bincount(sex) <= limits[:,-1]).all()

# Input data. Vectors are in order of the ideal ranking
# 0 is men
def save_data(filename, sex, limits):
    print("Saving input to", filename)
    sex = np.array(sex).astype(int)
    limits = np.array(limits).astype(int)
    assert limits.shape == ( np.max(sex) + 1, len(sex) )

    # Check that the input has a solution
    assert (np.cumsum(limits, axis=1) - (1 + np.arange(len(sex))) >= 0).all()
    assert (np.bincount(sex) <= limits[:,-1]).all()

    with open(filename, 'wb') as f:
        pickle.dump( (sex, limits), f )

def load_data(filename):        
    return pickle.load( open(filename, 'rb') )

def save_sol(filename, sol):
    print("Saving solution to", filename)
    with open(filename, 'wb') as f:
        pickle.dump( sol, f )

def load_sol(filename):
    print("Loading ", filename)
    x,y= load_data(filename)
    return np.array(x) / sum(x), y

def save_stats(filename, stats):
    print("Saving stats to", filename)
    with open(filename, 'w') as f:
        json.dump(vars(stats), f)

def load_stats(filename):
    with open(filename, 'r') as f:
        return json.load(f)

# Return a rational approximation to a floating-point number
def approx2(c, maxd):
    'Fast way using continued fractions'
    return fractions.Fraction.from_float(c).limit_denominator(maxd)

def softmin2(z, M=1):
    return -log(np.exp(-M*np.array(z)).sum()) / M

# More accurate    
def softmin(z, M=1):
    y = z - z.min()
    return z.min() - log(np.exp(-M*np.array(y)).sum()) / M
