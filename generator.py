import numpy as np
import pickle

from util import save_data, load_data

sex = (0, 0, 1, 0, 0, 1, 1, 1)
limits = [ 1, 2, 2, 2, 3, 3, 100, 100 ]
#save_data("test1.pk", sex, [ limits, np.ones(len(sex)) * 100 ])
#save_data("test2.pk", sex, [ limits, limits ])

n = 100
sex = np.zeros(n)
limits = np.ones(n)*5
for i in range(2, n):
    limits[i] += 0.6 * i
for i in range(int(n * 0.2) + 1, n):
    if np.random.randint(2) == 0:
        sex[i] = 1

save_data("input/test3.pk", sex, [ limits, limits ])

n = 30
sex = np.zeros(n)
limits = np.ones(n)*5
for i in range(2, n):
    limits[i] += 0.6 * i
for i in range(int(n * 0.2) + 1, n):
    if np.random.randint(2) == 0:
        sex[i] = 1

save_data("input/test4.pk", sex, [ limits, limits ])
