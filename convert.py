import pandas as pd
import numpy as np

from util import *

np.set_printoptions(precision=4, threshold=10000, linewidth=150, suppress=True)

# Dataset from https://jumpshare.com/v/yRUSJrnw3bzGGNf0jL3A
df = pd.read_csv('input/jee2009.csv')
df = df.sort_values('mark',ascending=False)
df.set_index('REGST_NO')

top_k = 100
men = df[df["GENDER"]=="M"][:top_k]
women = df[df["GENDER"]=="F"][:top_k]
print("dif avg =", np.average(men['mark'].values)-np.average(women['mark'].values))
print("dif max =", np.max(men['mark'].values)-np.max(women['mark'].values))
#men['mark'] = men['mark']-50
df = pd.concat([men, women]).sort_values(['mark'], ascending=False)

is_female = (df['GENDER']=='F').values
scores = df['mark'].values

with open("input/scores_jee%i.pk" % top_k, "wb") as f:
    pickle.dump(scores, f)

sex = list(map(int, is_female))
n = len(sex)
for alpha in [ 0.1, 0.2, 0.3, 0.4, 0.5 ]:
    limits_men = (np.arange(n) * (1 - alpha) + 1).astype(int)
    limits_women = np.arange(n) + 1
    save_data("input/jee%s_%i.pk" % (top_k, int(alpha*100)), sex, [ limits_men, limits_women ])



df = pd.read_csv('input/jee2009.csv')
df = df.sort_values('mark',ascending=False)
df.set_index('REGST_NO')

top_k = 100
men = df[df["GENDER"]=="M"][:top_k]
women = df[df["GENDER"]=="F"][:top_k]
print("dif avg =", np.average(men['mark'].values)-np.average(women['mark'].values))
print("dif max =", np.max(men['mark'].values)-np.max(women['mark'].values))
men['mark'] = men['mark']-50
df = pd.concat([men, women]).sort_values(['mark'], ascending=False)

is_female = (df['GENDER']=='F').values
scores = df['mark'].values

with open("input/scores_jee2_%i.pk" % top_k, "wb") as f:
    pickle.dump(scores, f)

sex = list(map(int, is_female))
n = len(sex)
for alpha in [ 0.1, 0.2, 0.3, 0.4, 0.5 ]:
    limits_men = (np.arange(n) * (1 - alpha) + 1).astype(int)
    limits_women = np.arange(n) + 1
    save_data("input/jee2_%s_%i.pk" % (top_k, int(alpha*100)), sex, [ limits_men, limits_women ])











df = pd.read_csv('input/jee2009.csv')
df = df.sort_values('mark',ascending=False)
df.set_index('REGST_NO')

top_k = 1000
remove = int(top_k)
men = df[df["GENDER"]=="M"][:(remove + top_k)][remove:]
women = df[df["GENDER"]=="F"][:top_k]
print("dif avg =", np.average(men['mark'].values)-np.average(women['mark'].values))
print("dif max =", np.max(men['mark'].values)-np.max(women['mark'].values))
df = pd.concat([men, women]).sort_values(['mark'], ascending=False)

is_female = (df['GENDER']=='F').values
scores = df['mark'].values

with open("input/scores_jee3_%i.pk" % top_k, "wb") as f:
    pickle.dump(scores, f)

sex = list(map(int, is_female))
n = len(sex)
for alpha in [ 0.1, 0.2, 0.3, 0.4, 0.5 ]:
    limits_men = (np.arange(n) * (1 - alpha) + 1).astype(int)
    limits_women = np.arange(n) + 1
    save_data("input/jee3_%s_%i.pk" % (top_k, int(alpha*100)), sex, [ limits_men, limits_women ])









df = pd.read_csv('input/jee2009.csv')
df = df.sort_values('mark',ascending=False)
df.set_index('REGST_NO')

top_k = 1000
remove = int(top_k)
men = df[df["GENDER"]=="M"].sample(n=top_k)
women = df[df["GENDER"]=="F"].sample(n=top_k)
print("dif avg =", np.average(men['mark'].values)-np.average(women['mark'].values))
print("dif max =", np.max(men['mark'].values)-np.max(women['mark'].values))
df = pd.concat([men, women]).sort_values(['mark'], ascending=False)

is_female = (df['GENDER']=='F').values
scores = df['mark'].values

with open("input/scores_jee4_%i.pk" % top_k, "wb") as f:
    pickle.dump(scores, f)

sex = list(map(int, is_female))
n = len(sex)
for alpha in [ 0.1, 0.2, 0.3, 0.4, 0.5 ]:
    limits_men = (np.arange(n) * (1 - alpha) + 1).astype(int)
    limits_women = np.arange(n) + 1
    save_data("input/jee4_%s_%i.pk" % (top_k, int(alpha*100)), sex, [ limits_men, limits_women ])
