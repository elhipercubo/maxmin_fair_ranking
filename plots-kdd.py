from util import *
import matplotlib.pyplot as plt
import matplotlib.lines as mlines
plt.rcParams.update({'font.size': 22})    

# sum of (v - position[v])
# p[i] is the user at position i, not the position of user i
def utils(p):
    global util_func, score
#    assert(is_valid(p))
    ret = [0] * len(p)
    for (i, v) in enumerate(p):
        if   util_func == 0: ret[v] = v - i
        elif util_func == 1: ret[v] = log( (v+1) / (i+1))
        elif util_func == 2: ret[v] = 1 if i <= 4 else 0
        elif util_func == 3: 
            ret[v] = score[i] - score[v]
    return np.array(ret)

def cum_util(sols, weights=None):
    if weights is None: weights=np.ones(len(sols))
    u = np.array(list(map(utils, sols)))
    return u.T.dot(weights)

files = [ "sol_f0_jee100_10.pk",  "sol_f0_jee100_20.pk",  "sol_f0_jee100_40.pk",  "sol_f0_jee100_50.pk" ]

best = dict()
for f in files:
    info = f.split('_')
    func = int(info[1][1:])
    dataset = info[2]
    alpha = int(info[3].split('.')[0])
    best[(func, dataset, alpha)] = load_sol('input/' + f)

def minsat(x):
    return np.min(cum_util(x[1], x[0]))
def svec(x):
    return np.sort(cum_util(x[1], x[0]))
def lorenz(x):
    return np.cumsum(svec(x))
def avg(x):
    l = lorenz(x)
    return l / (1 + np.arange(len(l)))

dataset = 'jee1000'
with open('input/scores_%s.pk' % dataset, 'rb') as f:
    score = pickle.load(f)
sex, limits = load_data("input/%s_30.pk" % dataset)
sex, score =  map(np.array, (sex, score))
n = len(sex)

util_func = 0
alpha = 10
epsilon = 1

# Score distribution
plt.title(r'Score distribution')
men = score[sex==0]
women = score[sex==1]
factor = 1
blue_line = mlines.Line2D([], [], color='blue', label='Male')
red_line = mlines.Line2D([], [], color='red', label='Female')
min_score = min( men.min(), women.min()) 
#men -= min_score
#women -= min_score
#plt.plot( np.bincount([ int(s / factor) for s in men]), color='blue' );
#plt.plot( np.bincount([ int(s / factor) for s in women]), color='red' );
plt.plot(men, color='blue' );
plt.plot(women, color='red' );
plt.xlabel('Score')
#plt.xlim(left=200)
#plt.ylim(bottom=0)
plt.ylabel('Frequency')
plt.legend(loc=3, handles=[blue_line, red_line], prop={'size': 10})

manager = plt.get_current_fig_manager()
manager.resize(*manager.window.maxsize())
plt.savefig("plots/%s_scores.pdf" % dataset, bbox_inches='tight')
plt.show()

n = len(sex)
men = score[sex==0]
women = score[sex==1]
m, w = 0, 0
pos_m = [0] * int(n/2)
pos_w = [0] * int(n/2)
for i, s in enumerate(sex):
    if s == 0:
        pos_m[m] = i; m = m + 1
    else:
        pos_w[w] = i; w = w + 1
fig=plt.figure()
plt.scatter(np.array(pos_m) + 1, men, color='blue', s=3);
plt.scatter(np.array(pos_w) + 1, women, color='red', s=3);
plt.xlabel('Meritocratic ranking', fontsize=22)
plt.ylabel('Score', fontsize=22)
plt.legend(loc=1, handles=[blue_line, red_line], prop={'size': 22})
manager = plt.get_current_fig_manager()
manager.resize(*manager.window.maxsize())
plt.savefig("plots/%s_scores.pdf" % dataset, bbox_inches='tight', dpi=300)
plt.show()

# Plot legends
eps_str = "%.1lf" % 1.00 
blue_line = mlines.Line2D([], [], color='blue', label='Opt. det.')
red_line = mlines.Line2D([], [], color='red', label='MF($\epsilon$=%s)' % eps_str)
green_line = mlines.Line2D([], [], color='green', label='MF(0)')

# Plot/table: min satisfaction as a function of alpha
det_curve = []
best_curve = []
alpha_values = np.array([ 10, 20, 30, 40, 50 ])
for alpha in alpha_values:
    b = load_sol('input/sol_f%i_%s_%i.pk' % (util_func, dataset, alpha))
    d = load_sol('output/sol_deterministic_f%i_e100000_%s_%i.pk' % (util_func, dataset, alpha) )
    b, d = map(minsat, (b, d))
    best_curve.append(b)
    det_curve.append(d)
print(best_curve)    
print(det_curve)
#plt.title(r'Worst satisfaction vs $\alpha$')
plt.plot(alpha_values / 100, det_curve, color='b')
plt.plot(alpha_values / 100, best_curve, color='g')
plt.xlabel('$\\alpha$')
plt.ylabel('Min. expected sat.')
plt.legend(loc=3, handles=[blue_line, green_line])#, prop={'size': 10})

manager = plt.get_current_fig_manager()
manager.resize(*manager.window.maxsize())
plt.savefig("plots/%s_minsat_alpha.pdf" % dataset, bbox_inches='tight')
plt.show()


# Plot: curve quality with epsilon. USELESS
util_func = 0
alpha = 30
curves = []
colors = [ 'green', 'red', 'blue', 'yellow', 'orange' ]
lines = []
i = 0
for epsilon in [ 0, 0.1, 1, 5, 10 ]:
    if epsilon == 0: a = load_sol('input/sol_f%i_%s_%i.pk' % (util_func, dataset, alpha))
    else: a = load_sol('output/sol_approx_f%i_e%i_%s_%i.pk' % (util_func, int(epsilon * 1e4), dataset, alpha) )
    curves.append( avg(a) )
    line = mlines.Line2D([], [], label='$\epsilon=%lf$' % epsilon, color=colors[i])
    lines.append(line)
    i = i + 1
print([np.min(x) for x in curves])    

plt.title(r'Average bottom satisfaction')
for (i, c) in enumerate(curves): plt.plot(c, color=colors[i])
plt.xlabel('$\\epsilon$')
plt.ylabel('average expected satisfaction of bottom $k$ users')
#manager = plt.get_current_fig_manager()
#manager.resize(*manager.window.maxsize())
plt.savefig("plots/quality_epsilon.pdf", bbox_inches='tight')
plt.legend(loc=4, handles=lines, prop={'size': 10})
plt.show()

# Plot: number of iterations   vs epsilon
alpha= 30
curve = []
x = [ 0.05, 0.1, 0.2, 0.4, 0.8 ]
x = [ 0.5, 1, 2, 4, 8 ]
for epsilon in x:
    a = load_stats('output/stats_approx_f%i_e%i_%s_%i.pk' % (util_func, int(epsilon * 1e4), dataset, alpha) )
    curve.append(a['iterations'])
print("iterations =", curve)    
#plt.title(r'Number of iterations vs error parameter ($\alpha=0.3$)')
plt.plot(x, curve, marker='*')
plt.xlabel('$\\epsilon$')
plt.ylabel('number of iterations')

from scipy.interpolate import interp1d    
y = curve
f = interp1d(x, y, kind='quadratic')
x2 = np.linspace(min(x), max(x), num=100)
#plt.plot(x2, f(x2))

manager = plt.get_current_fig_manager()
manager.resize(*manager.window.maxsize())
plt.savefig("plots/%s_iterations.pdf" % dataset, bbox_inches='tight')
plt.show()


# Plot: number of different solutions   vs epsilon. It's the same!
curve = []
for epsilon in [ 0.1, 1, 1, 5, 10 ]:
    a = load_stats('output/stats_approx_f%i_e%i_%s_%i.pk' % (util_func, int(epsilon * 1e4), dataset, alpha) )
    curve.append(a['num_dif'])
print("iterations =", curve)    
#plt.title(r'Distribution support size vs error parameter')
plt.plot(curve, marker='x')
plt.xlabel('$\\epsilon$')
plt.ylabel('number of rankings')
manager = plt.get_current_fig_manager()
manager.resize(*manager.window.maxsize())
plt.savefig("plots/dif_sols.pdf", bbox_inches='tight')
plt.show()

# Plots: Lorenz-style curves, one per alpha
util_func = 0
alpha = 30
epsilon = 0.1
# Plot legends
eps_str = "%.1lf" % 1.00 
blue_line = mlines.Line2D([], [], color='blue', label='Best deterministic')
red_line = mlines.Line2D([], [], color='red', label='MF($\epsilon$=%s)' % eps_str)
green_line = mlines.Line2D([], [], color='green', label='MF(0)')

from scipy.stats import gmean
def nash(x):
    # too similar
    x = (svec(x) + (n - 1))/ ( 2*(n-1))
    return gmean(x)
def variance(x):
    return np.var(svec(x))
def spread(x):
    x = svec(x)
    return np.max(x) - np.min(x)
def gini(x):
    x = (svec(x) + (n - 1))/ ( 2*(n-1))
    # (Warning: This is a concise implementation, but it is O(n**2)
    # in time and memory, where n = len(x).  *Don't* pass in huge
    # samples!)

    # Mean absolute difference
    mad = np.abs(np.subtract.outer(x, x)).mean()
    # Relative mean absolute difference
    rmad = mad/np.mean(x)
    # Gini coefficient
    g = 0.5 * rmad
    return g
#gini(a)    

def single_dcg(r):
    return sum( score[ r[i] ] / np.log(2+i) for i in range(len(r))  )

def dcg(x):
    sols = x[1]
    weights = x[0]
    u = np.array(list(map(utils, sols))).T
    pos = np.array([ i -  u[i] for i in range(len(u)) ])
    rankings = pos.T

    return u.T.dot(weights)
    y = cum_util(x[1], x[0])

    x = svec(x)
                    sum relevance(j) / log (1+j)



def all_measures(x):
    return {"nash:": nash(x), "var":variance(x), "spread:":spread(x), "gini:":gini(x)}

# Table: inequality measures
epsilon = 1
res_b = []
res_d = []
for alpha in [ 10, 20, 30, 40, 50 ]:
    b = load_sol('input/sol_f%i_%s_%i.pk' % (util_func, dataset, alpha))
    d = load_sol('output/sol_deterministic_f%i_e%i_%s_%i.pk' % (util_func, int(epsilon*1e4), dataset, alpha) )
    a = load_sol('output/sol_approx_f%i_e%i_%s_%i.pk' % (util_func, int(epsilon * 1e4), dataset, alpha) )
    res_b.append( all_measures(b) )  # best
    res_d.append( all_measures(d) )  #deterministic
print(res_b)
print(res_d)

alpha = 30    
# Plot legends
eps_str = "10"# "%.1lf" % 10
blue_line = mlines.Line2D([], [], color='blue', label='Opt. det.')
red_line = mlines.Line2D([], [], color='red', label='MF($\epsilon$=%s)' % eps_str)
green_line = mlines.Line2D([], [], color='green', label='MF(0)')
for alpha in [ 10, 20, 30, 40, 50 ]:
    b = load_sol('input/sol_f%i_%s_%i.pk' % (util_func, dataset, alpha))
    d = load_sol('output/sol_deterministic_f%i_e%i_%s_%i.pk' % (util_func, int(epsilon*1e4), dataset, alpha) )
    a = load_sol('output/sol_approx_f%i_e%i_%s_%i.pk' % (util_func, int(epsilon *10 * 1e4), dataset, alpha) )
    n = len(b[1][0])

    x = list(b[1]) + list(d[1]) + list(a[1])
    x = list(set(map(tuple,x)))        
#    x.append(d[1][0])
#    summary = lorenz_lp( x  )
#    lorenz_svec = np.array([summary[0]] + list( summary[1:] - summary[:-1] ))

    #plt.title(r'Average bottom satisfaction')
    plt.subplot(3, 1, 1)
    plt.plot(avg(d), color='b')
    plt.plot(avg(a), color='r')
    plt.plot(avg(b), color='g')
#    plt.plot(summary / (1 + np.arange(len(summary))), color='g')
    plt.xlabel('$k$')
    plt.ylabel('mean cumulative \n expected sat.\n of bottom $k$')
#    plt.legend(loc=2, handles=[blue_line, red_line], prop={'size': 22})
    plt.legend(loc=2, handles=[blue_line, red_line, green_line], prop={'size':20})
    manager = plt.get_current_fig_manager()
    manager.resize(*manager.window.maxsize())
    plt.savefig("plots/%s_avg_%i.pdf" % (dataset, alpha), bbox_inches='tight')
    plt.show()

    plt.subplot(3, 1, 1)
    plt.plot(avg(d), color='b')
    plt.plot(avg(a), color='r')
    plt.plot(avg(b), color='g')
#    plt.plot(summary / (1 + np.arange(len(summary))), color='g')
    plt.xlabel('$k$')
    plt.ylabel('mean cumulative \n expected sat.\n of bottom $k$')
#    plt.legend(loc=2, handles=[blue_line, red_line], prop={'size': 22})
    plt.legend(loc=2, handles=[blue_line, red_line, green_line], prop={'size':20})
    manager = plt.get_current_fig_manager()
    manager.resize(*manager.window.maxsize())
    plt.savefig("plots/%s_avg_%i.pdf" % (dataset, alpha), bbox_inches='tight')
    plt.show()

    #plt.plot(summary, color='y')

    #plt.title(r'Generalized Lorenz curve')
    plt.plot(lorenz(d), color='b')
    plt.plot(lorenz(a), color='r')
#    plt.plot(lorenz(b), color='g')
#    plt.plot(summary, color='g')
    plt.xlabel('$k$')
    plt.ylabel('expected cumulative satisfaction of bottom $k$ users')
    plt.legend(loc=2, handles=[blue_line, red_line], prop={'size': 10})
#    plt.legend(loc=2, handles=[blue_line, red_line, green_line], prop={'size': 10})
    manager = plt.get_current_fig_manager()
    manager.resize(*manager.window.maxsize())
    plt.savefig("plots/%s_lorenz_%i.pdf" % (dataset, alpha), bbox_inches='tight')
    plt.show()

#    plt.title(r'Expected satisfaction')
    plt.plot(svec(d), color='b')
    plt.plot(svec(a), color='r')
#    plt.plot(svec(b), color='g')
    plt.plot(lorenz_svec, color='g')
    plt.xlabel('$k$')
    plt.ylabel('$k$th lowest expected satisfaction')
    plt.legend(loc=2, handles=[blue_line, red_line, green_line], prop={'size': 10})
    manager = plt.get_current_fig_manager()
    manager.resize(*manager.window.maxsize())
    plt.savefig("plots/%s_svec_%i.pdf" % (dataset, alpha), bbox_inches='tight')
    plt.show()

#    plt.plot(avg(d), label='deterministic', color='b', marker='s', markersize=4)
#    plt.plot(avg(a), label='MF', color='r', marker='x', markersize=4)
#    plt.plot(avg(b), label='MF(0)', color='g', marker='+', markersize=4)


# Experiment
blue_line2 = mlines.Line2D([], [], color='blue', label='Male')
red_line2 = mlines.Line2D([], [], color='red', label='Female')
plt.rcParams.update({'font.size': 18})    
plt.subplot(1, 3, 1)
plt.subplots_adjust(wspace = 0.4)
n = len(sex)
men = score[sex==0]
women = score[sex==1]
m, w = 0, 0
pos_m = [0] * int(n/2)
pos_w = [0] * int(n/2)
for i, s in enumerate(sex):
    if s == 0:
        pos_m[m] = i; m = m + 1
    else:
        pos_w[w] = i; w = w + 1
plt.scatter(np.array(pos_m) + 1, men, color='blue', s=3);
plt.scatter(np.array(pos_w) + 1, women, color='red', s=3);
#plt.xlabel('Meritocratic ranking', fontsize=22)
plt.xlabel('Meritocratic ranking', fontsize=22)
plt.ylabel('Score', fontsize=22)
plt.legend(loc=1, handles=[blue_line2, red_line2], prop={'size': 22})

plt.subplot(1, 3, 3)
#x = [ 0.05, 0.1, 0.2, 0.4, 0.8 ]
plt.plot(x, curve, marker='*')
plt.xticks(np.arange(0,8,1))
#plt.xlabel('$\\epsilon$')
plt.xlabel('$\\epsilon$')
plt.ylabel('number of iterations')

#plt.title(r'Average bottom satisfaction')
plt.subplot(1, 3, 2)
plt.plot(avg(d), color='b')
plt.plot(avg(a), color='r')
plt.plot(avg(b), color='g')
#    plt.plot(summary / (1 + np.arange(len(summary))), color='g')
#plt.xlabel('$k$')
plt.xlabel('$k$')
plt.ylabel('mean expected satisfaction\n of bottom $k$')
#    plt.legend(loc=2, handles=[blue_line, red_line], prop={'size': 22})
plt.legend(loc=2, handles=[blue_line, red_line, green_line], prop={'size':20})
#    plt.show()
#plt.tick_params(axis='y', which='both', labelleft='off', labelright='on') #plt.gca().yaxis.set_label_position("right")

#plt.savefig("plots/%s_all_%i.pdf" % (dataset, alpha))#, bbox_inches='tight')
plt.show()
