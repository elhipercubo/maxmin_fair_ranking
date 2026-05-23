import subprocess

def fast_balls(f, Q, perm, heur=False):
    global binary    
    binary = './lcc'
    binary_heur = './heur3'

#    pipein, pipeout = os.pipe()
#    edges = ''.join("%i %i\n" % e for e in G.edges())
#    os.write(pipeout, edges)
#    os.close(pipeout)

    if not heur:
        g = tempfile.NamedTemporaryFile(delete=False)
        g.write('%i\n' % len(perm))
        for u in perm:
            g.write('%i\n' % u)
        g.close()
        
        result = subprocess.check_output([binary, f, str(Q), g.name])
    else:
        result = subprocess.check_output([binary_heur, f, str(Q)])
    if result != '':
        if result[-1] == '\n': result = result[:-1]
        ret = map(lambda s:map(int, s.split()), result.split('\n'))        
        queries, time = ret[-1]
        time = float(time) / 1e9
        return queries, time, dict(ret[:-1])
    else:        
        return []    

# Input: n, P, Q, T

import sys
from subprocess import *
from shlex import split

# some arbitrary x,y points
points = [(11,31),(13,33),(15,37),(16,35),(17,38),(18,39.55)]

#commandline = './fast option1 option2 ....'
commandline = 'cat'
command = split(commandline)

process = Popen(command, stdin=PIPE, stdout=PIPE, stderr=PIPE)
for p in points:
    process.stdin.write( (str(p[0]) + ' ' + str(p[1]) + '\n').encode())

print(process.communicate())
