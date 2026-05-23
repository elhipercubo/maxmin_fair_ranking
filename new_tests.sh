# Deterministic (for comparison); epsilon is irrelevant here
for a in input/syn200_20_10.pk input/syn200_30_10.pk input/syn200_30_20.pk input/syn200_40_10.pk input/syn200_40_20.pk input/syn200_40_30.pk input/syn200_50_10.pk input/syn200_50_20.pk input/syn200_50_30.pk input/syn200_50_40.pk input/syn2000_20_10.pk input/syn2000_30_10.pk input/syn2000_30_20.pk input/syn2000_40_10.pk input/syn2000_40_20.pk input/syn2000_40_30.pk input/syn2000_50_10.pk input/syn2000_50_20.pk input/syn2000_50_30.pk input/syn2000_50_40.pk
do
    echo "time python3 algo.py 0 10 deterministic $a"
done    
time python3 algo.py 0 10 deterministic input/syn200_20_10.pk
#time python3 algo.py 0 10 deterministic input/syn200_30_10.pk
#time python3 algo.py 0 10 deterministic input/syn200_30_20.pk
time python3 algo.py 0 10 deterministic input/syn200_40_10.pk
time python3 algo.py 0 10 deterministic input/syn200_40_20.pk
time python3 algo.py 0 10 deterministic input/syn200_40_30.pk
time python3 algo.py 0 10 deterministic input/syn200_50_10.pk
time python3 algo.py 0 10 deterministic input/syn200_50_20.pk
time python3 algo.py 0 10 deterministic input/syn200_50_30.pk
time python3 algo.py 0 10 deterministic input/syn200_50_40.pk
#time python3 algo.py 0 10 deterministic input/syn2000_20_10.pk
time python3 algo.py 0 10 deterministic input/syn2000_30_10.pk
time python3 algo.py 0 10 deterministic input/syn2000_30_20.pk
time python3 algo.py 0 10 deterministic input/syn2000_40_10.pk
time python3 algo.py 0 10 deterministic input/syn2000_40_20.pk
time python3 algo.py 0 10 deterministic input/syn2000_40_30.pk
#time python3 algo.py 0 10 deterministic input/syn2000_50_10.pk
#time python3 algo.py 0 10 deterministic input/syn2000_50_20.pk
#time python3 algo.py 0 10 deterministic input/syn2000_50_30.pk
#time python3 algo.py 0 10 deterministic input/syn2000_50_40.pk





# Reference (nearly optimal) solutions: current(slow), r*-r
for a in input/syn200_20_10.pk input/syn200_30_10.pk input/syn200_30_20.pk input/syn200_40_10.pk input/syn200_40_20.pk input/syn200_40_30.pk input/syn200_50_10.pk input/syn200_50_20.pk input/syn200_50_30.pk input/syn200_50_40.pk input/syn2000_20_10.pk input/syn2000_30_10.pk input/syn2000_30_20.pk input/syn2000_40_10.pk input/syn2000_40_20.pk input/syn2000_40_30.pk input/syn2000_50_10.pk input/syn2000_50_20.pk input/syn2000_50_30.pk input/syn2000_50_40.pk
do
    echo "time python3 algo.py -i 0 1 approx $a"
done    
time python3 algo.py -i 0 1 approx input/syn200_20_10.pk
time python3 algo.py -i 0 1 approx input/syn200_30_10.pk
time python3 algo.py -i 0 1 approx input/syn200_30_20.pk
time python3 algo.py -i 0 1 approx input/syn200_40_10.pk
time python3 algo.py -i 0 1 approx input/syn200_40_20.pk
time python3 algo.py -i 0 1 approx input/syn200_40_30.pk
time python3 algo.py -i 0 1 approx input/syn200_50_10.pk
time python3 algo.py -i 0 1 approx input/syn200_50_20.pk
time python3 algo.py -i 0 1 approx input/syn200_50_30.pk
time python3 algo.py -i 0 1 approx input/syn200_50_40.pk

time python3 algo.py  0 1 approx input/syn2000_20_10.pk
time python3 algo.py  0 1 approx input/syn2000_30_10.pk
time python3 algo.py  0 1 approx input/syn2000_30_20.pk
time python3 algo.py  0 1 approx input/syn2000_40_10.pk
time python3 algo.py  0 1 approx input/syn2000_40_20.pk
time python3 algo.py  0 1 approx input/syn2000_40_30.pk
time python3 algo.py  0 1 approx input/syn2000_50_10.pk
time python3 algo.py  0 1 approx input/syn2000_50_20.pk
time python3 algo.py  0 1 approx input/syn2000_50_30.pk
time python3 algo.py  0 1 approx input/syn2000_50_40.pk












