# Deterministic (for comparison); epsilon is irrelevant here
time python3 algo.py 0 10 deterministic input/jee100_10.pk 
time python3 algo.py 0 10 deterministic input/jee100_20.pk 
time python3 algo.py 0 10 deterministic input/jee100_30.pk 
time python3 algo.py 0 10 deterministic input/jee100_40.pk 
time python3 algo.py 0 10 deterministic input/jee100_50.pk 

time python3 algo.py 0 10 deterministic input/jee1000_10.pk 
time python3 algo.py 0 10 deterministic input/jee1000_20.pk 
time python3 algo.py 0 10 deterministic input/jee1000_30.pk 
time python3 algo.py 0 10 deterministic input/jee1000_40.pk 
time python3 algo.py 0 10 deterministic input/jee1000_50.pk 

# Quality
time python3 algo.py 0 0.05 approx input/jee1000_10.pk 
time python3 algo.py 0 0.1 approx input/jee1000_20.pk 
time python3 algo.py 0 0.2 approx input/jee1000_30.pk 
time python3 algo.py 0 0.4 approx input/jee1000_40.pk 
time python3 algo.py 0 0.8 approx input/jee1000_50.pk 

# Reference (nearly optimal) solutions: current(slow), r*-r
time python3 algo.py -i 0 1 current input/jee100_10.pk 
time python3 algo.py -i 0 1 current input/jee100_20.pk 
time python3 algo.py -i 0 1 current input/jee100_30.pk 
time python3 algo.py -i 0 1 current input/jee100_40.pk 
time python3 algo.py -i 0 1 current input/jee100_50.pk 

time python3 algo.py -i 0 0.1 current input/jee100_10.pk 
time python3 algo.py -i 0 0.1 current input/jee100_20.pk 
time python3 algo.py -i 0 0.1 current input/jee100_30.pk 
time python3 algo.py -i 0 0.1 current input/jee100_40.pk 
time python3 algo.py -i 0 0.1 current input/jee100_50.pk 

time python3 algo.py -i 0 1 approx input/jee1000_10.pk 
time python3 algo.py -i 0 1 approx input/jee1000_20.pk 
time python3 algo.py -i 0 1 approx input/jee1000_30.pk 
time python3 algo.py -i 0 1 approx input/jee1000_40.pk 
time python3 algo.py -i 0 1 approx input/jee1000_50.pk 

time python3 algo.py  0 0.1 approx input/jee1000_10.pk 
time python3 algo.py  0 0.1 approx input/jee1000_20.pk 
time python3 algo.py  0 0.1 approx input/jee1000_30.pk 
time python3 algo.py  0 0.1 approx input/jee1000_40.pk 
time python3 algo.py  0 0.1 approx input/jee1000_50.pk 

time python3 algo.py  0 0.1 deterministic input/jee1000_10.pk 
time python3 algo.py  0 0.1 deterministic input/jee1000_20.pk 
time python3 algo.py  0 0.1 deterministic input/jee1000_30.pk 
time python3 algo.py  0 0.1 deterministic input/jee1000_40.pk 
time python3 algo.py  0 0.1 deterministic input/jee1000_50.pk 
time python3 algo.py -i 0 0.05 approx input/jee1000_30.pk 

time python3 algo.py -i 0 1 approx input/jee1000_10.pk 
time python3 algo.py -i 0 1 approx input/jee1000_20.pk 
time python3 algo.py -i 0 1 approx input/jee1000_30.pk 
time python3 algo.py -i 0 1 approx input/jee1000_40.pk 
time python3 algo.py -i 0 1 approx input/jee1000_50.pk 

# Quality with epsilon
time python3 algo.py 0 1 approx input/jee100_30.pk 
time python3 algo.py 0 0.1 approx input/jee100_30.pk 

# Dependence with epsilon
# r*-r, 100, epsilon = 1
time python3 algo.py 0 1 approx input/jee100_10.pk 
time python3 algo.py 0 1 approx input/jee100_20.pk 
time python3 algo.py 0 1 approx input/jee100_30.pk 
time python3 algo.py 0 1 approx input/jee100_40.pk 
time python3 algo.py 0 1 approx input/jee100_50.pk 

time python3 algo.py 0 1 approx input/jee3_100_10.pk 
time python3 algo.py 0 1 approx input/jee3_100_20.pk 
time python3 algo.py 0 1 approx input/jee3_100_30.pk 
time python3 algo.py 0 1 approx input/jee3_100_40.pk 
time python3 algo.py 0 1 approx input/jee3_100_50.pk 

time python3 algo.py 0 0.1 deterministic input/jee3_100_10.pk 
time python3 algo.py 0 0.1 deterministic input/jee3_100_20.pk 
time python3 algo.py 0 0.1 deterministic input/jee3_100_30.pk 
time python3 algo.py 0 0.1 deterministic input/jee3_100_40.pk 
time python3 algo.py 0 0.1 deterministic input/jee3_100_50.pk 


# r*-r, 100, epsilon = 0.0.0.0.1
time python3 algo.py 0 0.1 approx input/jee100_10.pk 
time python3 algo.py 0 0.1 approx input/jee100_20.pk 
time python3 algo.py 0 0.1 approx input/jee100_30.pk 
time python3 algo.py 0 0.1 approx input/jee100_40.pk 
time python3 algo.py 0 0.1 approx input/jee100_50.pk 

# Solutions to use in the paper

# r*-r, 100, epsilon = 1
time python3 algo.py 0 1 approx input/jee100_10.pk 
time python3 algo.py 0 1 approx input/jee100_20.pk 
time python3 algo.py 0 1 approx input/jee100_30.pk 
time python3 algo.py 0 1 approx input/jee100_40.pk 
time python3 algo.py 0 1 approx input/jee100_50.pk 



# r*-r, 1000, epsilon = 10
time python3 algo.py 0 10 approx input/jee1000_10.pk 
time python3 algo.py 0 10 approx input/jee1000_20.pk 
time python3 algo.py 0 10 approx input/jee1000_30.pk 
time python3 algo.py 0 10 approx input/jee1000_40.pk 
time python3 algo.py 0 10 approx input/jee1000_50.pk 
