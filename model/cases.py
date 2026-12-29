import os
cases = [f'TD{j}-{k}' for j,n in enumerate([5,5,3,4]) for k in range(1,n+1)]
tag = os.environ.get('CASE','TD0-1')
if tag not in cases: raise ValueError(tag)
family, number = int(tag[2]), int(tag[-1])
banks = [(1,), (3,), (4,), (1,3,4), (1,2,3,4)][number-1] if family!=3 else ()
peak = [0.1,0.01,0.1,number/20][family]
