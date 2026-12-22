"""Save the simulated X errors, the 72 observed checks and the correct class key.
Run from the same directory as bb144_compare.py, using only the standard library."""
import csv, random
from bb144_compare import Z,shots,wt
with open('simulated.csv','w',newline='') as fp:
    w=csv.writer(fp)
    w.writerow(['split','seed','trial','x_error_hex','syndrome_hex','class_key_hex'])
    for seed in [12345]+list(range(7777,7787)):
        rng=random.Random(seed)
        split,n=('train',2000) if seed==12345 else ('test',5000)
        for i,(u,target) in enumerate(shots(seed,n)):
            e=sum(1<<j for j in range(144) if rng.random()<0.01)
            s=sum(1<<j for j,r in enumerate(Z) if wt(e&r)%2)
            assert all(wt(r&(e^u))%2==0 for r in Z)
            w.writerow([split,seed,i,format(e,'036x'),format(s,'018x'),format(target,'036x')])
