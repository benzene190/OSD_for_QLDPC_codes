"""Finite certificate on BB144. All comparisons include ties, with no fixed basis."""
from itertools import combinations
from collections import Counter
hz=[0]*144
for k,line in enumerate(open("bb144.dat").readlines()[:72]):
    for j in map(int,line.split()): hz[j]|=1<<k
def weight(x):return bin(x).count("1")
counts=Counter()
for i,j in combinations(range(144),2):
    s=hz[i]^hz[j]
    a=[weight(x&s) for x in hz]
    threshold=a[i]+a[j]
    c=Counter(a)
    rank=sum(c[v]*(c[w]-(v==w)) for v in range(4) for w in range(4) if v+w>=threshold)//2
    assert rank<=3 and threshold==weight(s)
    counts[rank]+=1
assert counts=={1:9864,3:432}
print("number of physical pairs scoring at least as high as truth, instances")
for k in sorted(counts): print(k,counts[k])
