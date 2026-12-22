"""Generate the IBM gross code, a logical Z basis and fixed-order controls."""
import itertools as it
import collections, random
from pathlib import Path

def bbmat():
    l, m = 12, 6
    a = [(3,0), (0,1), (0,2)]
    b = [(0,3), (1,0), (2,0)]
    def row(r, offsets, d):
        x,y = divmod(r,m)
        return sum(1 << (((x+d*i)%l)*m+((y+d*j)%m)) for i,j in offsets)
    X = [row(i,a,1) + (row(i,b,1)<<72) for i in range(72)]
    Z = [row(i,b,-1) + (row(i,a,-1)<<72) for i in range(72)]
    return X,Z

def rref(h, order):
    h=h[:]
    piv=[]
    for j in order:
        r=len(piv)
        bit=1<<j
        m=next((i for i in range(r,len(h)) if h[i]&bit),None)
        if m is None: continue
        piv.append(j)
        h[r],h[m]=h[m],h[r]
        for i in range(len(h)):
            if i!=r and h[i]&bit: h[i]^=h[r]
    return piv,h[:len(piv)]

def kernel(h, order):
    p,h=rref(h,order)
    F=[f for f in order if f not in p]
    return F,[(1<<f)+sum(1<<k for k,r in zip(p,h) if r>>f&1) for f in F]

def wt(w): return bin(w).count('1')
allq=list(range(144))
X,Z=bbmat()
assert all(wt(x&z)%2==0 for x in X for z in Z)
pX,rX=rref(X,allq)
pZ,rZ=rref(Z,allq)
assert len(pX)==len(pZ)==66
logical=[]
for z in kernel(X,allq)[1]:
    if len(rref(rZ+logical+[z],allq)[0])>len(rZ)+len(logical):
        logical.append(z)
assert len(logical)==12
def red(z):
    for i,x in zip(pX,rX):
        if z>>i&1: z^=x
    return z

def make_mask(order):
    F,G=kernel(Z,order)
    base=[0]+G
    allg=base+[g^k for g,k in it.combinations(G,2)]
    byclass=collections.defaultdict(list)
    for i,g in enumerate(allg): byclass[red(g)].append(i)
    off=[(1<<f)+(1<<j) for f,j in it.combinations(F,2)]
    chosen=set(range(len(base)))
    for group in byclass.values():
        subsets={}
        items=[u for u in group if u>=79]
        mask=(1<<len(items))-1
        for k in group:
            subsets[k]=sum(1<<i for i,a in enumerate(items) if wt(off[a-79]^allg[a]^allg[k])<10)
            if k<79: mask &= ~subsets[k]
        while mask:
            best=max(subsets,key=lambda k:wt(subsets[k]&mask))
            assert subsets[best]&mask
            mask &= ~subsets[best]
            chosen.add(best)
    return ''.join('1' if i in chosen else '0' for i in range(3082)),len(byclass)

with Path("bb144.dat").open("w") as out:
    for z in Z: print(*(i for i in allq if z>>i&1),file=out)
    print(*(sum(1<<j for j,z in enumerate(logical) if z>>i&1) for i in allq),file=out)
    for seed in range(6):
        order=allq[:]
        if seed: random.Random(seed).shuffle(order)
        mask,n=make_mask(order)
        print(*order,file=out)
        print(mask,file=out)
        print("order",seed,"classes",n,"retained",mask.count('1'))
