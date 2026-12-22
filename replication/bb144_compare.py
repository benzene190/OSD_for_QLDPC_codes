"""Standalone fixed-order X-noise comparison on the BB144 quantum memory."""
import itertools as it
import collections, random
import sys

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

wt = int.bit_count if hasattr(int,"bit_count") else lambda w: bin(w).count("1")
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

# Natural ordering, left block first. Reducing modulo X stabilizers is a
# basis-independent key for equivalence among corrections of equal syndrome.
free,G=kernel(Z,allq)
q=len(G)
pairs=list(it.combinations(range(q),2))
V=[0]+G+[G[i]^G[j] for i,j in pairs]
signature=[red(x) for x in V]
M=signature[1:q+1]
U=set(signature)-set(signature[:1+q])
selected=[]
while U:
    rest=[i for i in range(q) if i not in selected]
    def score(i):
        return sum((M[i]^M[j]) in U for j in (selected or rest) if j!=i)
    c=max(rest,key=score)
    assert score(c)>0, "Canonical ordering should require no component restart."
    U.difference_update(M[c]^M[j] for j in selected)
    selected.append(c)
assert len(selected)==41
base=list(range(q+1))
pool=collections.defaultdict(list)
for t in range(q+1,len(V)):pool[signature[t]].append(t)
first=set(signature[:q+1])
for group in pool.values():
    group.sort(key=lambda t:(wt(V[t]),t))
anchors={s:group[0] for s,group in pool.items() if s not in first}
def cs(columns):
    return base+[t for t,(i,j) in enumerate(pairs,q+1) if i in columns and j in columns]
A=cs(set(range(41)))
B=cs(set(selected))
C=list(range(len(V)))
F=base+sorted(anchors.values())
def coverage(L):
    c=set(signature[t] for t in L)
    return len(L),len(c),sum(s not in c for s in signature[1+q:])
for name in 'AFBC':
    print(name,coverage(globals()[name]),file=sys.stderr)
print("B columns",selected,file=sys.stderr)
assert [coverage(L) for L in (A,F,B,C)]==[(899,241,823),(672,635,0),(899,635,0),(3082,635,0)]
assert set(signature[t] for t in B)==set(signature[t] for t in F)==set(signature)
def shots(seed,n):
    rng=random.Random(seed)
    for _ in range(n):
        e=sum(1<<i for i in range(144) if rng.random()<0.01)
        # Syndrome in independent row coordinates. No error information is
        # used for the decision except these 66 measured parities.
        u=sum(1<<j for j,r in zip(pZ,rZ) if wt(e&r)%2)
        target=red(e^u)
        yield u,target
def choose(L,cost):
    return signature[min(L,key=cost.__getitem__)]
def score_vec(u):
    return [wt(u^v) for v in V]
def test(lists,seeds,n=5000):
    import csv,sys
    covers={k:{signature[t] for t in L} for k,L in lists.items()}
    headers=['seed','N']+[k+'_'+field for k in lists for field in ['wrong','miss','sel']]+['B_wrong_C_right','B_right_C_wrong']
    totals=[0]*(len(headers)-1)
    wr=csv.writer(sys.stdout,lineterminator='\n')
    wr.writerow(headers)
    for seed in seeds:
        bad=collections.Counter()
        miss=collections.Counter()
        rescue=harm=0
        for u,target in shots(seed,n):
            if u:
                cost=score_vec(u)
                out={k:choose(L,cost) for k,L in lists.items()}
            else:
                out=dict.fromkeys(lists,0)
            for k,d in out.items():
                bad[k]+=d!=target
                miss[k]+=target not in covers[k]
            rescue+=out['B']!=target and out['C']==target
            harm+=out['B']==target and out['C']!=target
        row=[n]+[v for k in lists for v in (bad[k],miss[k],bad[k]-miss[k])]+[rescue,harm]
        assert bad['B']-bad['C']==rescue-harm
        assert miss['B']==miss['C']==miss['F']
        wr.writerow([seed]+row)
        sys.stdout.flush()
        totals=[x+y for x,y in zip(totals,row)]
    wr.writerow(['all']+totals)
if __name__=='__main__':
    test(dict(A=A,F=F,B=B,C=C),range(7777,7787))
