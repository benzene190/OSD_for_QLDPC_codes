"""Approximate reconstructions from section VI.D. No author code or data."""
from bb144_compare import (A,B,C,F,V,base,signature,coverage,pool,wt,shots,choose)
import collections, csv, math

def make_E():
    # Each signature has a pair. Resolve ambiguities by using a minimum
    # intrinsic weight anchor, then one global ranking of remaining pairs.
    anchor={s:L[0] for s,L in pool.items()}
    extras=[j for L in pool.values() for j in L[1:]]
    extras.sort(key=lambda j:(-wt(V[j]^V[anchor[signature[j]]]),j))
    result=base+sorted(list(anchor.values())+extras[:899-len(base)-len(anchor)])
    assert coverage(result)==(899,635,0)
    return result

def make_E2():
    failure=collections.Counter()
    miss=0
    covered=set(signature[t] for t in F)
    for u,target in shots(12345,2000):
        if target not in covered:
            miss+=1
            continue
        w=min(F,key=lambda t:wt(u^V[t]))
        if signature[w]!=target:failure[target]+=1
    print('F training failures: uncovered',miss,'selection',sum(failure.values()))
    fixed=set(F)
    remaining={s:[j for j in pool[s] if j not in fixed] for s in failure}
    # Proportional allocation, largest remainder with saturation.
    # Counter retains order of first failure. Reties use that order.
    order=sorted(failure,key=lambda s:-failure[s])
    used=collections.Counter()
    need=899-len(F)
    while need:
        avail=[s for s in order if used[s]<len(remaining[s])]
        if not avail: raise ValueError('Insufficient pair pool for this training set')
        denom=sum(failure[s] for s in avail)
        numer={s:need*failure[s] for s in avail}
        for s in avail:
            take=min(len(remaining[s])-used[s],numer[s]//denom)
            used[s]+=take
            need-=take
        for s in sorted(avail,key=lambda s:-(numer[s]%denom)):
            if need and used[s]<len(remaining[s]):
                used[s]+=1
                need-=1
    result=sorted(F+[t for s in order for t in remaining[s][:used[s]]])
    assert len(set(result))==899 and coverage(result)==(899,635,0)
    return result

def check_heuristics():
    E=make_E()
    E2=make_E2()
    lists={'A':A,'F':F,'B':B,'C':C,'E_approx':E,'E2_approx':E2}
    with open('lists.csv','w',newline='') as fp:
        w=csv.writer(fp)
        w.writerow(['list','index','X_displacement_hex','class_key_hex'])
        for name,L in lists.items():
            w.writerows((name,j,format(V[j],'036x'),format(signature[j],'036x')) for j in L)
    names=['B','E_approx','E2_approx']
    poolidx=sorted(set(B+E+E2))
    with open('heuristics.csv','w',newline='') as fp:
        w=csv.writer(fp)
        w.writerow(['seed','n','list','wrong','B_wrong_list_right','B_right_list_wrong','exact_McNemar_p'])
        counts=collections.Counter()
        for u,target in shots(7777,5000):
            costs={j:wt(u^V[j]) for j in poolidx}
            wrong={k:choose(lists[k],costs)!=target for k in names}
            for k,x in wrong.items():
                counts[k]+=x
                counts[k+'-win']+=wrong['B'] and not x
                counts[k+'-loss']+=not wrong['B'] and x
        for k in names:
            a,b=counts[k+'-win'],counts[k+'-loss']
            p=min(1,2*sum(math.comb(a+b,i) for i in range(min(a,b)+1))/2**(a+b))
            row=[7777,5000,k,counts[k],a,b,p]
            print(row)
            w.writerow(row)
if __name__=='__main__':check_heuristics()
