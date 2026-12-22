"""Run from results/ or rerun/. Check integer identities and print the main comparisons."""
import csv, math
def read(name):
    with open(name) as f: return list(csv.DictReader(f))
def n(r,k):return int(r[k])
for j in range(6):
    for r in read('fixed%d.csv'%j):
        w=n(r,'w')
        a,b,c,d=[n(r,k) for k in ('both_correct','full_only','cert_only','both_wrong')]
        assert a+b+c+d==math.comb(144,w)
        assert not(w<3 and b+c+d)
        assert n(r,'plus100_vs_full_loss')-n(r,'plus100_vs_full_gain')==b-c+n(r,'plus100_lost')-n(r,'plus100_gain')
        if w==3:
            assert n(r,'rescued_of_full_only')>n(r,'top100_bound')
            if j==3:assert (a,b,c,d)==(431415,1517,153,54259)
print('All fixed-order counts checked.')
for file in ['basis.csv','basis_spa.csv']:
    a=read(file)
    for r in a:
        f=next(x for x in a if (x['basis'],x['p'],x['list'])==(r['basis'],r['p'],'full'))
        assert n(r,'errors_fallback')-n(f,'errors_fallback')==n(r,'full_only')-n(r,'list_only')
        if r['list'] not in ['full','prefix179']:
            z=next(x for x in a if (x['basis'],x['p'],x['list'])==(r['basis'],r['p'],'prefix179'))
            assert n(r,'errors_fallback')-n(z,'errors_fallback')==n(r,'lost_vs_prefix179')-n(r,'gained_vs_prefix179')
        assert n(r,'true_class_absent')<=n(r,'errors_fallback')
    print(file,'p=0.03, fallback errors. Columns are prefix179, local179, CS41, full, common BP errors.')
    for m in ['last','mean','minimum']:
        z={r['list']:r for r in a if r['basis']==m and r['p']=='.03'}
        print(m,*[z[k]['errors_fallback'] for k in ['prefix179','local179','CS41','full']],z['full']['bp_wrong'])
for file in ['high.csv','mean.csv','early5.csv','early10.csv']:
    for r in read(file):
        assert n(r,'errors')-n(r,'full_errors')==n(r,'full_only')-n(r,'short_only')
        assert n(r,'covered_full_only')<=n(r,'full_only')
        if r['p']=='.03' and r['list']=='899':
            print(file,'CS41 errors, full errors, full-only, of which already covered by CS41',r['errors'],r['full_errors'],r['full_only'],r['covered_full_only'])
for r in read('dhigh.csv'):
    if r['list']=='full':
        z=next(x for x in read('high.csv') if r['p']==x['p'] and x['list']=='3082')
        assert r['list_errors']==z['errors'] and r['fallback']==z['shots']
print('Paired identities checked.')
