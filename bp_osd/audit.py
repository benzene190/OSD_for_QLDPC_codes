import csv, sys
for file in sys.argv[1:]:
    print(file)
    a={}
    for r in csv.DictReader(open(file)):
        a.setdefault((r['p'],r['bp_wrong'],r['basis']),{})[r['list']]=r
    for (p,w,b),s in a.items():
        print(p,w,b,*[s[k]['errors_fallback'] for k in ['OSD0','singles','prefix179','local179','CS41','local899','full']],*[s['local179'][k] for k in ['lost_vs_prefix179','gained_vs_prefix179','gained_if_prefix179_covered']])
