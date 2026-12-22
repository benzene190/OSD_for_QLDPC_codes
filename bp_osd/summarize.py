import csv,statistics,collections,glob
for file in sorted(glob.glob("t.*.csv")):
    groups=collections.defaultdict(list)
    for r in csv.DictReader(open(file)):
        groups[r['stage'],r['list']].append(float(r['ns_per_shot']))
    for k,l in groups.items():
        print(file,*k,len(l),round(statistics.median(l)),round(min(l)),round(max(l)))
