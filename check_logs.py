"""Checks that the saved logs cover the whole list. It does not repeat the search. Run from this folder: python3 check_logs.py"""
import glob
plan=[l.split() for l in open('search/plan.txt')]
ok=set()
for f in glob.glob('logs/atm-[0-3]*.log')+['logs/atm-first.log']:
    for l in open(f):
        w=l.split(); i=int(w[0])
        assert w[1]=='ok' and w[2:4]==plan[i],l
        last=l.split(' K')[-1]; assert '-> 0 ' in last or ' left 0 ' in last,l   # the last attempt leaves nothing open
        ok.add(i)
single=[l.split()[0] for l in open('logs/atm-single.log') if ' full within ' in l and int(l.split(' full within ')[1].split()[0])<=19]
listed=[l.split()[:2] for l in open('final.txt')]
groups={int(i) for i,a in listed if a!='-1'}; singles=[i for i,a in listed if a=='-1']
assert groups==ok and len(groups)==5551 and sorted(singles)==sorted(single) and len(singles)==49
print('groups',len(groups),'single blocks',len(singles),'all closed; left out of the plan:',sorted(set(range(len(plan)))-ok))
assert open('logs/cover_final.log').read().rstrip().endswith('lines 5600 uncovered 0 of 2217093120')
rows=[l.split() for f in glob.glob('recheck/logs/*.log') for l in open(f)]
bad=[r for r in rows if r[1]!='ok']; done={r[0] for r in rows if r[1]=='ok'}; want={i for i,a in listed}
print('second program:',len(done&want),'of',len(want),'closed, failed',len(bad)); assert not bad and done==want
