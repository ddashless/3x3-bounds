# Checks that the saved counts add up and nothing was left open. It does not repeat the search. Run from this folder.
import csv,os,re
plan=[l.split() for l in open('search/plan.txt')]
g=list(csv.DictReader(open('groups.csv')))
assert len(plan)==len(g)==1141 and all([r['block'],r['axis']]==p and int(r['line'])==i for i,(r,p) in enumerate(zip(g,plan)))
left=sum(int(r['leftovers']) for r in g); assert left==53837924
print('1141 groups,',left,'leftovers')
lf=re.findall(r'^SOLVED (\d) positions (\d+) of (\d+) open (\d+)',open('leftovers/lf.log').read(),re.M); assert len(lf)==24
tot=bad=0
for s in range(8):
    t=open('leftovers/fix-%d.log'%s).read(); a,b=map(int,re.search(r'share %d of 8: leftovers (\d+), .*not fine (\d+),'%s,t).groups())
    assert 'open cosets 78625656 ' in t and '0 missing, leftovers %d\n'%left in t and t.rstrip().endswith('DONE') and os.path.getsize('leftovers/f%d.bin'%s)==128*b
    n=b
    for r in range(3):   # three rounds, each starts with what the one before left open
        k,x,y,o=map(int,lf[8*r+s]); assert k==s and x==y==n; n=o
    assert n==0; tot+=a; bad+=b
assert tot==54196050 and bad==31445; print('8 shares,',bad,'positions without a good view, 0 left')
o=sum(int(r['open']) for r in csv.DictReader(open('last-positions/open-after-13.csv')))
f=[tuple(map(int,x)) for x in re.findall(r'^SOLVED (\d+) positions (\d+) of (\d+) open (\d+)',open('last-positions/fin.log').read(),re.M)]
assert [x[0] for x in f]==list(range(10)) and all(a==b==os.path.getsize('last-positions/c%03d.bin'%i)//128 and z==0 for i,a,b,z in f) and sum(x[1] for x in f)==o==1161
print('last',o,'positions, 0 left')
