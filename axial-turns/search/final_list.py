# Builds the list for check_final from the logs: only groups logged ok, with coset and axis equal to the plan, and blocks logged full.
import glob
plan=[tuple(l.split()) for l in open('plan.txt')];ok=set()
for f in glob.glob('logs/atm-*.log'):
    if 'single' in f or 'near' in f: continue
    for l in open(f):
        w=l.split()
        if len(w)>4 and w[1]=='ok':
            i=int(w[0]);assert (w[2],w[3])==plan[i],l
            tail=l.split('K')[-1];assert '-> 0 ' in tail or ' left 0 ' in tail,l
            ok.add(i)
words=open('planwords.txt').read().splitlines()
print('groups ok',len(ok),'missing',[i for i in range(len(plan)) if i not in ok][:20])
open('final.txt','w').write('\n'.join(words[i] for i in sorted(ok))+'\n'+open('singlewords.txt').read())
