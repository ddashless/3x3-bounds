# Replays sample.txt on a sticker model that shares no code with the search: X A W must equal B, W at most 15 turns.
import itertools,collections
st=[(p,tuple(p[i] if i==a else 0 for i in range(3))) for p in itertools.product((-1,0,1),repeat=3) if sum(map(abs,p))>1 for a in range(3) if p[a]]
ix={s:i for i,s in enumerate(st)}
def rot(v,ax,k):
    v=list(v);a,b=(ax+1)%3,(ax+2)%3
    for _ in range(k%4): v[a],v[b]=v[b],-v[a]
    return tuple(v)
def turn(m):
    ax,r=divmod(m,15);a,b=divmod(r+1,4)
    return [ix[(rot(p,ax,k),rot(n,ax,k))] for p,n in st for k in [a if p[ax]==1 else 4-b if p[ax]==-1 else 0]]
T=[turn(m) for m in range(45)];assert len(st)==48
def run(w):
    s=list(range(48))
    for m in w: t=T[m];s=[t[q] for q in s]
    return s
L=[list(map(int,l.split()))[1:] for l in open('sample.txt')]
bad=0;H=collections.Counter()
for i in range(0,len(L),4):
    X,A,W,B=L[i:i+4];H[len(W)]+=1
    bad+=len(W)>15 or len(A)>1 or run(X+A+W)!=run(B) or any(m//15!=1 and any(q%2 for q in divmod(m%15+1,4)) for m in B)
print('sequences',len(L)//4,'bad',bad,'lengths',sorted(H.items()))
