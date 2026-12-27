# Independent sticker model: 54 points in space, turns are real rotations. Counts positions h of H with X·s=h for |s|<=L.
import numpy as np, itertools
faces={'R':(0,1),'L':(0,-1),'U':(2,1),'D':(2,-1),'F':(1,-1),'B':(1,1)}
pts=[]
for ax in range(3):
  for s in (1,-1):
    for a,b in itertools.product((-1,0,1),repeat=2):
      o=[a,b];o.insert(ax,s);n=[0,0,0];n[ax]=s;pts.append((tuple(o),tuple(n)))
ix={p:i for i,p in enumerate(pts)}
def rot(v,ax,s): # clockwise from outside
  x=list(v);i,j=(ax+1)%3,(ax+2)%3
  # right-handed +90 about +ax: (i,j)->(-j,i); clockwise seen from + side is -90
  if s==1: x[i],x[j]=v[j],-v[i]
  else: x[i],x[j]=-v[j],v[i]
  return tuple(x)
def turn(f):
  ax,s=faces[f];g=np.arange(54)
  for (p,n),i in ix.items():
    if p[ax]==s: g[ix[(rot(p,ax,s),rot(n,ax,s))]]=i   # new[place]=old[source]
  return g
Q={f:turn(f) for f in faces}
def pw(f,k):
  g=np.arange(54)
  for _ in range(k): g=g[Q[f]]
  return g
def mv(ax,a,b):
  p,m=[('R','L'),('U','D'),('F','B')][ax];return pw(p,a)[pw(m,b)]
MV=[(ax,mv(ax,a,b)) for ax in range(3) for a in range(4) for b in range(4) if a or b]
nax=np.array([[abs(c) for c in n].index(1) for p,n in pts])
def inH(S): # S: rows of permutations. All stickers on U/D come from U/D; middle-edge stickers keep their axis
  up=np.where(nax==2)[0]
  mid=[i for i,(p,n) in enumerate(pts) if p[2]==0 and sum(map(abs,p))==2]
  ok=(nax[S[:,up]]==2).all(1)
  # middle places: a piece from the middle layer whose F/B sticker is on F/B
  for i in mid: ok&=(nax[S[:,i]]==nax[i])
  return ok
# atm counts of all positions
seen={np.arange(54,dtype=np.uint8).tobytes()};fr=[np.arange(54,dtype=np.uint8)];out=[1]
for d in range(3):
  nf=[]
  for x in fr:
    for a,m in MV:
      y=x[m];k=y.tobytes()
      if k not in seen: seen.add(k);nf.append(y)
  fr=nf;out.append(len(nf))
print("ATM positions by depth",out)
xs=[[],[(0,1,0)],[(0,1,0),(1,1,0)],[(2,1,2),(1,3,1),(0,1,0)]]
for i,X in enumerate(xs):
  g=np.arange(54)
  for t in X:g=g[mv(*t)]
  cur=[(-1,g[None,:].astype(np.uint8))];hs=set();w=0
  for L in range(6):
    for a,S in cur:
      s=S[inH(S)];w+=len(s);hs.update(r.tobytes() for r in s)
    print("count X%d L%d words %d distinct %d"%(i,L,w,len(hs)),flush=True)
    if L==5:break
    if L<4:cur=[(b,np.concatenate([S[:,m] for a,S in cur if a!=b for bb,m in MV if bb==b])) for b in range(3)] if L else [(b,np.concatenate([cur[0][1][:,m] for bb,m in MV if bb==b])) for b in range(3)]
    else:
      # last level in chunks to save memory
      for a,S in cur:
        for b,m in MV:
          if b!=a:
            T=S[:,m];s=T[inH(T)];w+=len(s);hs.update(r.tobytes() for r in s)
      cur=[]
