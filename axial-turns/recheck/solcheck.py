# replay solutions of test.cpp in the sticker model: X m p must be in H, and equal the position w it claims
import re,io,contextlib
src=open('stickers.py').read().split("# atm counts")[0];exec(src)
def mine(k):  # my move id -> (owner axis,a,b)
  x,a,b=k//16,k>>2&3,k&3
  return (1,a,b) if x==0 else (2,a,b) if x==1 else (0,b,a)
X=[(0,3,0),(2,3,2),(1,1,3),(0,0,1),(1,2,1),(0,3,2),(2,1,2),(0,2,0)]
ok=0;names=dict();seen={}
for l in open('sols.txt'):
  a,b=l.split('|');w=list(map(int,a.split()));assert len(w)-1<=15
  g=np.arange(54)
  for t in X+[mine(k) for k in w if k&15]: g=g[mv(*t)]
  assert inH(g[None,:])[0]
  # position w as cubie table: compare piece colours place by place
  c=list(map(int,b.split()));C=["UFR","UFL","UBL","UBR","DFR","DFL","DBL","DBR"];E="UF DF UB DB UL DL UR DR FR FL BL BR".split()
  fv={'R':(1,0,0),'L':(-1,0,0),'U':(0,0,1),'D':(0,0,-1),'F':(0,-1,0),'B':(0,1,0)}
  loc=lambda s:tuple(sum(fv[q][i] for q in s) for i in range(3))
  for i in range(8):
    assert {pts[g[ix[(loc(C[i]),fv[q])]]][0] for q in C[i]}=={loc(C[c[i]])}
  for i in range(12):
    assert {pts[g[ix[(loc(E[i]),fv[q])]]][0] for q in E[i]}=={loc(E[c[8+i]])}
  ok+=1
print("replayed in sticker model:",ok)
