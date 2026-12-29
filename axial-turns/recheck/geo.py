# Builds the cube from 3D geometry and writes the six quarter turns as cubie tables.
import itertools
F={'U':(0,0,1),'D':(0,0,-1),'F':(0,-1,0),'B':(0,1,0),'R':(1,0,0),'L':(-1,0,0)}
N={v:k for k,v in F.items()}
def add(s): return tuple(sum(F[c][i] for c in s) for i in range(3))
def cross(a,b): return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def cw(axis,v): # clockwise seen from outside: rotate by -90 about axis
    p=dot(axis,v); par=tuple(p*x for x in axis); per=tuple(v[i]-par[i] for i in range(3))
    c=cross(per,axis); return tuple(par[i]+c[i] for i in range(3))
def corner(a,b,c): # U/D facelet first, then clockwise
    n=[F[x] for x in (a,b,c)]
    return a+b+c if dot(cross(n[0],n[1]),n[2])<0 else a+c+b
C=[corner(*x) for x in ("UFR","UFL","UBL","UBR","DFR","DFL","DBL","DBR")]
E="UF DF UB DB UL DL UR DR FR FL BL BR".split()
def table(P,face):
    k=len(P[0]); perm=[];ori=[]
    src={}
    for j,s in enumerate(P):
        if face in s: src[j]=[N[cw(F[face],F[c])] for c in s]
        else: src[j]=list(s)
    for i,t in enumerate(P):
        for j,s in src.items():
            if set(s)==set(t): perm.append(j); ori.append(t.index(s[0]))
    return perm,ori
o=open("geo.h","w")
# face order U D F B L R ; axis a = faces 2a, 2a+1 ; new[i]=old[perm[i]]
for nm,P in (("C",C),("E",E)):
    T=[table(P,f) for f in "UDFBLR"]
    n=len(P)
    for z,w in ((0,"P"),(1,"O")):
        o.write("static const unsigned char %s%s[6][%d]={%s};\n"%(nm,w,n,",".join("{"+",".join(map(str,t[z]))+"}" for t in T)))
# sticker maps of the rotation (x,y,z)->(z,x,y), used only to look at a position along another axis
def rc(ch): v=F[ch]; return N[(v[2],v[0],v[1])]
for nm,P in (("C",C),("E",E)):
    k=len(P[0]); m=[]
    for s in P:
        for ch in s:
            t=[rc(x) for x in s]; j=[i for i,q in enumerate(P) if set(q)==set(t)][0]; m.append(j*k+P[j].index(rc(ch)))
    o.write("static const unsigned char R%s[%d]={%s};\n"%(nm,len(m),",".join(map(str,m))))
o.write("static const unsigned char RF[6]={%s};\n"%",".join(str("UDFBLR".index(rc(f))) for f in "UDFBLR"))
