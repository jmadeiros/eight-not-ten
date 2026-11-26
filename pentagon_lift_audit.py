import itertools as it
import math
from functools import reduce
from pathlib import Path
import json,sys
B=((51,0,0),(15,49,0),(-41,30,0),(-40,-28,0),(14,-47,0),(50,0,50),(14,47,50),(-39,29,50),(-40,-28,50),(16,-47,50))
L=tuple(x+(0,) for x in B)+tuple(tuple(-t for t in x)+(1,) for x in B)
def det(A):
 if len(A)==1:return A[0][0]
 return sum((-1)**j*x*det([row[:j]+row[j+1:] for row in A[1:]]) for j,x in enumerate(A[0]))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def facets(P):
 d=len(P[0]); R=set()
 for S in it.combinations(P,d):
  D=[tuple(a-b for a,b in zip(v,S[0])) for v in S[1:]]
  n=tuple((-1)**j*det([row[:j]+row[j+1:] for row in D]) for j in range(d))
  if not any(n):continue
  M=dot(n,S[0]); dif=[dot(n,x)-M for x in P]
  if not any(dif) or min(dif)<0<max(dif):continue
  if max(dif)>0:n=tuple(-a for a in n); M=-M
  q=reduce(math.gcd,n);R.add((tuple(a//q for a in n),M//q))
 return sorted(R)
nonadj=[(0,2),(0,3),(1,3),(1,4),(2,4)]
cross=list(it.product(range(5),range(5,10)))
BD=[(-15657,117,-390550),(301,0,-21270),(0,5801,100),(105,-315,100),(-126,0,100)]
LD=[(-1577,6582,-216342,240),(0,26165,10,1000),(631,-33869,10,1000),(-21082,0,10,1000)]
LD=LD+[tuple(-a for a in x) for x in LD]
def verify_case(P,sets,dirs,cert=None):
 F=facets(P); N=sorted({n for n,c in F})
 incid=[set(N.index(n) for n,c in F if dot(n,x)==c) for x in P]
 covers=[tuple(i for i,v in enumerate(incid) if all(dot(N[j],D)<0 for j in v)) for D in dirs]
 assert set().union(*map(set,covers))==set(range(len(P)))
 if cert is None:
  import numpy as np
  import sympy as sp
  from scipy.optimize import linprog
  cert=[]
  for S in sets:
   I=sorted(set().union(*(incid[i] for i in S)))
   mat=np.array([N[j] for j in I],dtype=float)
   out=linprog(np.zeros(len(I)),A_eq=np.vstack([mat.T,np.ones(len(I))]),b_eq=[0]*len(P[0])+[1],bounds=(0,None),method='highs')
   assert out.success
   J=[I[j] for j,c in enumerate(out.x) if c>1e-8]
   M=sp.Matrix([(*N[j],1) for j in J]).T
   V=list(M.gauss_jordan_solve(sp.Matrix([0]*len(P[0])+[1]))[0])
   assert all(x.is_Rational and x>0 for x in V)
   scale=math.lcm(*(int(x.q) for x in V))
   cert.append([(j,int(x*scale)) for j,x in zip(J,V)])
 for S,proof in zip(sets,cert,strict=True):
  I=set().union(*(incid[i] for i in S));assert all(j in I and c>0 for j,c in proof)
  assert proof and all(sum(c*N[j][k] for j,c in proof)==0 for k in range(len(P[0])))
 print(len(P),'vertices',len(F),'exact facets',len(sets),'exact obstructions; covers',covers)
 return cert
path=Path('pentagon_lift_gordan.json')
stored=json.loads(path.read_text()) if path.exists() and '--discover' not in sys.argv else [None,None]
cert=[verify_case(B,nonadj+cross+[tuple(range(5,10))],BD,stored[0]),
      verify_case(L,nonadj+cross+[(i,i+10) for i in range(10)],LD,stored[1])]
if '--discover' in sys.argv:path.write_text(json.dumps(cert)+'\n')
