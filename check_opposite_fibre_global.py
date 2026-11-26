import sympy as S
from fractions import Fraction as Q
from itertools import combinations
from functools import reduce
from math import gcd
X=[(51,0,0),(15,49,0),(-41,30,0),(-40,-28,0),(14,-47,0),(50,0,50),(14,47,50),(-39,29,50),(-40,-28,50),(16,-47,50)]
P=[x+(0,) for x in X]+[tuple(-a for a in x)+(1,) for x in X]
def dot(a,b):return sum(u*v for u,v in zip(a,b))
def facets(X):
 d=len(X[0]); F=set()
 for V in combinations(X,d):
  a=V[0]; M=S.Matrix([[b[i]-a[i] for i in range(d)] for b in V[1:]])
  n=tuple((-1)**i*int(M[:,[j for j in range(d) if i!=j]].det()) for i in range(d))
  if not any(n):continue
  if any(dot(n,x)>dot(n,a) for x in X):n=tuple(-v for v in n)
  if any(dot(n,x)>dot(n,a) for x in X):continue
  g=reduce(gcd,n); n=tuple(v//g for v in n); F.add((n,dot(n,a)))
 return sorted(F)


FB,FP=facets(X),facets(P)
IB=[tuple(n for n,h in FB if dot(n,x)==h) for x in X]
IP=[tuple(n for n,h in FP if dot(n,x)==h) for x in P[:10]]
assert all(S.Matrix(I).rank()==3 for I in IB)
assert all(S.Matrix(I).rank()==4 for I in IP)
DB=((1,Q(3,4),-200),(-1,-1,1),(10,-Q(7,2),1),(-10,10,1),(-10,10,-1))
DP=((Q(3,2),17,-Q(1267,2),1),(-Q(52,5),-Q(43,5),-Q(94,5),1),(10000,-Q(7061,2),-Q(1,2),1),(-10000,10000,-49,1))
good=lambda nlist,v: all(dot(n,v)<0 for n in nlist)
for I,D in [(IB,DB),(IP,DP)]:
 print('illuminated groups:',[[i for i,N in enumerate(I) if good(N,v)] for v in D])
 assert all(any(good(N,v) for v in D) for N in I)
# For each partition tested, save a short certificate of strict infeasibility
# for one of its parts: a positive rational dependence of at most 4 active outward normals.
def gordan(ids):
 N=sorted(set(n for i in ids for n in IB[i]))
 for k in range(2,5):
  for A in combinations(N,k):
   if k==2:
    if tuple(-x for x in A[0])==A[1]:return A,(1,1)
    continue
   L=S.Matrix(A).T.nullspace()
   if len(L)!=1:continue
   q=tuple(L[0])
   if max(q)<0:q=tuple(-v for v in q)
   if min(q)>0:
    assert all(sum(w*n[i] for w,n in zip(q,A))==0 for i in range(3))
    return A,q
 return None
cycle=(0,2,4,1,3)
for x,y in zip(cycle,cycle[1:]+cycle[:1]):
 W=gordan((x,y))
 assert W,(x,y)
 print('bottom odd-cycle edge',x,y,*W)
T=gordan((6,8,9))
assert T
print('top one-direction obstruction, vertices (6,8,9):',T)
print('Exact: ordinary I(B)=5; opposite I(P)=8 (see dimension lower).')
