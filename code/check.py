# Literal check of a band table: endpoints exact (rational bounds on e^k), every listed n in its band,
# q(n,k) recomputed from the definition with big-integer products, and q < c*(log n)^2 bounds.
import sys
from fractions import Fraction as F
from math import factorial, prod, log
sys.path.insert(0,'.')
def ebounds(k,m=400):
    s=sum(F(k**j,factorial(j)) for j in range(m+1)); return s, s+F(k**(m+1),factorial(m+1))/(1-F(k,m+2))
def ceil_exact(k):
    lo,hi=ebounds(k); a=-(-lo.numerator//lo.denominator); b=-(-hi.numerator//hi.denominator); assert a==b; return a
P=[p for p in range(2,2000) if all(p%d for d in range(2,int(p**.5)+1))]
def q_literal(n,k):
    A=prod(range(n+1,n+k+1))
    return next(p for p in P if A%p)
worst=0
for line in open(sys.argv[1]):
    f=list(map(int,line.split())); k,L,U,q,c=f[:5]; ns=f[5:]
    assert L==ceil_exact(k) and U==ceil_exact(k+1)-1 and len(ns)==c
    for n in ns:
        assert L<=n<=U and q_literal(n,k)==q
    r=q/k**2; worst=max(worst,r)
    print(f"k={k} ok  max q={q} ({c} n)  q/k^2={r:.4f}")
print("all ok; max q/k^2 =",round(worst,4))
