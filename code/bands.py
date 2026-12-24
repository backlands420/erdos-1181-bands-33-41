# exact band endpoints L_k=ceil(e^k), U_k=ceil(e^(k+1))-1 using rational bounds on e^k
from fractions import Fraction as F
from math import factorial
def ebounds(k,m=400):
    s=sum(F(k**j,factorial(j)) for j in range(m+1))
    tail=F(k**(m+1),factorial(m+1))/(1-F(k,m+2))
    return s,s+tail
def ceil_exact(k):
    lo,hi=ebounds(k)
    a=-(-lo.numerator//lo.denominator); b=-(-hi.numerator//hi.denominator)
    assert a==b and lo!=a  # e^k is irrational; bounds tight enough to fix the ceiling
    return a
for k in range(20,51):
    print(k,ceil_exact(k),ceil_exact(k+1)-1)
