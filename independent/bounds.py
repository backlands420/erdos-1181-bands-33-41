from fractions import Fraction as F
from math import factorial
claims = {33:(214643579785917,583461742527454),34:(583461742527455,1586013452313430),
35:(1586013452313431,4311231547115195),36:(4311231547115196,11719142372802611),
37:(11719142372802612,31855931757113756),38:(31855931757113757,86593400423993746),
39:(86593400423993747,235385266837019985)}
def ebounds(k, N=400):
    # e^k = sum_{j<=N} k^j/j! + R, 0 < R <= k^(N+1)/(N+1)! * 1/(1-k/(N+2))
    S = sum(F(k**j, factorial(j)) for j in range(N+1))
    t = F(k**(N+1), factorial(N+1)); R = t / (1 - F(k, N+2))
    return S, S+R
def ceil_e(k):
    lo, hi = ebounds(k)
    c1 = -((-lo.numerator)//lo.denominator); c2 = -((-hi.numerator)//hi.denominator)
    assert c1 == c2 and lo.denominator!=1, (k,)
    return c1
if __name__=="__main__":
    ok=True
    for k in range(19,41):
        L = ceil_e(k); U = ceil_e(k+1)-1
        if k in claims:
            st = (L,U)==claims[k]; ok &= st
            print(k, L, U, "OK" if st else "MISMATCH", claims[k])
        else:
            print(k, L, U)
    print("all claimed bounds OK" if ok else "MISMATCH")
