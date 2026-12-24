import sys; sys.path.insert(0,'.')
from claims import claims
from bounds import ceil_e
def primes(N):
    s=bytearray([1])*(N+1); s[0]=s[1]=0
    for i in range(2,int(N**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(N+1) if s[i]]
PR=primes(5000)
def q_literal(n,k):
    P=1
    for i in range(1,k+1): P*=n+i
    for p in PR:
        if P%p: return p
for k,(mq,lst) in claims.items():
    L=ceil_e(k); U=ceil_e(k+1)-1
    for n in lst:
        q=q_literal(n,k); inb = L<=n<=U
        print(k,n,q,"OK" if (q==mq and inb) else "FAIL", "inband" if inb else "OUT")
