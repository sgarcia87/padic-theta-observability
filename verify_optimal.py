"""Exact checks for optimal ramified theta corrections. Python 3.8+, stdlib."""
from fractions import Fraction as Q
from math import comb, isqrt
from collections import Counter


def prime(p):
    return p >= 2 and all(p % j for j in range(2, isqrt(p)+1))


def vp(x, p):
    if not x:
        return float('inf')
    x = Q(x)
    a,b = x.numerator,x.denominator
    v = 0
    while a % p == 0:
        a //= p
        v += 1
    while b % p == 0:
        b //= p
        v -= 1
    return v


def residue(x, p):
    x = Q(x)
    assert x.denominator % p
    return x.numerator * pow(x.denominator,-1,p) % p


def coeff(d, K):
    B = Q(1,d-1)
    C = [Q(0)]
    for k in range(1,K+1):
        C.append(B/(d*k))
        B *= Q(d*k+d//2-1,d*k+d-1)
    return C


def valuation(d,p,k):
    n = d*k
    v = -vp(k,p)
    q = p
    s = 1
    while q <= n:
        b = k % q
        if s % 2:
            j = (q+1)//d
            v -= int(j <= b < j+(q+1)//2)
        else:
            j = q-(q-1)//d
            v += int(j+(q+1)//2-q <= b < j)
        q *= p
        s += 1
    return v


def prediction(d,p):
    m = (p+1)//d-1
    A,B = 1,pow(d-1,-1,p)
    bad = []
    for k in range(1,m+1):
        if ((2*d*k-d+2)*A-(d-2)*B)%p:
            bad.append(d*k)
        if k < m:
            A = A*(d*k-d//2+1)*pow(d*k+1,-1,p)%p
            B = B*(d*k+d//2-1)*pow(d*k+d-1,-1,p)%p
    return (p+1)*(p+1-d//2),(p+1)**2//(2*d)+len(bad),bad


def check(d,p):
    D = p*p-1
    L,N,bad = prediction(d,p)
    K = (D+d*p)//d
    C = coeff(d,K)
    h = [Q(comb(2*j,j),4**j) for j in range(12)]
    for k in range(1,13):
        assert C[k] == sum(h[j]*h[k-1-j]/(d*j+d-1) for j in range(k))/(d*k)
    m = (p+1)//d-1
    mandatory = [d*(a*p+b) for a in range(m+1)
                 for b in range(m+1,m+2+(p-1)//2)]
    assert mandatory[-1] == L
    assert mandatory == [d*k for k in range(1,K+1) if k%p and d*k+D*vp(C[k],p)<=0]
    for k in range(1,K+1):
        assert vp(C[k],p)==valuation(d,p,k)
    # Exercise the valuation formula beyond the exponential truncation.
    for n in range(L+d,3*p*p+d,d):
        assert n+D*valuation(d,p,n//d)>=p+1
    R = C.copy()
    for n in mandatory:
        R[n//d]=Q(0)
    for k in range(1,m+1):
        n=d*k
        r=residue(p*C[k*p],p)
        assert (r!=residue(C[k],p)) == (n in bad)
        if n in bad:
            R[k]=Q(r)
    W=[Q(1)]
    for k in range(1,K+1):
        W.append(sum(j*R[j]*W[k-j] for j in range(1,k+1))/k)
    assert all(d*k+D*vp(w,p)>=0 for k,w in enumerate(W))
    assert len(mandatory)+len(bad)==N
    return L,N,K


def sigma_bridge(K=8):
    # a=t*A(t^6), a''=-3 a^5; derive f, and independently
    # check (log sigma)''=-1/a^2 for sigma=a*exp(2f).
    def mul(a,b):
        return [sum(a[i]*b[k-i] for i in range(k+1)) for k in range(K+1)]
    one=[Q(1)]+[Q(0)]*K
    def power(a,n):
        out=one.copy()
        for _ in range(n):out=mul(out,a)
        return out
    A=one.copy()
    for k in range(1,K+1):
        A[k]=-3*power(A,5)[k-1]/(6*k*(6*k+1))
    X=one.copy() # reciprocal of A, so wp=t^-2 * X^2
    for k in range(1,K+1):
        X[k]=-sum(A[j]*X[k-j] for j in range(1,k+1))
    wp=power(X,2)
    A4=power(A,4)
    f=[Q(0)]+[A4[k-1]/(6*k*(6*k-1)) for k in range(1,K+1)]
    # log(A) via A'/A (with the variable t^6)
    logA=[Q(0)]+[sum(j*A[j]*X[k-j] for j in range(1,k+1))/k
                     for k in range(1,K+1)]
    # log(sigma/t) is independently fixed by -wp+1/t^2.
    logSig=[Q(0)]+[-wp[k]/(6*k*(6*k-1)) for k in range(1,K+1)]
    assert logSig==[a+2*b for a,b in zip(logA,f)]
    return K


def census(cap=30000):
    hist=Counter()
    for p in range(7,cap+1,4):
        if not prime(p):continue
        L,N,bad=prediction(4,p)
        hist[(p-3)//4-len(bad)]+=1
    return dict(sorted(hist.items()))


if __name__=='__main__':
    pairs=((4,7),(4,11),(4,19),(4,23),(4,31),(4,43),
           (6,11),(6,17),(6,23),(6,29),(6,41),(6,47),
           (8,23),(8,31),(10,19),(10,29),(12,23),(14,41),(16,31))
    for d,p in pairs: print(d,p,*check(d,p))
    print('Sigma identity: exact coefficients checked',sigma_bridge())
    print('Lemniscatic census:',census())
