import json
from fractions import Fraction
from math import comb

def add(A,B,m,L,sign=1):
    return [(v+(sign*B[i] if i<len(B) else 0))%m for i,v in enumerate((A+[0]*(L+1))[:L+1])]

def conv(A,B,m,L):
    A=A[:L+1]; B=B[:L+1]
    if not any(A) or not any(B):return [0]*(L+1)
    w=((min(len(A),len(B))*(m-1)**2).bit_length()+7)//8
    aa=int.from_bytes(b''.join((x%m).to_bytes(w,'little') for x in A),'little')
    bb=int.from_bytes(b''.join((x%m).to_bytes(w,'little') for x in B),'little')
    z=(aa*bb)&((1<<(8*w*(L+1)))-1)
    a=z.to_bytes(w*(L+1),'little')
    return [int.from_bytes(a[i*w:(i+1)*w],'little')%m for i in range(L+1)]

def shift(B,U,m,L):
    # Evaluate B(a+U(a)) as a finite Taylor sum; no factorial division.
    U=[x%m for x in U[:L+1]]
    s=next((i for i,x in enumerate(U) if x),L+1)
    V=[1]; R=(B+[0]*(L+1))[:L+1]
    nz=[(n,b%m) for n,b in enumerate(B) if b%m]
    for j in range(1,L//s+1):
        a=[0]*(L+1-j*s)
        for n,b in nz:
            if j<=n<=L-j*s+j:a[n-j]=b*comb(n,j)%m
        V=conv(V,U,m,L)
        R=add(R,conv(a,V,m,L),m,L)
    return R

def der(B):return [i*x for i,x in enumerate(B) if i] or [0]

def divide(E,W,p,L):
    # W starts at t, so E/W is uniquely defined after discarding zero terms.
    t=next(i for i,x in enumerate(W) if x%p)
    assert not any(E[:t])
    a=[0]*(L+1); unit=pow(W[t],-1,p)
    for k in range(L+1):
        a[k]=((E[k+t] if k+t<len(E) else 0)-sum(W[i+t]*a[k-i] for i in range(1,min(k,len(W)-1-t)+1))) * unit%p
    return a

def vp(n,p):
    a=0
    while n%p==0:n//=p;a+=1
    return a

def input_B(p,d,T,M):
    b=[0]*(T+1); c=Fraction(1,d-1)
    for n in range(d,T+1,d):
        v=p*c/n
        assert v.denominator%p
        b[n]=v.numerator*pow(v.denominator,-1,M)%M
        c*=Fraction(n+d//2-1,n+d-1)
    return b

