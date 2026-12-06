"""Minimal support subject to minimal degree, invisible exceptional class.
All polynomial operations over F_p. Independent optional exact fraction convolution.
"""
from math import isqrt, comb
from fractions import Fraction
import json, sys

def prime(p): return p>=2 and all(p%q for q in range(2,isqrt(p)+1))
def strip(a,p):
    v=0
    while a%p==0: a//=p;v+=1
    return v,a%p

def coeffs(d,p,N):
    # B_1=1/(d-1), B_(k+1)/B_k=(dk+d/2-1)/(dk+d-1)
    v,u=strip(d-1,p);v=-v;u=pow(u,-1,p);out={}
    for k in range(1,N//d+1):
        a,b=strip(d*k,p);out[d*k]=(v-a,u*pow(b,-1,p)%p)
        a,b=strip(d*k+d//2-1,p);c,f=strip(d*k+d-1,p)
        v+=a-c;u=u*b*pow(f,-1,p)%p
    return out

def profiles(d,p,C):
    D=p*p-1;N=D+p;M=2*D+p
    def r(n,j):
        if n not in C:return 0
        v,a=C[n];assert v+j>=0,(n,v,j)
        return a if v+j==0 else 0
    W={k:(r(p*k,1)-r(k,0))%p for k in range(d,p+1)}
    U={n:r(n,1) for n in range(1,N+1) if n%p}
    V={n//p:r(n,2) for n in range(1,M+1) if n%p==0}
    return tuple({n:v for n,v in A.items() if v} for A in (W,U,V))

def mul(A,B,L,p):
    out=[0]*(L+1)
    for i,a in enumerate(A[:L+1]):
        if a:
            for j,b in enumerate(B[:L+1-i]):
                out[i+j]=(out[i+j]+a*b)%p
    return out

def power(A,n,L,p):
    B=[1]
    while n:
        if n&1:B=mul(B,A,L,p)
        n//=2
        if n:A=mul(A,A,L,p)
    return B

def compose(A,H,cap,p):
    out={}
    for n,a in A.items():
        if n>cap:continue
        for i,c in enumerate(power(H,n,cap-n,p)):
            if c:out[n+i]=(out.get(n+i,0)+a*c)%p
    return {n:a for n,a in sorted(out.items()) if a}

def normalize(A,H,cap,p,start=1):
    n=min(A);h=A[n];inv=pow(n*h%p,-1,p)
    for j in range(start,cap-n+1):
        assert H[j]==0
        c=compose(A,H,n+j,p).get(n+j,0)
        H[j]=-c*inv%p
    return H

def solve(d,p,C=None):
    assert d>=4 and d%2==0 and prime(p) and p>d and p*p%d==d-1 and d//2<(-pow(p,-1,d)%d)<d-1
    D=p*p-1;N=D+p;M=2*D+p;h=d*((p+d-1)//d);b=h-p;L=p-b-1;n=p*p+1
    assert 3<=b<d and b%2==1 and p-d<=L
    if C is None:C=coeffs(d,p,M)
    W,U,V=profiles(d,p,C)
    assert min(W)==d and min(U)==n and min(V)==h
    H=[1]+[0]*(p-2)
    normalize(V,H,2*p,p)
    # Coefficients through L are forced by degree bound; at L+1 the symmetry yields zero.
    assert H[L+1]==0
    assert all(not c or j%d==0 for j,c in enumerate(H))
    W1=compose(W,H,p,p);U1=compose(U,H,n+L,p)
    assert W1 and U1
    normalize(U,H,N,p,start=L+2)
    assert all(not c or j%d==0 for j,c in enumerate(H))
    VV=compose(V,H,2*p,p);UU=compose(U,H,N,p);WW=compose(W,H,p,p)
    assert VV=={h:V[h]} and UU==U1 and WW==W1
    return dict(d=d,p=p,n0=p*h,forced_jet_length=L,minimum_terms_at_minimum_degree=1+len(WW)+len(UU),W=WW,U=UU,V=VV,phi={j+1:c for j,c in enumerate(H) if c},original_counts=[len(W),len(U),len(V)])

def convolve(d,p,M):
    K=M//d;h=[Fraction(comb(2*j,j),4**j) for j in range(K)];out={}
    for k in range(1,K+1):
        c=sum(h[j]*h[k-1-j]/(d*j+d-1) for j in range(k))/(d*k)
        a,u=strip(c.numerator,p);b,v=strip(c.denominator,p);out[d*k]=(a-b,u*pow(v,-1,p)%p)
    return out

def main():
    rows=[]
    for d in range(4,61,2):
        for p in range(d+1,220):
            if prime(p) and p*p%d==d-1 and d//2<(-pow(p,-1,d)%d)<d-1:
                rec=solve(d,p);rows.append(rec);print(d,p,rec['n0'],rec['minimum_terms_at_minimum_degree'],rec['original_counts'],file=sys.stderr,flush=True)
    independent=[]
    for d,p in [(10,17),(10,37),(26,47),(10,47)]:
        M=2*(p*p-1)+p;C=convolve(d,p,M)
        assert C==coeffs(d,p,M);assert solve(d,p,C)==solve(d,p)
        independent.append([d,p,len(C)])
    print(json.dumps(dict(cases=rows,independent_convolution=independent),indent=2,sort_keys=True))
if __name__=='__main__':main()
