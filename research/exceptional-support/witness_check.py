"""Independent exact rational coefficient generation, then modular Horner
composition of the scaled series. Verifies both Pareto witnesses, not an
exponential truncation. All-order sufficiency follows from NOTE.md.
"""
from fractions import Fraction as Q
from math import comb
import json,sys

def red(x,p):
    return x.numerator*pow(x.denominator,-1,p)%p

def mul(A,B,K,p):
    C=[0]*(min(K+1,len(A)+len(B)-1))
    for i,a in enumerate(A[:K+1]):
        if a:
            for j,b in enumerate(B[:K+1-i]):
                if b:C[i+j]=(C[i+j]+a*b)%p
    return C

def horner(C,H,d,K,p):
    A=[1]
    for i in range(d):A=mul(A,H,K,p)
    A=[0]+A
    G=[0]
    for f in reversed(C[:K+1]):
        G=mul(G,A,K,p);G[0]=(G[0]+f)%p
    return G+[0]*(K+1-len(G))

def run(d,p,H,expected,F):
    D=p*p-1;N=D+p;M=2*D+p
    # t=b^d; the unscaled G coefficients up to p, pG through N,
    # and p²G through M are obtained from separate exact reductions.
    low=horner([red(f,p) for f in F[:p//d+1]],H,d,p//d,p)
    G1=horner([red(p*f,p) for f in F[:N//d+1]],H,d,N//d,p)
    G2=horner([red(p*p*f,p) for f in F[:M//d+1]],H,d,M//d,p)
    W={};U={};V={}
    for k in range(1,len(G1)):
        if k%p==0:
            w=(G1[k]-low[k//p])%p
            if w:W[d*k//p]=w
        elif G1[k]:U[d*k]=G1[k]
    for k in range(1,len(G2)):
        if G2[k]:assert k%p==0;V[d*k//p]=G2[k]
    support=sorted(list(W)+list(U)+[p*k for k in V]);assert (max(support),len(support))==expected
    T={n:G1[p*n//d] for n in W}
    return dict(d=d,p=p,coordinate=H,support=support,profiles=[W,U,V],degree=max(support),terms=len(support),low_replacements=T)
if __name__=='__main__':
    d,p=10,47;K=(2*(p*p-1)+p)//d;h=[Q(comb(2*j,j),4**j) for j in range(K)]
    F=[Q(0)]+[sum(h[j]*h[k-1-j]/(d*j+d-1) for j in range(k))/(d*k) for k in range(1,K+1)]
    rows=[]
    for H,expect in [([1,9,21,12,31],(2350,10)),([1,21,31,19,41],(2820,9))]:
        r=run(d,p,H,expect,F);rows.append(r);print(r,file=sys.stderr,flush=True)
    print(json.dumps(rows,indent=2,sort_keys=True))
