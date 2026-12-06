from itertools import product
from fractions import Fraction as Q
import json
from series import input_B,shift,der,divide,add
def delta(p,B):
    a=[x%p for x in B]
    for n in range(1,p+1):
        assert B[n]%p==0
        if n*p<len(a):a[n*p]=(a[n*p]-B[n]//p)%p
    return a
def coordinate(p,d,targets):
    N=p*p+p-1
    B=input_B(p,d,N,p*p); D=delta(p,B)
    H=D[p+1]; assert H and not any(D[:p+1])
    target=[0]*(N+1);target[p+1]=H
    for j in targets:target[j]=1
    U=[0]*(N+1)
    for _ in range(20):
        err=add(target,shift(D,U,p,N),p,N,-1)
        if not any(err):break
        h=divide(err,shift(der(D),U,p,N),p,N-p)
        assert not any(h[:2]) and any(h)
        U=add(U,h,p,N)
    else: raise ArithmeticError('Newton did not converge')
    G=shift(B,U,p*p,N)
    assert delta(p,G)==target
    return G,target
def options(p,S):
    L=max(j for j in S if j%p or j==2*p)
    A=[]
    for j in S:
        if j%p or j==2*p:A.append((j,))
        else:
            k=j//p
            A.append((k,j) if j<=L else (k,))
    return L,A
def repair(p,B,target,where):
    M=p*p; G=B.copy()
    for j,chosen in zip(target,where):
        assert j in target and chosen!=0
        if j%p or j==2*p:
            assert j==chosen
            G[j]=0
        elif chosen==j:
            G[j]=(G[j//p]//p)%p
        else:
            assert chosen==j//p
            G[chosen]=p*(G[j]%p)%M
    assert not any(delta(p,G))
    assert {i for i in range(len(G)) if G[i]!=B[i]}==set(where)
def at_infinity_checks(p):
    # Independently validate the comparisons of integer valuations, including
    # every possible valuation of an integral coefficient at the first partner.
    D=p*p-1
    for r in range(p+3):
        v=p*r-D
        assert v!=2
        if r<p: assert v<0
        else:
            w=min(2,v)
            assert w in (1,2) and p*w-D<0
            assert p*p*r-2*D>0
    assert 2*p**3-3*D>0
    assert p*p*p-2*D>0
    assert p-D<0
    # At the highest p-unit degree N, a pole crosses two steps, not one.
    assert p*p-D==1 and p*(p*p-D)-D<0
out=[]
for p,d in [(7,4),(11,6),(17,6),(23,4),(23,6),(23,8),(23,12)]:
    at_infinity_checks(p)
    for t in ([],[2*p],[3*p,p*p],[2*p,3*p,4*p,p*p,p*p+p-1]):
        B,D=coordinate(p,d,t);S=[i for i,c in enumerate(D) if c]
        L,groups=options(p,S)
        supports=[]
        for w in product(*groups):
            repair(p,B,S,w)
            assert len(set(w))==len(S) and max(w)==L
            supports.append(sorted(w))
        assert len(supports)==len({tuple(s) for s in supports})==2**sum(len(g)==2 for g in groups)
        out.append(dict(p=p,d=d,defect=S,degree=L,monomials=len(S),supports=supports))
print(json.dumps(out,indent=2))
