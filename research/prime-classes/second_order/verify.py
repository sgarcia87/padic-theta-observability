"""Exact checks for the second-order obstruction and the case (178,4217).
No external dependency. All lower bounds use the earlier three-profile theorem.
The arbitrary-jet prefix reduction is proved in NOTE.md, not inferred from sampling.
"""
from itertools import combinations
from math import isqrt, comb
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path
HERE=Path(__file__).resolve().parent

def prime(p):return p>=2 and all(p%q for q in range(2,isqrt(p)+1))
def unit(n,p):
    v=0
    while n%p==0:n//=p;v+=1
    return v,n%p

def residues(d,p,indices):
    # Separate numerator/denominator products, including their valuations.
    wanted=set(indices);out={};a=0;A=1;b,B=unit(d-1,p)
    for k in range(1,max(wanted)//d+1):
        n=d*k
        if n in wanted:
            v,u=unit(n,p);out[n]=(a-b-v,A*pow(B*u%p,-1,p)%p)
        v,u=unit(n+d//2-1,p);a+=v;A=A*u%p
        v,u=unit(n+d-1,p);b+=v;B=B*u%p
    assert set(out)==wanted
    return out

def red(a,b,p):return a*pow(b%p,-1,p)%p

def ratios(d,p):
    r=p%d;b=d-r;e=p+b;u=p*p+1
    assert p>=2*d and d//2<r<d-1 and p*p%d==d-1
    I=[u+j*d for j in range(3)]+[(e+j*d)*p for j in range(3)]
    C=residues(d,p,I)
    assert [C[i][0] for i in I]==[-1]*3+[-2]*3
    U=[C[i][1] for i in I[:3]];V=[C[i][1] for i in I[3:]]
    assert red(U[1],U[0],p)==red(1,2*(d+1),p)
    assert red(U[2],U[0],p)==red(3,8*(2*d+1),p)
    assert red(V[1],V[0],p)==red(b,2*(b+d),p)
    assert red(V[2],V[0],p)==red(3*b,8*(b+2*d),p)
    t=red(-1,2*(b+d),p)
    su=-(red(t,2,p)+red(3,8*(1+2*d),p))%p
    sv=-(red((b-1)*t*t,2,p)+red(t,2,p)+red(3,8*(b+2*d),p))%p
    A=d*d-5*d*b+d+4*b;B=d*d-4*d*b-3*b*b+2*d+b
    assert (su==sv)==(B%p==0)
    if A%p==0:assert su!=sv
    return dict(d=d,p=p,t=t,second_U=su,second_V=sv,first_collision=A%p==0)

def full_profiles(d,p):
    D=p*p-1;N=D+p;M=2*D+p
    # Only needed coefficients: no iteration through the missing nonmultiples of d.
    I=set(range(d,N+1,d))|set(range(d*p,M+1,d*p))
    C=residues(d,p,I)
    def c(n,j):
        v,a=C.get(n,(0,0));assert v+j>=0
        return a if v+j==0 else 0
    W={k:(c(p*k,1)-c(k,0))%p for k in range(d,p+1,d)}
    U={n:c(n,1) for n in range(d,N+1,d) if n%p}
    V={n//p:c(n,2) for n in range(d*p,M+1,d*p)}
    return [{n:a for n,a in A.items() if a} for A in (W,U,V)]

def mul(A,B,K,p):
    C=[0]*(K+1)
    for i,a in enumerate(A[:K+1]):
        for j,b in enumerate(B[:K+1-i]):C[i+j]=(C[i+j]+a*b)%p
    return C

def power(A,e,K,p):
    B=[1]+[0]*K
    while e:
        if e&1:B=mul(B,A,K,p)
        e//=2
        if e:A=mul(A,A,K,p)
    return B

def residual(A,H,step,cap,p):
    n=min(A);K=(cap-n)//step;C=[0]*(K+1)
    for k,a in A.items():
        if k>cap:break
        assert (k-n)%step==0
        j=(k-n)//step
        B=power(H,k%p,K-j,p)
        for i,b in enumerate(B):C[i+j]=(C[i+j]+a*b)%p
    return {n+i*step:c for i,c in enumerate(C) if c}

def roots(A,H,step,p):
    j=len(H);out=[]
    for Q in A:
        n=min(Q);v=residual(Q,H,step,n+j*step,p).get(n+j*step,0)
        out.append(-red(v,n*Q[n],p)%p)
    return out

def prefix(A,d,p):
    # Exhaust every admissible symmetric prefix with at most five extra terms.
    # Nonroots are all enumerated whenever their immediate cost can fit.
    ledger=[];budget=5
    def dfs(H,c):
        j=len(H)-1
        counts[j]+=1
        if j==3:
            R=roots(A,H,d,p);ledger.append(dict(H=H,cost=c,next_roots=R,
                minimum_fourth_cost=3-max(Counter(R).values())))
            return
        R=roots(A,H,d,p)
        for x in range(p) if budget-c>=3 else sorted(set(R)):
            q=c+sum(x!=r for r in R)
            if q<=budget:dfs(H+[x],q)
    counts=[0]*4;dfs([1],0)
    assert all(x['cost']+x['minimum_fourth_cost']>budget for x in ledger)
    assert min(x['cost'] for x in ledger)==5
    # Minimum extra cost through first two symmetric levels is three.
    # Nonroots at first order cost three, so only its roots need checking.
    R=roots(A,[1],d,p);two=[]
    for t in sorted(set(R)):
        R2=roots(A,[1,t],d,p);v=sum(t!=x for x in R)+3-max(Counter(R2).values());two.append([t,R2,v])
    assert min(x[2] for x in two)==3
    # j=d/2 is the only resonant nonsymmetric first index in the proof.
    # At j itself cost 3; at 2j and 3j only 2 further active terms are affordable.
    checked=0;resonances=[]
    for h in range(1,p):
        R=roots(A,[1,h],d//2,p)
        for t in sorted(set(R)):
            c=sum(t!=x for x in R)
            if c>2:continue
            R3=roots(A,[1,h,t],d//2,p);m=3-max(Counter(R3).values());checked+=1
            assert c+m>2,(h,t,c,R3)
            if c<=1:resonances.append([h,t,R,R3])
    assert counts==[1,4217,21076,14] and checked==12644
    return dict(symmetric_prefix_counts=counts,symmetric_three_order_leaves=ledger,
                first_two_orders=two,half_step_checked=checked,half_step_cost_one=resonances,
                global_support_lower=9)

def main():
    tested=[]
    for p in range(5,1001,2):
        if prime(p):
            for d in range(4,p//2+1,2):
                if d//2<p%d<d-1 and p*p%d==d-1:tested.append(ratios(d,p))
    assert len(tested)==101
    d,p=178,4217;D=p*p-1;A=full_profiles(d,p);caps=[p,D+p,2*p]
    r=ratios(d,p);assert r['first_collision'] and (r['second_U'],r['second_V'])==(1877,2556)
    assert roots(A,[1],d,p)==[3484,1708,3484]
    assert roots(A,[1,3484],d,p)==[3054,1877,2556]
    assert [len(x) for x in A]==[23,24,24]
    assert all((n-min(Q))%d==0 for Q in A for n in Q)
    assert all(min(Q)+4*d<=cap for Q,cap in zip(A,caps))
    result=prefix(A,d,p)
    # Independently normalize V in compressed variable x^d; theorem 2 fixes
    # its jet through L=p-b-1. No symmetric coefficient lies past L before the
    # end of either W or U in this example. Thus the theorem gives 47 globally
    # at degree n0, not merely in symmetric coordinates.
    H=[1];b=d-p%d;L=p-b-1;e=p+b
    for j in range(1,(caps[2]-min(A[2]))//d+1):H.append(roots(A,H,d,p)[2])
    assert (caps[0]-min(A[0]))//d==22 and (caps[1]-min(A[1]))//d==23
    assert L//d==23 and (caps[2]-min(A[2]))//d==23
    Q=[residual(X,H,d,cap,p) for X,cap in zip(A,caps)]
    assert list(map(len,Q))==[22,24,1]
    degree_opt=dict(degree=p*e,terms=sum(map(len,Q)),counts=list(map(len,Q)),H=H,profiles=Q)
    # Explicit feasible support, checked by ordinary truncated products rather
    # than the coefficient recurrence of the heuristic search.
    witness=json.loads((HERE/'upper_search.json').read_text());h=witness['H'];assert len(h)==24 and h[0]==1 and all(type(x)==int and 0<=x<p for x in h)
    Z=[residual(X,h,d,cap,p) for X,cap in zip(A,caps)]
    assert list(map(len,Z))==[14,18,14] and sum(map(len,Z))==witness['terms']==46
    support=sorted(list(Z[0])+list(Z[1])+[p*k for k in Z[2]])
    assert len(support)==len(set(support))==46
    out=dict(checked_ratio_cases=len(tested),ratio_cases=tested,exception=r,source_profiles=A,
             prefix=result,degree_optimal=degree_opt,feasible=dict(terms=46,degree=max(support),H=h,profiles=Z,support=support),
             global_bounds=[9,46],exact_global_minimum=False)
    print(json.dumps(out,indent=2,sort_keys=True))
if __name__=='__main__':main()
