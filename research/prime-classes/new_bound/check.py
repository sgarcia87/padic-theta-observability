"""Exact residue check for the first-order support obstruction.
Checks the rational formulas against the coefficient-product recurrence.
No external dependency; assertions required.
"""
from fractions import Fraction as Q
from math import isqrt
import json

def prime(p):
    return p>=2 and all(p%q for q in range(2,isqrt(p)+1))
def strip(n,p):
    v=0
    while n%p==0:
        v+=1;n//=p
    return v,n%p
def residues(d,p,indices):
    wanted=set(indices);out={};v,u=strip(d-1,p);v=-v;u=pow(u,-1,p)
    for k in range(1,max(wanted)//d+1):
        n=d*k
        if n in wanted:
            j,a=strip(n,p);out[n]=(v-j,u*pow(a,-1,p)%p)
        j,a=strip(n+d//2-1,p);l,b=strip(n+d-1,p)
        v+=j-l;u=u*a*pow(b,-1,p)%p
    assert set(out)==wanted
    return out

def red(q,p):
    return q.numerator*pow(q.denominator,-1,p)%p

def case(d,p):
    r=p%d;e=d*((p+d-1)//d);a=p*p+1
    assert d>=10 and d%2==0 and p>=2*d and prime(p) and d//2<r<d-1 and p*p%d==d-1
    R=residues(d,p,(d,2*d,d*p,2*d*p,a,a+d,e*p,(e+d)*p))
    def c(n,j):
        v,u=R[n];assert v+j>=0
        return u if v+j==0 else 0
    w0=(c(d*p,1)-c(d,0))%p;w1=(c(2*d*p,1)-c(2*d,0))%p
    u0,u1=c(a,1),c(a+d,1);v0,v1=c(e*p,2),c((e+d)*p,2)
    t=[-w1*pow(d*w0,-1,p)%p,-u1*pow(a*u0,-1,p)%p,-v1*pow(e*v0,-1,p)%p]
    expected=[red(Q(-(2*d*d+5*d*r-d-4*r),4*d*(d+r)*(2*d-1)),p),red(Q(-1,2*(d+1)),p),red(Q(-1,2*(2*d-r)),p)]
    assert t==expected
    A=-2*d*d+d*r+d+4*r;B=-4*d*d+5*d*r+5*d-4*r
    assert A%p!=0 and t[0]!=t[1] and t[1]!=t[2]
    assert (t[0]==t[2])==(B%p==0)==(B==-4*p)
    return dict(d=d,p=p,r=r,roots=t,distinct=len(set(t)),lower_bound=3+(3-max(t.count(x) for x in t)))

def main():
    records=[]
    for p in range(5,1001,2):
        if not prime(p):continue
        for d in range(4,p//2+1,2):
            r=p%d
            if p*p%d==d-1 and d//2<r<d-1:records.append(case(d,p))
    assert len(records)==101 and all(z['distinct']==3 for z in records)
    collision=case(178,4217)
    assert collision['roots']==[3484,1708,3484] and collision['lower_bound']==4
    print(json.dumps(dict(cases=len(records),bound_five=sum(z['lower_bound']==5 for z in records),first_order_collision=collision,records=records),indent=2))
if __name__=='__main__':main()
