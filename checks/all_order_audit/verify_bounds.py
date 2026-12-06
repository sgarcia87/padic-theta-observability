"""Independent arithmetic regression for the analytic bounds in theta v0.1.6.
The inequalities for all degrees follow from the monotone-block proof in AUDIT.md.
"""
from math import isqrt, comb
import json

def prime(p):return p>=2 and all(p%q for q in range(2,isqrt(p)+1))
def v(n,p):
    s=0
    while n%p==0:s+=1;n//=p
    return s

def check(p,d):
    e=p+1;D=p*p-1;N=D+p;M=e//d;m=M-1
    # Bounds are tested on their left endpoints and monotone increments.
    assert p**3-6*D>=e and p**3*(p-1)>2*D
    assert p**3-D>3*p*p-2 and p**3*(p-1)>D
    assert p**3-5*D>N
    assert 3*p*p-2*D>=e and 2*p**3-3*D>=e and p**3-2*D>=e
    assert p-D<0 and 2*p-D<0 and 2*p*p>N
    assert e*(p-1)==D
    # Compare the floor-block formula to direct valuations of successive
    # numerator/denominator factors, without using the published verifier.
    val=0;cnt=0;active=[]
    for k in range(1,2*p*p//d+2):
        n=d*k;val+=v(d*k-d//2-1,p)-v(d*k-1,p)
        z=0;s=1;q=p
        while q<=n:
            b=k%q
            if s%2:z-=int((q+1)//d<=b<(q+1)//d+(q+1)//2)
            else:
                j=q-(q-1)//d;z+=int(j+(q+1)//2-q<=b<j)
            q*=p;s+=1
        assert z==val
        vn=val-v(k,p);cnt+=1
        if n<=p:assert vn>=0
        if n<d*p*p:assert vn>=-1
        if n>N:assert n+D*vn>=e
        if e<=n<=N and n%p and vn<0:active.append(n)
    assert len(active)==e*e//(2*d) and max(active)==e*(e-d//2)
    # Time pole and stripped high-digit residues by direct binomial factors.
    j=(p*p-1)//d;h=comb(2*j,j)
    assert v(h,p)==1 and (h//p)*pow(pow(4,j,p),-1,p)%p==p-1
    # Coefficient visibility maxima, calculated as actual index sets.
    L=[n for n in range(e,N+1) if n%p or n==2*p]
    R=list(range(e,N+1));S=[n for n in R if n%d==0];SL=[n for n in S if n%p]
    assert max(n-e+D*v(n,p) for n in L)+1==D+p
    assert max(n-e+D*v(n,p) for n in R)+1==3*D-p+1
    assert max(n-e+D*v(n,p) for n in SL)+1==D-d+1
    assert max(n-e+D*v(n,p) for n in S)+1==2*D-p*d+1
    # Strict lifting: no constant/linear term needed; all cutoffs p-integral.
    qs=[N,2*p,p*p,max(S),p*d*m]
    for q in qs:
        s=v(q,p);T=q+s*D
        assert q>e and T<d*p*p and d+q-e>p
        if s>=1:assert d+q-2*e+1>1
        if s==2:assert 2*d+q-3*e+1>1
    return cnt

if __name__=='__main__':
    cases=[(p,d) for p in range(7,102) if prime(p) for d in range(4,p,2) if (p+1)%d==0]
    print(json.dumps({'admissible_pairs':len(cases),'direct_product_valuation_checks':sum(check(p,d) for p,d in cases),'scope':'finite regressions of analytic all-order bounds, not formal verification'},indent=2))
