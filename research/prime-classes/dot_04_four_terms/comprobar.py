from math import isqrt, comb
from fractions import Fraction as Q
import json
def prime(p): return all(p%i for i in range(2,isqrt(p)+1))
def strip(n,p):
    a=0
    while n%p==0:n//=p;a+=1
    return a,n%p
def ff(d,p,K):
    a,u=strip(d-1,p);a=-a;u=pow(u,-1,p)
    F={}
    for k in range(1,K+1):
        b,v=strip(d*k,p)
        F[d*k]=(a-b,u*pow(v,-1,p)%p)
        n,w=strip(d*k+d//2-1,p)
        m,z=strip(d*k+d-1,p)
        a+=n-m;u=u*w*pow(z,-1,p)%p
    return F
def rational(d,K):
    h=[Q(comb(2*j,j),4**j) for j in range(K)]
    return [Q(0)]+[sum(h[j]*h[k-1-j]/(d*j+d-1) for j in range(k))/(d*k) for k in range(1,K+1)]
def expo(f):
    E=[Q(1)]
    for k in range(1,len(f)):E.append(sum(j*f[j]*E[k-j] for j in range(1,k+1))/k)
    return E
def red(x,p):return x.numerator*pow(x.denominator,-1,p)%p
cases=0; interval=[]; counts=[]
for p in range(5,1001,2):
    if not prime(p):continue
    for d in range(4,p,2):
        r=p%d
        if p*p%d!=d-1 or not d//2<r<d-1: continue
        D=p*p-1;e=d*((p+d-1)//d);a=p*p+1;b=e*p;c=(e+d)*p
        F=ff(d,p,c//d if p>=2*d else (2*D+p)//d)
        a0,u0=F[a];a1,u1=F[a+d];b0,v0=F[b];b1,v1=F[c]
        assert [a0,a1,b0,b1]==[-1,-1,-2,-2]
        assert (u1*2*(d+1)-u0)%p==0
        assert (v1*2*(e+d)-v0*e)%p==0
        assert c<2*D and a+d-D<p
        assert min(n for n,(j,_) in F.items() if j==-2)==b
        assert (-pow(2*(e+d),-1,p)+pow(2*(d+1),-1,p))%p!=0
        cases+=1
        if p<2*d:
            T={n for n,(j,_) in F.items() if n+j*D<p+1 and j<0}
            assert T=={d*p,a,a+d,b,c}
            t=-pow(6*d,-1,p)%p
            assert (v1+v0*e*t)%p==0 and (u1+u0*t)%p!=0
            interval.append([d,p,t,[d,a,a+d,b]])
for d,p in [(10,17),(26,47)]:
    D=p*p-1;t=-pow(6*d,-1,p)%p;n0=p*p+1;m=2*D+p;K=m//d
    F=rational(d,K)
    G=[Q(0)]+[sum(F[j]*comb(d*j,k-j)*t**(k-j) for j in range(1,k+1) if k-j<=d*j) for k in range(1,K+1)]
    active=[d*k for k,g in enumerate(G) if g and (v:=strip(g.numerator,p)[0]-strip(g.denominator,p)[0])<0 and d*k+D*v<p+1]
    assert active==[d*p,n0,n0+d,2*d*p]
    G[1]=Q(red(p*G[p],p))
    for n in active[1:]:G[n//d]=Q(0)
    assert all(d*k+D*(strip(g.numerator,p)[0]-strip(g.denominator,p)[0])>=0 for k,g in enumerate(expo(G)) if g)
    counts.append([d,p,d*K])
print(json.dumps(dict(general=cases,interval=interval,expansion_checks=counts),indent=2))
