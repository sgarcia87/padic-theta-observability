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

def check(p,d,q):
    e=p+1; D=p*p-1; s=vp(q,p); T=q+s*D; M=p**(s+1)
    B=input_B(p,d,T,M)
    E=[0]*(T+1);E[q]=1
    target=add(B,E,M,T)
    U=[0]*(T+1)
    for _ in range(20):
        err=add(target,shift(B,U,p,T),p,T,-1)
        if not any(err):break
        W=shift(der(B),U,p,T)
        h=divide(err,W,p,T-e+1)
        assert not any(h[:q-e+1]) and any(h)
        U=add(U,h,p,T)
    else: raise RuntimeError('Newton did not converge')
    P=shift(B,U,M,T); W=shift(der(B),U,p,T)
    lifts=[]
    parameter=U.copy()
    for i in range(1,s+1):
        L=q+(s-i)*D
        assert all((target[n]-P[n])%p**i==0 for n in range(L+1))
        err=[((target[n]-P[n])//p**i)%p for n in range(L+1)]
        h=divide(err,W,p,L-e+1)
        assert all(x==0 for x in h[:2])
        t=next((k for k,x in enumerate(h) if x),None)
        lifts.append(dict(modulus_exponent=i+1,cutoff=L,first_added_coordinate_degree=t))
        delta=[p**i*x for x in h]
        parameter=add(parameter,delta,M,T)
        # At precision p^(s+1), third-order terms in the perturbation vanish.
        second=shift([comb(n,2)*B[n] for n in range(2,len(B))],U,p,T) if 2*i<s+1 else [0]
        if i==1 and s==2:
            Wfull=shift(der(B),U,p*p,T)
        else:
            Wfull=W
        # The derivative at the first-digit lift equals W modulo p, enough in digit 2.
        P=add(P,conv(Wfull,delta,M,T),M,T)
        if 2*i<s+1:
            P=add(P,conv(second,conv(delta,delta,M,T),M,T),M,T)
    if p==23 and d==6 and q==p*p:
        assert P == shift(B,parameter,M,T)
    diff=add(P,B,M,T,-1)
    assert [i for i,x in enumerate(diff) if x%p]==[q]
    assert all(x%(p*p)==0 for x in diff[:min(p,T)+1]) if s>=1 else not any(diff[:min(p,T)+1])
    v,n=min((k-e+D*(vp(x,p)+vp(k,p)),k-1) for k,x in enumerate(diff) if k and x)
    assert (v,n)==(q-e+s*D,q-1),(p,d,q,v,n)
    return dict(p=p,d=d,target=q,cutoff=T,first_differential_difference=[v,n],lifts=lifts,
                first_log_difference=min((k-e+D*vp(x,p),k) for k,x in enumerate(diff) if k and x),
                coordinate={k:x for k,x in enumerate(parameter) if x})

out=[]
for p,d in [(7,4),(11,6),(17,6),(23,4),(23,6),(23,8),(23,12)]:
    for q in [2*p,p*p,p*p+p-1]:
        out.append(check(p,d,q))
print(json.dumps(out,indent=2))
