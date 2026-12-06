"""Finite exact modular checks for the unrestricted-coordinate extension.
Standard library; no floating-point arithmetic; use assertions.
"""
from fractions import Fraction as Q
from math import comb, isqrt
from random import Random
import json


def prime(p):
    return p>=2 and all(p%j for j in range(2,isqrt(p)+1))


def vp(a,p):
    a=Q(a)
    if not a:return 10**9
    n,d=a.numerator,a.denominator; v=0
    while n%p==0:n//=p;v+=1
    while d%p==0:d//=p;v-=1
    return v


def mod(a,m):
    a=Q(a)
    return a.numerator*pow(a.denominator,-1,m)%m


def coefficients(d,K):
    C=[Q(0)]; B=Q(1,d-1)
    for k in range(1,K+1):
        C.append(B/(d*k))
        B*=Q(d*k+d//2-1,d*k+d-1)
    return C


def trim(a):
    while len(a)>1 and a[-1]==0:a.pop()
    return a


def mul(a,b,N,m):
    # Kronecker substitution: exact integer convolution, no carries between coefficients.
    a=trim(list(a[:N+1]));b=trim(list(b[:N+1]));L=min(N+1,len(a)+len(b)-1)
    if not a or not b:return [0]
    w=max(1,(min(len(a),len(b))*(m-1)**2).bit_length()+7>>3)
    A=int.from_bytes(b''.join(x.to_bytes(w,'little') for x in a),'little')
    B=int.from_bytes(b''.join(x.to_bytes(w,'little') for x in b),'little')
    z=(A*B)&((1<<(8*w*L))-1)
    out=z.to_bytes(w*L,'little')
    return trim([int.from_bytes(out[i:i+w],'little')%m for i in range(0,len(out),w)])


def pow_series(a,e,N,m):
    r=[1]
    while e:
        if e&1:r=mul(r,a,N,m)
        e//=2
        if e:a=mul(a,a,N,m)
    return r


def pad(a,N):return a[:N+1]+[0]*max(0,N+1-len(a))


def compose(f,g,N,m):
    assert g[0]==0
    r=[0]
    for a in reversed(trim(list(f[:N+1]))):
        r=mul(r,g,N,m);r[0]=(r[0]+a)%m
    return pad(r,N)


def compose_compressed(f,g,d,N,m):
    # g^d has order d: Horner in g^d.
    return compose(f,pad(pow_series(g,d,N,m),N),N,m)


def inverse_unit(f,N,p):
    r=[pow(f[0],-1,p)]
    for n in range(1,N+1):
        r.append(-sum(f[j]*r[n-j] for j in range(1,min(n+1,len(f))))*r[0]%p)
    return r


def revert(f,N,p):
    # Newton lifting for compositional inversion; derivative of strict f is a unit.
    x=[0,1];n=1
    fp=[i*f[i]%p for i in range(1,len(f))]
    while n<N:
        k=min(2*n,N)
        fx=compose(f,x,k,p);fx[1]=(fx[1]-1)%p
        den=inverse_unit(compose(fp,x,k,p),k,p)
        err=pad(mul(fx,den,k,p),k)
        x=trim([(a-b)%p for a,b in zip(pad(x,k),err)])
        n=k
    assert compose(f,x,N,p)==[0,1]+[0]*(N-1)
    return pad(x,N)


def delta_original(p,d):
    N=p*p+p-1;e=p+1
    C=coefficients(d,N//d)
    A=[0]*(N+1)
    for k,c in enumerate(C):A[d*k]=mod(p*c,p)
    for k in range(1,p//d+1):A[p*d*k]=(A[p*d*k]-mod(C[k],p))%p
    assert A[e] and not any(A[:e])
    return A


def classical(p,d,A=None):
    D=p*p-1;e=p+1;N=D+p
    if A is None:A=delta_original(p,d)
    L=[0]*D
    for n in range(1,D,d):
        j=(n-1)//d;L[n]=mod(Q(comb(2*j,j),4**j*n),p)
    assert A==pad([(A[e]*v)%p for v in pow_series(L,e,N,p)],N)
    j=D//d
    assert mod(p*Q(comb(2*j,j),4**j*(D+1)),p)==p-1
    return L


def make_phi(p,d,A,target):
    D=p*p-1;e=p+1;N=D+p
    assert target[:e+1]==A[:e+1]
    L=classical(p,d,A)
    # strict root of target/(H a^e), followed by inversion of L.
    U=[v*pow(A[e],-1,p)%p for v in target[e:]]
    q=p
    while q<=D:q*=p
    root=pow_series(U,pow(e,-1,q),D-1,p)
    phi=compose(revert(L,D,p),[0]+root,D,p)
    assert compose(A,phi,N,p)==target
    return phi


def minima(A,p):
    S=[n for n,c in enumerate(A) if c%p]
    return max([n for n in S if n%p]+([2*p] if A[2*p] else [])),len(S)


def g_coefficients(p,d,phi,cap,prec=18):
    C=coefficients(d,cap//d)
    s=max(1,max(-vp(c,p) for c in C))
    m=p**prec
    g=compose_compressed([mod(p**s*c,m) for c in C],phi,d,cap,m)
    return g,s,prec


def from_g(g,s,p,prec):
    N=p*p+p-1
    # pG and low G are integral on this jet; divisibility is checked, not assumed.
    A=[]
    for n in range(N+1):
        assert g[n]%p**(s-1)==0
        A.append(g[n]//p**(s-1)%p)
    for k in range(1,p+1):
        assert g[k]%p**s==0
        A[k*p]=(A[k*p]-g[k]//p**s)%p
    return A


def correct(g,s,prec,A,p):
    R=g.copy();P={};m=p**prec
    for n,x in enumerate(A):
        if not x:continue
        if n%p or n==2*p:
            P[n]=R[n];R[n]=0
        else:
            k=n//p;assert 3<=k<=p
            T=g[n]//p**(s-1)%p
            R[k]=p**s*T%m;P[k]=(g[k]-R[k])%m
    assert all(P.values())
    assert (max(P),len(P))==minima(A,p)
    return R,P


def check_AH(R,s,prec,p,cap,only_chain=None):
    # w_n is the Artin-Hasse coefficient before multiplication by pi^n.
    # Store p^floor(n/D) w_n with its certified modular precision. At each step,
    # clear ALL denominators before testing divisibility; no rational rounding.
    D=p*p-1;W={};checked=0;least=prec
    if only_chain is None:indices=range(1,cap+1)
    else:
        indices=[];n=only_chain
        while n<=cap:indices.append(n);n*=p
    for n in indices:
        h=n//D;k=n;j=0;terms=[];t=max(s,h);r=prec
        while k%p==0:
            k//=p;j+=1;v,r0=W[k];r=min(r,r0)
            den=(k//D)*p**j+j;t=max(t,den);terms.append((v,p**j,den))
        modulus=p**r
        total=(R[n]*pow(p,t-s,modulus))%modulus
        for v,power,den in terms:
            total=(total-pow(v,power,modulus)*pow(p,t-den,modulus))%modulus
        loss=t-h
        assert r>loss,(n,r,loss)
        if total%p**loss:
            return dict(fail=n,valuation=n+D*(vp(total,p)-t),checked=checked)
        W[n]=(total//p**loss,r-loss)
        least=min(least,r-loss);checked+=1
    return dict(fail=None,checked=checked,minimum_retained_precision=least)


def trial(p,d,phi,cap,A=None):
    g,s,prec=g_coefficients(p,d,phi,cap)
    direct=from_g(g,s,p,prec)
    if A is not None:assert direct==A
    R,P=correct(g,s,prec,direct,p)
    test=check_AH(R,s,prec,p,cap)
    assert test['fail'] is None,(p,d,test)
    # Every chosen monomial has a local p-chain witness, if the cap contains it.
    mutations=[]
    for n in P:
        k=n
        while k%p==0:k//=p
        old=R[n];R[n]=g[n]
        fail=check_AH(R,s,prec,p,cap,only_chain=k)
        R[n]=old
        if fail['fail'] is None:
            # The longest possible certificate lies at p^2 N; a shorter cap can omit it.
            assert cap<p*p*(p*p+p-1)
        else:mutations.append(fail['fail'])
    return dict(p=p,d=d,grade=max(P),monomials=len(P),checked=test['checked'],
                tested_to=cap,mutations_rejected=len(mutations),mutations_late=sum(n>p*p+p-1 for n in mutations))


def main():
    rng=Random(20261206)
    classical_cases=[];pairs=[(p,d) for p in range(7,61,2) if prime(p)
                           for d in range(4,p,2) if (p+1)%d==0]
    for p,d in pairs:
        A=delta_original(p,d);L=classical(p,d,A)
        classical_cases.append(dict(p=p,d=d,coefficients=(p*p+p-1)//d,at_multiples_of_p=(p*p+p-1)//(d*p)))
    # Profile witnesses: include the exceptional p-chains at 2p, p^2, N.
    trials=[];profiles=[];special=[]
    for p,d in [(7,4),(11,4),(11,6),(23,6)]:
        N=p*p+p-1;e=p+1;D=p*p-1
        A=delta_original(p,d);base=[0]*(N+1);base[e]=A[e]
        for name,extra in [('optimal',[]),('2p',[2*p]),('p_squared',[p*p]),('last',[N]),
                           ('all_three',[2*p,p*p,N]),('all_nonzero',list(range(e+1,N+1)))]:
            target=base.copy()
            for n in extra:target[n]=rng.randrange(1,p)
            phi=make_phi(p,d,A,target)
            profiles.append(dict(p=p,d=d,name=name,grade=minima(target,p)[0],monomials=minima(target,p)[1]))
            if p==7 or (p==11 and name in ('optimal','2p','p_squared','last')):
                cap=p*p*N if p==7 else p*N
                trials.append(trial(p,d,phi,cap,target))
                if p==7 and name=='2p':
                    # Even an arbitrary low correction at degree 2 cannot fix the chain.
                    g,s,r=g_coefficients(p,d,phi,2*p**3)
                    M=p**r
                    failures=[]
                    for u in range(1,p*p):
                        R=g.copy();R[2]=p**s*u%M
                        bad=check_AH(R,s,r,p,2*p**3,only_chain=2)
                        assert bad['fail'] is not None
                        failures.append(bad['fail'])
                    special.append(dict(p=p,degree_two_only_candidates=len(failures),first_failure_histogram={str(n):failures.count(n) for n in sorted(set(failures))}))
        for i in range(3):
            phi=[0,1]+[rng.randrange(p) for _ in range(2+i)]
            target=compose(A,phi,N,p)
            if p<=11:trials.append(trial(p,d,phi,p*N,target))
    print(json.dumps(dict(classical_cases=len(pairs),classical_coefficients=sum(x['coefficients'] for x in classical_cases),classical_invisible=sum(x['at_multiples_of_p'] for x in classical_cases),profiles=profiles,trials=trials,special=special,AH_checks=sum(x['checked'] for x in trials),mutations_rejected=sum(x['mutations_rejected'] for x in trials),late_mutations=sum(x['mutations_late'] for x in trials)),indent=2))

if __name__=='__main__':main()
