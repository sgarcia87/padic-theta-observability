"""Exact checks for docs/PADIC_THETA.md; no third-party packages."""
from fractions import Fraction as F
from math import comb, factorial, isqrt


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))


def h(j):
    return F(comb(2*j, j), 4**j)


def vp_int(a, p):
    assert a
    v = 0
    while a % p == 0:
        a //= p
        v += 1
    return v


def vp(a, p):
    return vp_int(a.numerator, p)-vp_int(a.denominator, p)


def res(a, p):
    return a.numerator * pow(a.denominator, -1, p) % p


def mul(a, b, N):
    out = [F(0)]*(N+1)
    for i, v in enumerate(a[:N+1]):
        if v:
            for j, w in enumerate(b[:N+1-i]):
                if w:
                    out[i+j] += v*w
    return out


def sl(N):
    # Ordinary coefficients, directly from x''=-2x^3.
    x = [F(0)]*(N+1)
    x[1] = 1
    for n in range(3, N-1, 4):
        c = sum(x[i]*x[j]*x[n-i-j] for i in range(1,n,4)
                for j in range(1,n-i,4))
        x[n+2] = F(-2*c, (n+1)*(n+2))
    return list(map(F,x))


def compose(f, g, N):
    out = [F(0)]*(N+1)
    power = [F(1)]+[F(0)]*N
    for c in f[:N+1]:
        if c:
            out = [a+c*b for a,b in zip(out,power)]
        power = mul(power,g,N)
    return out


def local_checks():
    N = 104
    x = sl(N)
    A = [v*factorial(n) for n,v in enumerate(x)]
    assert all(v.denominator == 1 for v in A)
    L = [h((n-1)//4)/n if n%4 == 1 else F(0) for n in range(N+1)]
    assert compose(L,x,N) == [0,1]+[0]*(N-1)
    x2 = mul(x,x,N)
    logt = [F(0),F(0)]+[x2[n-2]/(n*(n-1)) for n in range(2,N+1)]
    theta = [F(1)]+[F(0)]*N
    for n in range(1,N+1):
        theta[n] = sum(k*logt[k]*theta[n-k] for k in range(1,n+1))/n
    flog = compose(logt,L,N)
    for k in range(1,N//4+1):
        assert flog[4*k] == sum(h(j)*h(k-1-j)/(4*j+3) for j in range(k))/(4*k)
    primes = [p for p in range(3,N,4) if prime(p)]
    divisibility = 0
    for p in primes:
        H = h((p-3)//4)
        for n in range(1,N+1,4):
            assert vp(A[n],p) >= vp(F(factorial(n)),p)-(n-1)//(p*p-1)
            divisibility += 1
        assert all(not c or vp(c,p)>=0 for c in theta[:p+1])
        assert vp(theta[p+1],p)==-1
        assert res(theta[p+1]*factorial(p+1),p)==res(-H,p)
        assert res(p*flog[p+1],p)==res(H,p)
        kappa = A[p-2]
        for n in range(1,p-1,4):
            assert res(F(factorial(n)*A[p-1-n]-kappa**n*A[n]),p)==0
    p,n=19,5
    lhs = int(factorial(n)*A[p-1-n])%p**2
    rhs = int(A[p-2]**n*A[n])%p**2
    assert (lhs,rhs,(lhs-rhs)//p)==(122,46,4)
    assert (lhs+p*factorial(5)*factorial(13)-rhs)//p%p==5
    print('Local primes:',len(primes),'derivative bound checks:',divisibility)
    print('Reflection defect p=19:',(lhs,rhs,(lhs-rhs)//p),'changed coordinate: 5')


def tower_checks():
    count=0
    for p in range(3,104,4):
        if not prime(p): continue
        H=h((p-3)//4)
        n=p
        r=0
        while n<=20000:
            c=h((n-3)//4)/n
            assert vp(c,p)==-r-1
            assert res(p**(r+1)*c,p)==res((-1)**r*H,p)
            count+=1
            n*=p*p
            r+=1
    c=h(8)/35
    assert c==F(1287,229376) and vp(c,7)==-1 and res(7*c,7)==6
    print('Direct tower checks:',count,'non-pure obstruction:',c)


def scaled_checks():
    count=0
    for p in (3,7,11,19,23,31,43):
        d=p*p-1
        H=h((p-3)//4)
        for n in range(1, max(p*p,p**3 if p<=11 else p*p)+1,2):
            if n%4==1:
                c=h((n-1)//4)/n
                v=vp(c,p)*d+n-1
                assert v>=0
                assert (v==0)==(n in (1,p*p))
                if v==0:
                    # pi^d=-p
                    assert res(c*(-p)**((n-1)//d),p)==1
            else:
                c=h((n-3)//4)/n
                v=(1+vp(c,p))*d+n-p
                assert v>=0 and (v==0)==(n==p)
                if v==0: assert res(p*c,p)==res(H,p)
            count+=1
    print('Weighted coefficient checks:',count)


if __name__=='__main__':
    local_checks()
    tower_checks()
    scaled_checks()
    print('PASS: exact finite checks; general proofs are in the note.')
