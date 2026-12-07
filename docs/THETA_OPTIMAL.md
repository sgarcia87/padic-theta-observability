# Optimal polynomial corrections for ramified local theta models

Working supplement v0.1.4, 6 December 2026. Research direction: Sergi Garcia Mecinas. The minimal-support lemniscatic result and formal-family extension were developed with AI assistance; the unified differential-product proof and equianharmonic sigma identity below were derived and checked by ChatGPT. Independent AI-assisted mathematical audit by Claude of these new results, human peer review, Lean formalization and bibliographic priority review remain pending. See [LICENSE.md](../LICENSE.md).

## 1. Model and exact optimization problem

Let d>=4 be even, p>d prime with p=-1 mod d, m=(p+1)/d-1, D=p^2-1. Set pi^D=-p and O the valuation ring of Q_p(pi), with v_pi(pi)=1. Define

    L_d'(a)=(1-a^d)^(-1/2), L_d(0)=0,
    u(t)=L_d^(-1)(t), f_d''(t)=u(t)^(d-2),
    f_d(0)=f_d'(0)=0,
    F_d(a)=f_d(L_d(a)), C_n=[a^n]F_d(a).

The problem is to minimize both the degree and the number of nonzero monomials of a polynomial P(a) with P(0)=0 and coefficients in Q_p(pi), such that

    W(a)=exp(F_d(pi*a)-P(a)) belongs to O[[a]].

The exponential is formal. The coordinate and ramification are fixed. In d=4 this is the lemniscatic model of PADIC_THETA.md. In d=6 it is a specified equianharmonic elliptic model (section 6); it is not the earlier Dixon Fourier identity. For d>6 we claim a family of formal series, not a family of elliptic curves.

**Theorem.** Both minima are simultaneously attained. Put

    A_1=1, B_1=1/(d-1),
    A_(k+1)/A_k=(dk-d/2+1)/(dk+1),
    B_(k+1)/B_k=(dk+d/2-1)/(dk+d-1).

Then

    L_min=(p+1)(p+1-d/2),
    N_min=(p+1)^2/(2d)
          + #{1<=k<=m : (2dk-d+2) A_k != (d-2) B_k mod p}.

The recurrences need only be evaluated through k=m; no division by a zero residue in the subsequent term is intended. For d=4, L_min=D. For d=6, L_min=p^2-p-2. These are minima for the stated exponential and coordinate, not curve invariants under arbitrary changes of coordinate or choice of local function.

## 2. Differential-product reduction and exact valuations

Since u'^2=1-u^d and u''=-(d/2)u^(d-1), the chain rule gives the linear equation

    (1-a^d) F_d''-(d/2)a^(d-1)F_d'=a^(d-2).

Consequently C_n vanishes unless d divides n, and comparison of coefficients gives C_d=1/(d(d-1)), C_(dk)=B_k/(dk). Equivalently, writing r=d/2-1,

    B_k = (1/r) prod_(j=1)^k (dj-d/2-1)/(dj-1).

This product avoids the convolution of binomial coefficients in the original derivation. It gives exact valuations for every degree. For q=p^s, let b=k mod q. Whole blocks of q numerator and denominator factors have the same number of multiples of q. Their last partial block contributes to v_p(B_k):

- if s is odd, -1 for j0<=b<j0+(q+1)/2 and zero otherwise, where j0=(q+1)/d;
- if s is even, +1 for j0+(q+1)/2-q<=b<j0 and zero otherwise, where j0=q-(q-1)/d.

Indeed j0 solves dj=1 modulo q; the numerator zero is its translate by (q+1)/2 modulo q. The assumptions p>d and p=-1 mod d ensure the indicated endpoints are integers in range. Sum these contributions over q<=dk and subtract v_p(k) to obtain v_p(C_(dk)). The constant 1/r is a p-unit.

For n=dk<=D and p not dividing k only the odd s=1 contribution is possible. The coefficients with valuation -1 are exactly

    k=ap+b, 0<=a<=m, m+1<=b<=m+(p+1)/2.

This whole rectangle lies at n<=D. Its size is (p+1)^2/(2d), and its last degree is L=(p+1)(p+1-d/2). At these positions the rescaled log coefficient has v_pi=n-D, negative except at L=D when d=4. All other p-unit degrees up to D have integral unscaled coefficients.

For n=dk>L the rescaled coefficient has valuation at least p+1. Here are bounds covering the entire tail:

1. L<n<D+p+1: k=mp+b with m+(p+1)/2<b<p. The s=1 contribution is zero, the s=2 contribution is nonnegative, and n is a unit. Thus v_p(C_n)>=0.
2. D+p+1<=n<d*p^2: only s=1,2 may occur, as d<p. If p divides k, the s=1 contribution vanishes and v_p(k)<=1. Otherwise v_p(k)=0. Thus v_p(C_n)>=-1.
3. d*p^2<=n<p^3: v_p(C_n)>=-3, so n-3D>=p+1.
4. p^s<=n<p^(s+1), s>=3: v_p(C_n)>=-2s by the partial-block counts and v_p(k)<=s. The inequality p^s-2sD>=p+1 holds at s=3 for p>=7 and grows thereafter.

In case 1, n>=p+1. The other cases likewise imply the asserted tail bound. These are all-order statements, not numerical extrapolations.

## 3. Mandatory monomials and Frobenius links

If W is integral with constant 1, its logarithmic derivative is integral. Thus every negative-valuation position in the rectangle in section 2 must be modified by P, because its degree is a p-unit.

For d=4, the last degree L=D has rescaled coefficient a unit rather than a negative valuation. It is also mandatory: write W=prod_(j>=1)(1-b_j a^j)^(-1) with b_j in O, constructed successively by eliminating the leading coefficient. The coefficients w_n of a W'/W are

    w_n=n[a^n]log W=sum_(j|n) j b_j^(n/j).

Modulo pi they obey w_(pn)=w_n^p. The tail bound and finiteness of P make the reduction of a W'/W a polynomial. A nonzero residue would propagate to infinitely many indices, a contradiction. So this reduction must vanish; in particular the unit coefficient at D must be modified. This proves the mandatory degree and the first support bound in all cases.

For p not dividing n, the same product identity, reduced modulo p O (not just pi O), implies

    p[ a^(pn)]log W = ([a^n]log W)^p mod p O.

Indeed w_(pn)=w_n^p modulo p O by Frobenius, and n is a p-unit. Consider the disjoint pairs n=dk,pn with 1<=k<=m. Neither index belongs to the mandatory rectangle; pn<D. If neither index is modified, the last congruence requires

    pi^(pn) (p C_(pn) - C_n^p) in p O,
    hence p C_(pn)=C_n mod p.

The latter follows because the bracket is a rational p-integer and pn<D. Thus each failed pair requires at least one additional monomial.

The product formula directly evaluates these links. In B_(kp) with k<=m, split the product into k full blocks of p factors indexed by a=0,...,k-1. The denominator factor divisible by p is p(da+1), and the numerator factor divisible by p is p(da+1+d/2). All remaining factors cancel modulo p because each list covers the nonzero residues. The stripped factors are units in this range. Therefore

    B_(kp) = (1/r) prod_(a=0)^(k-1) (da+1+d/2)/(da+1)
           = (dk-d/2+1) A_k/r mod p,
    p C_(dkp) = (2dk-d+2) A_k / ((d-2)dk) mod p.

Comparing with C_(dk)=B_k/(dk) gives precisely the extra mismatch count in the theorem.

For d=4 put R_k=prod_(j=1)^k (4j-1)/(4j-3). Then B_k=R_k^(-1), B_(kp)=R_k mod p, and the formula simplifies to

    N_min=(p+1)^2/8+m-#{1<=k<=m:R_k=+1 or -1 mod p}.

This computes the answer with O(p) modular field operations, without forming the high coefficients of the logarithm.

## 4. Simultaneous construction and sufficiency at all orders

Remove exactly the rescaled log coefficients at the mandatory positions of section 2. For each failed pair n=dk,pn with k<=m, change only its low coefficient C_n to an integer T_n congruent to p C_(pn) modulo p; in a matching pair take T_n=C_n. Thus the changes use exactly the lower-bound number of monomials and have degree at most L.

For each of those low degrees n factor out the Artin-Hasse exponential

    E_p(pi^n T_n a^n), E_p(z)=exp(sum_(i>=0) z^(p^i)/p^i).

The classical product formula shows E_p belongs to Z_p[[z]], so these factors are integral. After removing their logarithms the coefficient at n vanishes. At pn it has valuation at least pn by the established congruence. At np^i for i>=2 the introduced contributions have valuation at least n p^i-iD>=p+1 (n>=4); the original tail has the same lower bound. At every remaining degree the valuation is at least p+1 by section 2 and the classification of the low degrees.

Thus all residual log coefficients have p-adic valuation at least (p+1)/D=1/(p-1). Legendre's bound for factorials makes its formal exponential integral, coefficient by coefficient. Multiplying back the integral Artin-Hasse factors gives W in O[[a]]. The construction has both optimal degree and optimal support. QED.

The proof allows arbitrary coefficients in the ramified field for candidate corrections; the construction uses rescaled rational coefficients. It is not restricted to polynomials with the original support for the lower bound. The d=4 result extends the earlier finite unscaled normalization of THETA_DWORK.md, which concerns a different integrality condition.

## 5. Examples, census and check

At p=23 the four admissible models give:

| d | Minimum degree | Minimum monomials |
|---:|---:|---:|
| 4 | 528 | 75 |
| 6 | 504 | 51 |
| 8 | 480 | 38 |
| 12 | 432 | 25 |

The lemniscatic census to 30000 (1632 primes starting at 7) counts the number of matches R_k=+/-1 as follows: zero matches 999 primes, one 498, two 110, three 21, four 3, five 1. This is finite enumeration, not an asymptotic distribution or a universal upper bound.

## 6. Exact bridge to classical equianharmonic sigma

For d=6, write u=L_6^(-1), with u(t)=t+O(t^7), and set X=u^(-2), Y=u^(-3)u'. Then Y^2=X^3-1, X'=-2Y and (X')^2=4X^3-4. The normalized Laurent solution with leading t^(-2) is the Weierstrass function wp(t;0,4). The equianharmonic sigma(t;0,4) is normalized by sigma(t)=t+O(t^2) and (log sigma)''=-wp.

Since (log u)''=u''/u-(u'/u)^2=-u^(-2)-2u^4, we have

    (log(sigma/u))''=2u^4=2 f_6''.

The quotient sigma/u has constant 1 and zero linear coefficient (both functions are odd with derivative 1 at the origin). Therefore the two integration constants are zero:

    f_6(t) = (1/2) log(sigma(t;0,4)/u(t)),
    exp(f_6(t)) = (sigma(t;0,4)/u(t))^(1/2).

The identity is local, with the formal square root of constant 1, or its analytic branch near zero. In the formal curve coordinate it reads exp(F_6(a))=(sigma(L_6(a);0,4)/a)^(1/2). This identifies the particular equianarmonic local model with a normalized ratio of classical functions, not with sigma itself. It is not the general CM kernel or the Dixon pair. The different minima for d=4 and d=6 are statements about these normalized functions; they do not prove an intrinsic invariant of the elliptic curve.

## 7. Reproduction, provenance and literature

Run python verify_optimal.py (Python 3.8+, standard library; assertions enabled). The new implementation uses the linear differential recurrence, rather than the original convolution method to construct all coefficients. It checks the convolution on 12 coefficients per model, exact valuations, the mismatch formula, and finite rational exponential integrality in 19 pairs (d,p), including all 13 original formal-family cases and six d=4 controls. It also checks eight coefficients of the sigma identity via the differential equation for u and the normalized Laurent function. The 1632-prime census is independently recomputed. The original formal-family ZIP's five manifest entries and both outputs were checked byte for byte before this revision. An initial implementation of the modular recurrence attempted to evaluate one unnecessary term after k=m; this was corrected by stopping at m before the successful checks. The finite computations corroborate, rather than establish, the all-order proof.

Classical background: NIST DLMF sections 23.2, 23.3 and 23.5(v), https://dlmf.nist.gov/23.5 ; S. Anni, A. Ghitza and M. Medvedovsky, Elementary Symmetric Functions and Deep Power-Sum Congruences, INTEGERS 24 (2024), A46, Prop. 27 and Cor. 29 (Artin-Hasse product and integrality), https://math.colgate.edu/~integers/y46/y46.pdf . No priority claim is made for the classical tools or the sigma identity. The precise optimal-correction family requires further literature comparison. This result does not resolve the symmetric reflection problem modulo p^2, identify a factor in Alpoge's general CM kernel, or establish any Riemann-hypothesis claim. Original private work packages are not redistributed.
