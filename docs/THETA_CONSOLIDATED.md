# Optimal coordinates and finite observability of ramified local theta corrections

**Consolidated working manuscript v0.1.6 — 6 December 2026.**

Research direction: Sergi Garcia Mecinas. Mathematical derivations, computations and review assisted by AI tools, including ChatGPT and Claude. This manuscript consolidates the correction theory of [v0.1.4](THETA_OPTIMAL.md) and the subsequent coordinate and precision studies. Complete working proofs are supplied. Independent AI-assisted audits reproduced the computations, reconstructed the base defect from the ODE and checked the Artin–Hasse factorization device. The infinite-tail inequalities and complete global minimality argument have **not** received line-by-line independent human or formal verification. Bibliographic priority remains open. See [audit and reproduction status](THETA_AUDIT.md) and [rights notice](../LICENSE.md).

## Abstract

We study a specific ramified formal exponential associated with the inverse of an elliptic-type integral. For an even integer d>=4 and a prime p>d congruent to -1 modulo d, the problem is to remove a polynomial from its logarithm so that the exponential has integral coefficients. We classify the simultaneous minimum degree and support of this polynomial for every integral strict change of coordinate, including changes that break the original symmetry. A finite Frobenius defect gives both minima, with a special obstruction at degree 2p. The optimal parameter is obtained by truncating the classical time integral below degree p^2 and taking its inverse. We also classify every support attaining both minima, give an explicit repair of the exceptional 2p chain, and give sharp precision thresholds for recovering the minima from the normalized logarithm or its ordinary differential. The proofs use classical Artin–Hasse factors and explicit coefficient valuations. The statements concern this fixed family, function, ramification and class of parameters, not an intrinsic invariant of an arbitrary elliptic curve.

## 1. Definitions and main results

Throughout, d is even, d>=4, p>d is prime, p=-1 mod d. Write

    e=p+1, D=p^2-1, N=D+p, M=e/d, m=M-1.
    pi^D=-p, K=Q_p(pi), O=its valuation ring, v_pi(pi)=1.

Thus v_pi(p)=D. The formal series under study are

    h_j=binom(2j,j)/4^j,
    L_d(a)=sum_{j>=0} h_j a^(dj+1)/(dj+1),
    u=L_d^(-1), f_d''(t)=u(t)^(d-2), f_d(0)=f_d'(0)=0,
    F=f_d o L_d.

Allow any phi in Z_p[[b]] with phi(0)=0, phi'(0)=1 and put G=F o phi. The symmetric subclass consists of the phi supported in degrees 1 mod d. All exponentials and compositions in this manuscript are formal. We minimize the degree L(P) and number M(P) of nonzero monomials of a polynomial P(z) in K[z] with P(0)=0 such that

    exp(G(pi*z)-P(z)) in O[[z]].                           (1)

We use different symbols for the unscaled logarithm G and its normalized observation:

    Q_G=trunc_{<=p} G, B=pG,
    Delta_G=B-Q_G^p mod (p,b^(N+1)),
    S={n : [b^n]Delta_G != 0},
    V_G(z)=B(pi*z)/pi^e.

The reductions in Delta_G are over F_p. They are defined by the integrality bounds proved below. Its first term is H b^e, where H=h_(M-1) mod p is nonzero and independent of the strict coordinate.

**Theorem A (coordinate-dependent classification).** For every admitted phi, including the nonsymmetric ones, the two minima in (1) are simultaneously attained and are

    M_min(G)=|S|,
    L_min(G)=max({n in S : p does not divide n} union {2p : 2p in S}).

The first set always contains e. In the symmetric subclass the extra index 2p is absent.

**Theorem B (optimal parameter and finite classification).** Let L_* be L_d truncated strictly below p^2. Then L_* is integral and strict, and

    Delta_F=H L_*^e mod (p,a^(N+1)).
    Delta_G=Delta_F o bar(phi).

The least possible degree and support across coordinates are e and 1, attained together by phi=L_*^(-1). The reduction of the strict jet of phi through degree D is unique for this joint optimum. Higher coefficients and integral lifts are not unique. Every residual profile starting in H b^e with arbitrary coefficients in degrees e+1,...,N is realizable. If symmetry is imposed, precisely the profiles supported on multiples of d are realizable.

**Theorem C (sharp observation thresholds).** With all coefficients of the observed series or differential available at the stated coefficientwise precision, the least K0 such that reduction modulo pi^K0 always determines the requested quantity is:

| Admitted coordinates | Observation | Target | K0 |
|---|---|---|---:|
| Symmetric | V_G | Degree and/or support size | D-d+1 |
| Symmetric | dV_G | Degree | D-d+1 |
| Symmetric | dV_G | Support size | 2D-pd+1 |
| All strict integral | V_G | Degree and/or support size | D |
| All strict integral | dV_G | Degree | D+p |
| All strict integral | dV_G | Support size | 3D-p+1 |

The thresholds concern identifiability over the whole stated family, not the precision needed in every individual example. They distinguish the logarithm from its differential, including the special index p^2. A coefficient of valuation K0-1 is visible modulo pi^K0 but not modulo pi^(K0-1).

**Theorem D (all jointly optimal supports).** For each active index q, choose q if q is a p-unit or q=2p; otherwise choose q/p or q, with the high choice allowed only when q<=L_min. The number of supports is 2^r, where r counts these optional high choices. This counts positions, not coefficients. See section 4.4.

**Theorem E (exceptional-chain repair).** The 2p obstruction can be removed by a strict change of parameter while preserving all other defect coefficients. For a profile H a^e+r a^(2p), the residual change is b+t b^p-t b^(p^2-p+1), t=-r/H. The partial one-term change instead creates a defect at p^2+1. See section 4.5.

The proofs of A–E follow in sections 2–6. They are all-order arguments, rather than extrapolations from the finite verifiers.

## 2. Differential-product formula and bounds

The inverse time function satisfies u'^2=1-u^d and u''=-(d/2)u^(d-1). The chain rule gives

    (1-a^d) F''-(d/2)a^(d-1)F'=a^(d-2).
    F=sum_{k>=1} C_(dk) a^(dk), C_(dk)=B_k/(dk),
    B_1=1/(d-1),
    B_(k+1)/B_k=(dk+d/2-1)/(dk+d-1).                     (2)

Equivalently, with r=d/2-1,

    B_k=(1/r) prod_{j=1}^k (dj-d/2-1)/(dj-1).

For q=p^s and b=k mod q, complete blocks of q factors give equal counts of multiples of q in numerator and denominator. In the remaining partial block the denominator has its zero at j0 solving dj=1 mod q; the numerator zero is its translate by (q+1)/2 mod q. For odd s the contribution to v_p(B_k) is -1 on

    (q+1)/d <= b < (q+1)/d+(q+1)/2,

and zero elsewhere. For even s it is +1 on

    j0+(q+1)/2-q <= b < j0, j0=q-(q-1)/d,

and zero elsewhere. These endpoints are the corresponding integer representatives because p=-1 mod d and d>=4. Summing over q<=dk and subtracting v_p(k) gives the valuation of C_(dk). The constant 1/r is a p-unit. No term in either product is zero as a rational number.

Consequences:

* C_n is p-integral for n<=p. For n<dp^2, v_p(C_n)>=-1 (where zero coefficients have infinite valuation). Indeed k<p^2; if p divides k its first partial-block contribution vanishes and v_p(k)<=1; otherwise that contribution is at worst -1. The p^2 layer is nonnegative. Hence pF is integral through N.
* pF mod p starts in degree e: the first denominator divisible by p occurs at j=M and is not yet matched by a numerator zero. The coefficient is a unit. Section 5 identifies it as H. Since F starts in degree d and dp>e, subtracting Q_F^p does not change it.
* For n>N, v_pi(pi^n C_n)>=e. In N<n<dp^2, n-D>=e. In dp^2<=n<p^3, the block count gives v_p(C_n)>=-3, and n-3D>=p^2+3. In p^s<=n<p^(s+1), s>=3, the bound is v_p(C_n)>=-2s. Here p^s-2sD>=e: at s=3 it follows from p^3-6(p^2-1)>=p+1 for p>=7; on increasing s the left side increases by p^s(p-1)-2D>0.

Integral strict composition preserves all three properties. Terms from the finite initial part of F contribute to scaled degrees n>N with valuation at least n-D>=e; in the infinite tail substitute phi(pi*z)/pi, an integral strict series. Thus for G we have

    G_n integral for n<=p; pG_n integral for n<=N;
    v_pi(pi^n G_n)>=e for n>N; G_1=G_2=G_3=0.            (3)

Since p(p+1)>N, reducing after composition or after truncating Q_G gives the same defect. In particular Delta_G=Delta_F o bar(phi).

## 3. Integral exponentials and independent Frobenius chains

We use the classical Artin–Hasse exponential with positive logarithm

    E_p(x)=exp(sum_{j>=0} x^(p^j)/p^j)
          =prod_{l>=1,p not dividing l}(1-x^l)^(-mu(l)/l).

Here mu is the Möbius function. The product identity follows by expanding the formal logarithms and summing mu over divisors prime to p. Each exponent is p-integral; its binomial coefficients are p-integral by continuity from integers. Consequently E_p has integral coefficients.

For U in 1+zK[[z]] there is a unique factorization

    U=prod_{n>=1} E_p(w_n z^n), w_n in K.

Construct it successively by removing the leading remaining coefficient. The same induction proves that U is integral if and only if every w_n is in O: integral factors and their inverses preserve integrality, and the leading coefficient of E_p is 1. If r_n=[z^n]log U, then

    r_n=sum_{p^j divides n} w_(n/p^j)^(p^j)/p^j.          (4)

Thus chains n,pn,p^2n,... with p not dividing n are independent in these coordinates. This is the ordinary classical Artin–Hasse factorization over the valuation ring; we do not need to posit a Frobenius lift on K. The proof applies to arbitrary ramified polynomial coefficients, not merely coefficients obtained by scaling rational ones.

## 4. Proof of Theorem A

Write g_n=pi^n G_n, r_n=g_n-P_n. Use (3) and (4).

### 4.1 Lower bounds: one separate requirement per active index

If n is in S and p does not divide n, n>=e and v_pi(g_n)=n-D. With no change in its chain:

* For n<D, w_n=g_n is nonintegral.
* For D<=n<N, v_pi(w_pn)=p(n-D)-D<0, because g_pn has valuation at least e.
* For n=N, w_n has valuation p and w_pn has valuation 1. In w_(p^2 n), the contribution w_pn^p/p has valuation p-D<0. The contribution from w_n^(p^2)/p^2 has valuation p^3-2D>=e, and the original tail has valuation at least e. Thus it cannot cancel.

A correction in this chain is necessary, and the degree of the correction must be at least n.

For n=pk in S, 2<=k<=p-1, the unmodified chain gives

    w_pk=pi^(pk)(G_pk-G_k^p/p),

of valuation pk-D<0 by the definition of Delta_G. Therefore this chain also needs a modification. For n=p^2 in S, the chain starts at 1. Without modification w_1=0, w_p=g_p has valuation at least p, and w_(p^2) has valuation 1. In w_(p^3) the contribution w_(p^2)^p/p has valuation p-D<0, whereas w_p^(p^2)/p^2 has valuation at least p^3-2D and the original coefficient has valuation at least e. Again the chain must be modified.

These active indices belong to distinct chains: the p-unit indices exceed p, the indices pk have bases k=2,...,p-1, and p^2 has base 1. This proves M(P)>=|S|. In particular a monomial outside these chains cannot repair one of the obstructions.

### 4.2 The special index 2p cannot be repaired below degree 2p

Assume 2p is active and L(P)<2p. In the chain with base 2 the only possible correction is at degree 2. Put t=w_2=-P_2, since G_2=0. Integrality of w_(2p)=g_(2p)-t^p/p, with v_pi(g_(2p))=2p-D<0, forces v_pi(t)=2: two unequal negative valuations could not cancel. Write r=v_pi(w_(2p))>=0.

In w_(2p^2) the term t^(p^2)/p^2 has valuation 2; the term w_(2p)^p/p has valuation pr-D, which cannot equal 2 because D+2=p^2+1 is not divisible by p. The original term has valuation at least e. If r<p, the second contribution is negative and fails immediately. If r=p, w_(2p^2) has valuation 1. If r>=p+1 (including infinity), it has valuation 2. In the last two cases w_(2p^2)^p/p has negative valuation in degree 2p^3, whereas the other contributions have valuation at least e:

    v_pi(t^(p^3)/p^3)=2p^3-3D>=e,
    v_pi(w_(2p)^(p^2)/p^2)>=p^3-2D>=e.

The original coefficient is in the tail. This is a contradiction for every possible t, not just for rational or bounded-precision coefficients. It proves the extra degree lower bound.

### 4.3 One construction attains both bounds

For each active p-unit n subtract exactly g_n. If 2p is active subtract exactly g_(2p). For k=3,...,p with pk active, replace the integral unscaled coefficient G_k by an integer T_k satisfying T_k=pG_(pk) mod p; otherwise take T_k=G_k. The mismatch guarantees that a replacement is a nonzero change. Every changed coefficient is in a separate chain. The resulting P has exactly |S| nonzero terms and degree given in Theorem A.

Now divide the corrected exponential by the integral factors E_p(pi^k T_k z^k), k=3,...,p. Their logarithms remove the low coefficients and make the unscaled coefficients at pk<=N integral by the congruence. At 2p the original coefficient was removed or already integral. The other coefficients in e,...,N were removed or already integral. Thus the remaining scaled coefficients through N are either zero or have valuation at least e. Beyond N the original tail has that bound, and the additional logarithmic contributions at kp^j, j>=2, have valuation at least kp^j-jD>=e: the inequality holds at j=2 for k>=3 and increases thereafter.

Finally, every coefficient of this remaining logarithm has valuation at least e. Legendre's inequality gives D v_p(h!)<=e h. Its formal exponential therefore has integral coefficients, because each term with h factors has valuation at least e h-D v_p(h!)>=0. Multiplying back the Artin–Hasse factors proves integrality at every order. This establishes simultaneous attainability and completes Theorem A.

A concrete late obstruction is worth noting: at p=7, the chain 2,14,98,686 can conceal the failure of a correction at degree 2 until 686. The case p-unit n=N has a possible obstruction at p^2 n. These are failures of the Artin–Hasse criterion and the corresponding first nonintegral coefficient when the earlier chain factors remain integral; a finite successful initial expansion is not a proof of (1).

### 4.4 Classification of every jointly optimal support (Theorem D)

Let L=L_min and M=M_min as in Theorem A. Every polynomial attaining both minima has a support obtained by choosing exactly one degree from each of the following sets indexed by q in S:

    {q}             if p does not divide q or q=2p;
    {q/p,q}         if p divides q, q!=2p and q<=L;
    {q/p}           if p divides q, q!=2p and q>L.

Hence the number of distinct jointly optimal supports is 2^r, where

    r=#{q in S : p divides q, q!=2p, q<=L}.

This counts positions, not the possible coefficients at those positions. In particular q=p^2 offers p or p^2 (subject to the degree bound), not degree 1.

Proof. Section 4.1 requires a change in each of the |S| distinct Artin–Hasse chains, and M=|S| allows exactly one monomial per active chain and no changes elsewhere. Since L<=N, the only position available in the chain of an active p-unit q is q: pq>=p(p+1)=N+1. For 2p, section 4.2 excludes degree 2; 2p^2>N. For q=pk with 3<=k<p the only possible positions of degree <=N are k and pk. The chain of q=p^2 has three candidate positions 1,p,p^2; it remains to exclude 1.

Suppose the only correction in that chain is at 1, and write A=w_1=-P_1. Integrality requires v_pi(A)>=0. As v_pi(g_p)>=p, integrality of w_p=g_p-A^p/p requires v_pi(A)>=p (a smaller valuation would give a negative contribution of strictly smaller valuation than g_p). If v_pi(A)=p, then v_pi(w_p)=1. In degree p^2, g_(p^2) has valuation at least 1, A^(p^2)/p^2 has valuation p^3-2D>=e, and w_p^p/p has valuation p-D<0. Thus w_(p^2) is not integral.

If v_pi(A)>=p+1, including A=0, then w_p-g_p has valuation at least e. Both w_p and g_p have valuation at least p. The binomial expansion shows v_pi((w_p^p-g_p^p)/p)>=e: for powers of the difference from 1 through p-1 the binomial coefficient is divisible by p and the valuation is at least (p-1)p+e; for power p it is at least pe-D=e. Also A^(p^2)/p^2 has valuation greater than 1. The active defect at p^2 therefore forces w_(p^2) to retain valuation 1. In degree p^3 its contribution w_(p^2)^p/p has valuation p-D<0, whereas the contribution of w_p has valuation at least p^3-2D>=e, the contribution of A has valuation at least (p+1)p^3-3D>=e, and the original coefficient satisfies the tail bound (3). No cancellation is possible. Thus degree 1 cannot be used. This argument covers coefficients throughout K.

For sufficiency, use the construction of section 4.3 for all mandatory positions and low choices k. When the high position pk is selected for k>=3 (including k=p), keep G_k unchanged and replace G_(pk) by G_k^p/p. The active defect ensures that each selected replacement is a genuine change. Factoring out E_p(pi^k T_k z^k), with T_k the resulting low coefficient, gives the same residual valuation bound e and hence all-order integrality by Legendre. All choices of the high or low positions are independent. Retain the high choices only when pk<=L; the fixed mandatory positions already achieve degree L. This proves both necessity and sufficiency of the support rule. QED.

Example: p=23,d=6 and S={24,46,69,92,529,551}. Then L=551,M=6. Degrees 24,46,551 are fixed and each of the pairs (3,69), (4,92), (23,529) contributes one degree. The eight distinct supports all attain both minima. Neither replacing 46 by 2 nor replacing 529 by 1 can do so. The actual coefficients of a correcting polynomial are a separate problem.

### 4.5 Repairing the exceptional obstruction at 2p (Theorem E)

There are two distinct repairs, one keeping the parameter fixed and one changing it. The fixed-parameter repair subtracts g_(2p) z^(2p) (as well as the corrections of other active chains), rather than moving the correction to degree 2. Section 4.3 establishes its all-order sufficiency.

An exact witness from the lemniscatic model p=7,d=4 uses an integral strict change with S={8,14}, [a^14]Delta=1 and G_14=136/21. Adding pi^2 z^2 to the logarithm in place of correcting degree 14, with the correction at degree 8 retained, gives

    v_pi(w_2)=2,
    w_14=pi^14(G_14-1/7),  v_pi(w_14)=14,
    w_98=pi^98 G_98-w_2^49/7^2-w_14^7/7,
    v_pi(w_98)=2.

These coefficients were computed from the actual composed formal series with exact rational arithmetic. In degree 686, the term w_98^7/7 has valuation -34, while all other terms have strictly greater valuation by (3) and the displayed valuations. Consequently v_pi(w_686)=-34. This is a genuine all-order obstruction, not rounding error or a prediction from truncation. For this profile the other chains can be made integral as in section 4.3; no earlier chain failure is needed. The alternative of correcting degree 14 works at every order.

For a coordinate repair write r=[a^(2p)]Delta_G and H=[a^e]Delta_G. Assume r!=0. Work first over F_p to the established cutoff N. Prescribe

    Delta_* = Delta_G - r a^(2p).

By section 5.2 there are unique strict residual jets eta and eta_* through degree D with Delta_G=H eta^e and Delta_*=H eta_*^e. Set beta=eta^(-1) o eta_*. Any integral strict lift of this jet is an allowed change of parameter. The defect of G o beta is exactly Delta_*, by (3) and the transformation law. All other defect coefficients are preserved, so Theorem A lowers the minimum support size by exactly one, with degree recomputed by the same rule. The new parameter agrees with the identity through degree p-1, and its coefficient at degree p is

    t = -r/(eH) = -r/H mod p.

This follows by comparing the first changed coefficient in Delta_G o beta, at e+p-1=2p. In particular no change beginning strictly after degree p can remove this defect. The statement concerns the unique residual jet preserving all other defect coefficients, not a unique full integral lift or a general minimum count of coordinate monomials.

When Delta_G=H a^e+r a^(2p), the required residual jet has the simple form

    beta(b)=b+t b^p-t b^(p^2-p+1),   t=-r/H in F_p.

Indeed beta^p=b^p+t b^(p^2) modulo b^(N+1). Multiplication by beta gives beta^e=b^e+t b^(2p) modulo b^(N+1), since the two degree-(p^2+1) terms cancel and further cross terms have degree at least N+1. Also beta^(2p)=b^(2p) at that precision. Therefore Delta_G o beta=H b^e. Omitting the last term of beta instead introduces the new coefficient Ht=-r at p^2+1, so eliminating the local obstruction alone does not suffice.

For p=7,d=4,H=4,r=1, beta=b+5b^7+2b^43 modulo 7. The partial change creates a defect at 50; the complete change gives (L,M)=(8,1) instead of (14,2). For p=23,d=6,H=19,r=1, beta=b+6b^23+17b^507 modulo 23; the partial change creates a defect at 530 and the full change gives (24,1) instead of (46,2). All-order integrality after the final polynomial correction is a consequence of Theorem A, not of the finite identity alone. QED.

## 5. Proof of Theorem B: explicit optimal coordinate and counts

### 5.1 Time integral, pole, and the defect identity

The coefficient of a^(dj+1) in L_d is h_j/(dj+1). For dj+1<p^2 divisible by p, write j=bp+p-M. The low digit p-M produces a carry in doubling j, cancelling the denominator p. Thus L_* is integral. At dj+1=p^2, j=(M-1)p+p-M; there is one carry and the stripped coefficient has residue

    p [a^(p^2)]L_d=-1 mod p.

For details of the unit calculation used here and below, put c=p-M. For 0<=b<=M-1, the factorial quotient in h_(bp+c), after stripping one p, has the high-digit factor (2b+1)!/(b!)^2 and the same low-digit unit as h_c/p. Therefore

    h_(bp+c)/p=(2b+1)h_b h_c/p mod p.

This follows by grouping the nonmultiples of p into blocks with product -1 and stripping p from the remaining multiples; the powers of 4 reduce using 4^p=4 mod p. Wilson gives

    h_(M-1) h_c/p=-(p-2M)!(2M-2)!
                  =-1/(2M-1)=d/(d-2) mod p.

For b=M-1 the two identities yield the residue -1 at the pole. In particular the full L_d cannot be used as an integral parameter.

To prove Delta_F=H L_*^e, first differentiate. Since

    J=f_d' o L_d=sum_{j>=0} h_j a^(dj+d-1)/(dj+d-1),
    F'=J L_d',

the terms of pJ surviving reduction through degree N-1 have exponent p(db+1) and index j=bp+M-1. Lucas' binomial congruence gives h_j=h_b H mod p (the low digit does not carry), and the stripped denominator is db+1. Hence pJ=H L_*^p at that precision. Multiplying by L_d' proves equality of the derivatives of Delta_F and H L_*^e. This establishes every coefficient whose degree is prime to p, and identifies the leading H.

For the remaining degrees, n=pdk with 1<=k<=m, put

    A_k=sum_{u+v=k-1} h_u h_v/(du+1),
    B_k=sum_{u+v=k-1} h_u h_v/(dv+d-1).

These B_k agree with (2). Both recurrences follow from the same elementary calculation: if S(x)=sum h_j x^j/(dj+t) and R=(1-x)^(-1/2)S, then

    d x(1-x) R' + [t(1-x)-d x/2]R=1.

Taking coefficients at t=1 or t=d-1 gives

    A_1=1, A_(k+1)/A_k=(dk-d/2+1)/(dk+1),
    B_1=1/(d-1), B_(k+1)/B_k=(dk+d/2-1)/(dk+d-1).

Use (2) to split B_(kp) into k blocks of p factors. After stripping the unique p in each numerator and denominator, their respective factors are da+1+d/2 and da+1, a=0,...,k-1. The nonzero residue factors cancel blockwise. It follows that

    B_(kp)=(dk-d/2+1) A_k/(d/2-1) mod p.
    [a^(pdk)]Delta_F =
       ((2dk-d+2) A_k-(d-2)B_k)/((d-2)dk).               (5)

On the other hand [a^(pdk)] H L_*^e comes from L_* times L_*^p. In each summand u+v=k-1 the high index in L_* is vp+p-M. The stripped factorial identity above gives its contribution

    d(2v+1) h_u h_v / ((d-2)(du+1)(dv+d-1)).

Use d(2v+1)=2(dv+d-1)-(d-2) and (du+1)+(dv+d-1)=dk to reduce the sum exactly to (5). This proves the identity at every remaining degree. The derivative alone would not have justified this step.

### 5.2 Optimal parameter, all profiles, and uniqueness

With b=L_*(a), so a=phi(b)=L_*^(-1)(b), the transformation rule in section 2 gives Delta_G=H b^e. Theorem A proves the attainable absolute optimum (e,1).

More generally the coefficient of degree e+i in Delta_F o bar(phi) depends triangularly on the coefficient of degree i+1 in bar(phi), with unit multiplier eH. Hence the coefficients at e+1,...,N may be set arbitrarily and correspond bijectively to the residual strict jets through degree D. Symmetry restricts these indices to multiples of d and the corresponding parameter degrees to 1 mod d. In particular the joint optimum requires the unique residual jet of L_*^(-1). This uniqueness concerns finite reduction modulo p; it is not uniqueness of the full integral coordinate.

The resulting numbers of profiles and ranges are:

| Class | Number of residual profiles | Largest possible degree | Largest possible support | Profiles with degree e |
|---|---:|---:|---:|---:|
| All strict integral | p^(D-1) | N | D | p^(p-2) |
| Symmetric | p^(D/d-1) | D+e-d | D/d | p^m |

For the first line the only free indices compatible with degree e are 3p,4p,...,p^2. For the second line they are pd,2pd,...,mpd. Only one profile also minimizes support in each line. Every integer support size between 1 and the listed maximum is realizable. The possible optimal degrees are the p-unit indices e,...,N and 2p, or the multiples of d in that interval prime to p in the symmetric case. In the unrestricted case there are p^2-p+1 different degrees.

For the one-term correction in an optimal coordinate, the exact set of allowed coefficients is

    P=c z^e, c in pi^e G_e + pi^e O.

Indeed the quotient of two corrected exponentials is exp((pi^e G_e-c)z^e); its coefficients are (pi^e G_e-c)^h/h!, which are all integral exactly when the difference has valuation at least e (use Legendre along h=p^j for necessity).

There is no single rational strict parameter change integral and jointly optimal for infinitely many admitted primes with d fixed. For each fixed coefficient, jet uniqueness and the explicit time formula would force equality with the corresponding coefficient of the rational formal inverse of L_d, modulo infinitely many primes. Hence the entire rational series would have to be L_d^(-1). Integrality of a strict series implies integrality of its inverse, contradicting the pole of L_d at each such prime. The explicit construction is uniform in formula, but its truncation depends on p.

### 5.3 Fixed original coordinate as a corollary

For phi(a)=a the p-unit active positions come from the negative first layer of (2). Write k=ap+b, 0<=a<=M-1 and M<=b<=M+(p-1)/2. This rectangle has (p+1)^2/(2d) positions, its last degree is (p+1)(p+1-d/2), and all its indices are units modulo p. The remaining possible obstructions are precisely the mismatches (5). Consequently

    L_min(F)=(p+1)(p+1-d/2),
    M_min(F)=(p+1)^2/(2d)
      + #{1<=k<=m : (2dk-d+2)A_k != (d-2)B_k mod p}.

In d=4, define R_k=prod_{j=1}^k (4j-1)/(4j-3). Then C_(4k)=1/(4k R_k) and pC_(4kp)=R_k/(4k) mod p, so

    M_min(F)=(p+1)^2/8+m-#{1<=k<=m : R_k=+1 or -1 mod p}.

This recovers the v0.1.4 fixed-coordinate formulas as instances of the global chain classification, rather than independent conjectures.

## 6. Proof of Theorem C: exact precision for the normalized observations

### 6.1 Sufficiency

A coefficient B_n of pG contributes pi^(n-e) B_n to V_G. Its residue modulo p is available once the observation precision exceeds n-e; in the differential the corresponding valuation threshold is n-e+D v_p(n). To read a low coefficient G_k mod p (k<=p) from B_k=pG_k requires one further D, and in the differential also D v_p(k). These statements are coefficientwise, with known pi and p; they do not depend on the unknown higher p-adic digits.

For unrestricted coordinates the last required high index is N, giving valuation N-e=D-1 for the logarithm. The last low index is p, with cost D+p-e=D-1. Hence K0=D suffices for both minima. For degree from the differential only the p-unit indices and 2p matter. At 2p there is no low correction from Q_G^p because G_2=0. The largest required valuation is 2p-e+D=D+p-1. For support size we must also read all p-divisible positions and the required low coefficients. The highest cost is the high index p^2, of valuation p^2-e+2D=3D-p; even the low index p costs only 2D-1. This proves the three upper bounds.

In the symmetric case the last admissible index is N*=D+e-d (a p-unit); the last low coefficient is at degree e-d, also a p-unit. Both are read at precision D-d+1 from V_G. For degree from the differential the high p-unit residues alone suffice, at the same precision. The p-divisible positions are q_j=pdj, 1<=j<=m. Their respective thresholds are

    K_j=q_j-e+D+1.

The largest is 2D-pd+1, proving the symmetric upper bounds.

### 6.2 Lower bounds: constructing indistinguishable coordinate pairs

The following lifting argument is needed because an arbitrary change of a coefficient need not come from an integral coordinate. Start from any permitted G (for sharp global thresholds one may take the optimal coordinate). For the unrestricted family take q=N, 2p, or p^2. Put s=v_p(q), T=q+sD. For the symmetric family take q=N* or q=q_j; s is respectively 0 or 1. All these T are strictly below dp^2, so the unscaled B=pG is integral through T, by section 2.

Modulo p, B begins with H a^e, with eH a unit. Express B and B+a^q through T as H times the e-th power of a strict series. Such a strict root exists and is unique by triangular coefficient comparison. Compose the inverse of the first root with the second to find psi=a+O(a^(q-e+1)) with

    B(psi)-B=a^q mod (p,a^(T+1)).

The low coefficients of G through p are unchanged modulo p, since its first degree is d and d+q-e>p for all selected q. If symmetry is required, the roots and psi preserve it.

For s>=1, lift the parameter successively by adding p^i h for i=1,...,s. At step i require B(psi)-B-a^q to vanish modulo p^(i+1) through degree q+(s-i)D. Modulo p^(i+1) the new contribution is p^i h B'(psi); B'(psi) mod p starts with a unit in degree e-1. The equation for h is triangular division by that leading monomial and its unit series. There are no obstructions in lower degrees: the initial error starts no earlier than d+q-e; the first added h starts no earlier than d+q-2e+1; if s=2 the second starts no earlier than 2d+q-3e+1. These lower indices are greater than 1 in the cases in which they are used. Thus all lifts remain strict. They do not change the low residues of G, because the lifts are multiples of p and its low coefficients are integral. In the symmetric case the errors have support in multiples of d and the corrections have exponents 1 mod d.

At q the difference of the two B coefficients is a unit. The differential first reveals that difference at valuation q-e+sD. For s>=1, terms n<q are divisible by p^(s+1) in the difference; since n>1 and q<=D+1 their differential valuations exceed q-e+sD. For q+jD<n<=q+(j+1)D, 0<=j<=s-1, the difference is divisible by p^(s-j), so its valuation after scaling and differentiation again exceeds q-e+sD. For s=0 the earlier nonzero differences start at d+q-e, and are divisible by p, giving the same strict inequality without differentiation. At the unit index q=N or N*, the logarithm first differs at valuation q-e.

We must also bound the whole tail, not just the constructed jet. Contributions of original degrees below dp^2 have integral B coefficients and, after scaling, all degrees n>T have valuation at least n-e>T-e. For original degrees dp^2<=n<p^3, the partial-block formula yields v_p(n C_n)>=-1 (only the odd p layer can subtract). Hence the normalized differential has valuation at least n-e. For p^r<=n<p^(r+1), r>=3, the bound is v_p(n C_n)>=-ceil(r/2), so its valuation is at least n-e+D(1-ceil(r/2))>T-e. Indeed the largest possible T is p^2+2D=3p^2-2, and p^3-D>3p^2-2 for p>=7; the lower bound grows thereafter. These inequalities are preserved under substitution of the integral strict scaled parameter and multiplication by its derivative. For the logarithm comparison at q=N or N*, use v_p(C_n)>=-3 for dp^2<=n<p^3 and >=-2r on subsequent blocks. Then n-e-2D>q-e in the first block, and p^r-e+(1-2r)D>q-e in subsequent blocks, by p>=7, d>=4. Again strict integral composition preserves the bounds. Thus the first visible difference is a statement about the entire observed series.

The change in the defect is exactly a^q through N. Taking the initial defect to be H a^e shows that q=N changes both minima while matching the logarithm below D; q=2p changes the degree while matching the differential below D+p; and q=p^2 changes support size from one to two without changing the degree, while matching the differential below 3D-p+1. This establishes all unrestricted lower bounds. The symmetric witnesses with q=N* and q=q_m give the other lower bounds. For several hidden symmetric q_j, the same root construction with their sum and one p-lift through the degree immediately preceding the smallest active q_j realizes any assignment to the hidden residues; the valuation comparison uses that smallest degree. Thus after the degree threshold, if v active indices are already visible and h symmetric p-divisible positions remain invisible, the compatible support sizes are exactly v,...,v+h.

The finite precision verifier constructs examples around the original F. Transporting both by the same integral optimal change preserves the first nonzero scaled residue because the scaled change is the identity modulo pi. For q=2p that transport can mix later p-divisible indices; the all-order argument above constructs the exact single-index change directly around the optimal coordinate. We distinguish the numerical witnesses from that general proof.

## 7. Examples and relation to classical elliptic functions

For p=23,d=6 we have e=24, D=528, N=551, m=3:

| Coordinate or class | Minimum degree | Minimum support |
|---|---:|---:|
| Original | 504 | 51 |
| Adapted by truncated classical time | 24 | 1 |
| Maximum in symmetric subclass | 546 | 88 |
| Maximum without symmetry | 551 | 528 |

A symmetric coordinate may have degree 24 but any support size from 1 to 4. The unrestricted analogue permits 1 through 22. In the symmetric subclass the three additional differential thresholds are 643,781,919; both the logarithm and the differential for degree need only 523. In the unrestricted class the thresholds are 528,551,1562. In particular changing the coefficient of degree 529 in Delta changes the support without changing the degree; the factor 529=23^2 in the derivative delays its visibility to valuation 1561.

At any admissible p and d the reduction of V_G modulo pi is H z^e, independently of the strict coordinate. This follows from (3): the low coefficients before e have an extra p, the remaining high terms have strictly positive scaled valuation after normalization. The ordinary residual differential is consequently the same. A reduced Cartier observation alone cannot distinguish the correction requirements of the coordinate pairs above.

For d=4 this is the lemniscatic model. In d=6 let u=L_6^(-1). Then X=u^(-2) satisfies X'^2=4X^3-4 with leading term t^(-2), so X=wp(t;0,4). Also

    (log u)''=-u^(-2)-2u^4,
    (log sigma(t;0,4))''=-wp(t;0,4).

Both sigma and u are odd and normalized with derivative 1. Comparing the second derivatives and the two initial constants gives

    exp(f_6(t))=(sigma(t;0,4)/u(t))^(1/2),

the formal square root with constant 1. This is a specified normalized ratio, not the ordinary p-adic sigma function itself. For d>6 we study a formal family; no general elliptic-curve interpretation is asserted.

Earlier [theta notes](PADIC_THETA.md) and [unscaled Dwork congruences](THETA_DWORK.md) concern additional questions, including the first mixed hidden block at degree 4p in direct time variables. They remain distinct from the present optimization in the scaled curve parameter. The two-variable direct kernel is not silently identified with its composition by L_d. Neither the Fourier reflection lifts of [PADIC_LIFTS.md](PADIC_LIFTS.md) nor a general CM theta normalization or RH follows from this manuscript.

## 8. Reproduction, status and prior art

Run the standard-library Python scripts with assertions enabled:

    sha256sum -c SHA256SUMS
    python verify_optimal.py
    python verify_coordinates.py
    python verify_theta_precision.py
    python checks/theta_supports/verify_supports.py
    python checks/theta_supports/verify_repair.py

The coordinate and precision scripts are the exact source files of the unrestricted-coordinate and sharp-precision packages, respectively, whose outputs were independently replayed before this version. Their SHA-256 digests and expected summaries are recorded in [THETA_AUDIT.md](THETA_AUDIT.md). The source contains finite exact modular checks, not an automated proof of the universal inequalities. The verifier of the coordinate theorem explicitly records the mutations that were rejected within its finite bounds; ten additional omissions were not detected before its cutoff. They are not reported as successful rejection tests. The mathematical argument supplies the all-order claim.

The additional support and repair verifiers are byte-identical to the two original source programs, sharing the same series.py. They reproduce 77 supports in 28 profiles and 14 repair profiles, including the exact rational example with v_pi(w_686)=-34. Their expected output hashes and the distinction between local checks and an all-order proof are in THETA_AUDIT.md.

Relevant classical antecedents:

- T. Honda, *Formal groups obtained from generalized hypergeometric functions*, Osaka J. Math. 9(3) (1972), 447–462, https://doi.org/10.18910/3888. In Honda's notation the time integral L_d belongs to the family with hypergeometric denominator N=d and S={1/2}, since h_j=(1/2)_j/j!. His theory of the invariant differential, parameter, integrality of the formal group law and height is classical background. We do not claim discovery of L_d or the use of its inverse as a formal parameter. The specific objective here is polynomial correction of the separately defined ramified exponential (1), including optimal support, a prime-dependent truncation, and observation precision. A systematic comparison with Honda's congruences and parameter theory remains necessary.
- N. M. Katz, *Witt vectors and a question of Keating and Rudnick*, https://web.math.princeton.edu/~nmk/wittchar31.pdf (Artin–Hasse factorization / Witt vectors).
- M. Hazewinkel, *Twisted Lubin–Tate formal group laws, ramified Witt vectors and (ramified) Artin–Hasse exponentials*, Trans. AMS 259 (1980), 47–63, https://doi.org/10.1090/S0002-9947-1980-0561822-1. Ramified analogues are substantial prior art; our chain proof uses the classical exponential.
- B. Mazur and J. Tate, *The p-adic sigma function*, Duke Math. J. 62 (1991), 663–688, https://doi.org/10.1215/S0012-7094-91-06229-0 (ordinary reduction; do not identify their normalization with the present one).
- K. Bannai and S. Kobayashi, *Algebraic theta functions and the p-adic interpolation of Eisenstein–Kronecker numbers*, https://arxiv.org/abs/math/0610163 (normalized CM theta and p-adic properties, including supersingular motivation).
- NIST DLMF, sections 23.2–23.5, https://dlmf.nist.gov/23.5 (classical Weierstrass functions).
- S. Anni, A. Ghitza and M. Medvedovsky, *Elementary Symmetric Functions and Deep Power-Sum Congruences*, INTEGERS 24 (2024), A46, Prop. 27 and Cor. 29, https://math.colgate.edu/~integers/y46/y46.pdf (classical Artin–Hasse integrality).

These references establish context and identify necessary comparisons. This is a preliminary bibliographic check, not an exhaustive priority survey or a claim that the specific classification is absent from the literature. The candidate contribution is the exact finite support criterion, its exceptional chains, enumeration of all jointly optimal supports, an explicit repair preserving other defect coefficients, the optimization achieved by the prime-dependent truncated-time parameter, and the precision thresholds for this specified problem. Full human refereeing or formal verification and a focused priority comparison remain necessary before presenting the work as a refereed result.
