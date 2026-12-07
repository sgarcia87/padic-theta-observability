# Exceptional invisible theta: optimal support and degree/support trade-off

Working research, 6 December 2026. Research direction: Sergi Garcia Mecinas. AI-assisted follow-up to the three original notes `Theta_otras_clases_de_primos.zip`, `Theta_correccion_minima_rama_invisible.zip`, `Theta_optimo_excepcional_p17.zip`. Baseline: [theta v0.1.6 and all-order audit](https://github.com/sgarcia87/padic-theta-observability/tree/6f90a57bea0ab150390eac20dc275018e4d17269). No release, human peer review, or bibliographic priority claim.

## Model and three profiles

Let d>=4 be even, p>d prime, p²=-1 mod d, and d/2<A<d-1 for A=-p^{-1} mod d. This is precisely the previously identified exceptional invisible class. Keep F, the strict integral substitution G=F∘phi, and pi^(p²-1)=-p from the previous work. Let D=p²-1, N=D+p, M=2D+p, h=d ceil(p/d)=p+b, n0=ph. Here 3<=b<d, b is odd. The previously established minimum degree is n0. We refine support minimization; degree and support are separate objectives.

Use the rational coefficient formula C_(dk)=B_k/(dk), B_1=1/(d-1), B_(k+1)/B_k=(dk+d/2-1)/(dk+d-1). Define three polynomials over F_p:

* W = the p-th root of the p-divisible-degree part of (pF-Q^p) mod p through N, where Q is F through degree p; W is truncated through p.
* U = the remaining (p-unit-degree) part of pF mod p through N.
* V = the p-th root of p²F mod p through M, truncated through 2p.

Their initial degrees are respectively d, p²+1, h. For any strict integral phi, the corresponding profiles are W_phi=(W∘bar(phi)) through p, U_phi=(U∘bar(phi)) through N, V_phi=(V∘bar(phi)) through 2p. In particular only the mod-p jet phi=x(1+sum H_j x^j), j<=p-2, matters. All three profiles have exponents that are multiples of d before substitution.

Here are valuation details. For each q=p^s the numerator and denominator zero indices in a block are separated by (q+1)/2 cyclically; complete blocks cancel. The first layer never contributes negatively (A>d/2), the second first becomes negative at k=(p²+1)/d. Since p mod d=A, this k is congruent mod p to the first denominator index (Ap+1)/d; the first-layer balance there is zero. Hence the first p-unit-degree term of pF is at p²+1, with nonzero residue. The first degree with v_p(C)=-2 is the first multiple of dp after p²+1, namely ph; k=h*p/d is in the negative second-layer interval since its distance to the start is <p. The earlier first obstruction lemma gives W's nonzero leading degree d, with coefficient (A-d+1)/(2A(d/2-1)(d-1)). Before N all coefficients of pF are integral; before M all coefficients of p²F are integral and the latter reduction has only degrees divisible by dp. Indeed v_p(C_(dk))>=-1-v_p(k) before p³, and k<p² through M. There are no multiples of p strictly between p² and p²+p; thus U can never mix with the p-divisible-degree part in the critical window, even in a nonsymmetric coordinate. Low Q commutes with composition at the required truncation because p(p+1)>N. This proves the profile transformation laws.

For n>M and n<p³, v_p(C_n)>=-2 except at multiples of dp², where v_p(C_n)>=-3 and n>=dp². Thus n+D v_p(C_n)>=p+1. For p^s<=n<p^(s+1), s>=3, the elementary layer bound v_p(C_n)>=-2s gives the same inequality since p>=7 and p^s-2sD>=p+1. The tail bound survives integral composition: earlier terms of degree <=M have v_p>=-2, and later terms can only gain scaled valuation. These are all-order bounds, not truncation assumptions.

## Theorem 1: minimum support at any fixed coordinate

For every strict integral phi, the exact minimum number of monomials (without a degree cap) is

    |supp W_phi| + |supp U_phi| + |supp V_phi|.

Proof. Use Artin-Hasse chain coordinates w_n, with log coefficient l_n=sum_{p^j|n} w_(n/p^j)^(p^j)/p^j. Integrality is equivalent to all w_n integral, since the Artin-Hasse factors are integral and their first coefficients allow recursive recovery. A correction at a single index can affect only its own p-free chain.

* W: for an active index k<p, w_pk has valuation pk-D<0 in an unmodified chain (the first two coefficients give exactly the defect). For k=p, w_1=0, w_p has valuation >=p, w_(p²) has valuation 1 and w_(p³) fails; the older terms and original tail have valuation >=p+1. All k>=d.
* U: an active index n in [p²+1,N] is p-unit, w_n has valuation r=n-D in [2,p]. If r<p, the next coefficient of the chain fails from pr-D<0. If r=p, its successor has valuation 1 and the following one fails from p-D<0. In that case the older term has valuation p³-2D>=p+1. Original higher coefficients lie in the healthy tail.
* V: for h<=k<2p, k is a p-unit. The coefficient at pk has valuation pk-2D<0 and is 2 mod p. If the log term at pk is unchanged, no integral choice of w_k can cancel it, since v_pi(w_k^p/p) is 1 mod p (or infinite). Thus a monomial at pk itself is mandatory. For k=2p, if active, the chain has base 2, w_2=0 and w_(2p) has valuation >=2p (F begins at d and the first pole starts at dp). Then w_(2p²) has valuation 2; its successor fails from 2p-D<0, whereas older contributions are integral with valuation >=p+1. At least one correction is necessary in this chain too.

These chain bases are all distinct: W uses d..p-1 and possibly 1, U uses p²+1..N, V uses h..2p-1 and possibly 2. Hence their counts add. For sufficiency, replace each active low G_k by an integral T_k lifting pG_pk mod p, subtract each original scaled coefficient at an active U index n and an active V index pk. Remove the integral factors E_p(pi^k T_k z^k), k=d..p (T_k=G_k for inactive k). All remaining log coefficients through N have valuation >=p+1; the U and V terms have been removed; between N and M any remaining unscaled coefficient has valuation >=-1. Additional Artin-Hasse terms at kp^j, j>=2, have valuation >=kp^j-jD>=p+1 because k>=d. The healthy tail is unchanged in the required bound. Legendre's inequality gives integrality of the exponential of the remaining log. Exactly the stated number of monomials suffices. This proof includes nonsymmetric coordinates and the two boundary chains k=p and k=2p.

## Theorem 2: exact support at minimum degree

Let L=p-b-1. Normalize V by a strict mod-p coordinate psi so that V∘psi=V_h x^h through degree 2p. This is unique through relative order p-b because the leading exponent h is a unit. Define

    m_deg = 1 + |supp(W∘psi through p)|
              + |supp(U∘psi through p²+1+L)|.

Then m_deg is the minimum support among corrections of degree <=n0, over *all* strict integral coordinates. To prove necessity, every active V_phi index k=h+1,...,2p-1 forces a correction at pk>n0 by the valuation congruence above. Thus their coefficients must vanish. The resulting triangular equations force the first L relative coordinate coefficients to equal psi's. They fix all of W since p-d<=L, and fix U through p²+1+L. The lower bound adds their distinct chains to the inevitable correction at n0. For sufficiency, normalize V completely. Its original support is in multiples of d, so psi is symmetric (only relative orders divisible by d). At relative order p-b, which is not divisible by d since p-b=2p-h and gcd(p,d)=1, both psi's coefficient and the corresponding U coefficient are zero. At higher relative orders we can eliminate every remaining U term through N using its nonzero leading derivative; these changes leave W and V unchanged. Lift the resulting strict coordinate integrally. Theorem 1 gives exactly m_deg terms of degree <=n0. Since the leading V term forces n0, this attains minimum degree. No assumption of symmetry in the lower bound. This is an algebraic criterion, not a closed numerical formula in d,p.

## Global finite support optimization and a genuine Pareto separation

By Theorem 1 the unconstrained global problem is exact finite minimization over the p-2 relative coordinate coefficients, including all nonsymmetric jets. At each order j an in-range coefficient of each profile is affine in H_j, with nonzero slope equal to its leading degree times its leading coefficient. Earlier coefficients cannot change. Enumerate all H_j in F_p, pruning only when the accumulated support cannot beat the incumbent. `global_search.py` uses the coefficient recurrence j[H^e]_j = sum_{i=1}^j ((e+1)i-j) H_i [H^e]_(j-i). All j<p. `independent.cpp` uses direct truncated polynomial products instead. To exclude a degree cap B>=n0, additionally require zero V coefficients for h<k<2p with pk>B. Ignoring k=2p in this restriction is a *relaxation* of the feasible set: valid for impossibility proofs, not sufficient for a capped upper bound. Upper bounds are independently checked by explicit coordinates.

For d=10,p=47, the exact Pareto frontier (degree, terms) is {(2350,10),(2820,9)}. Explicit symmetric coordinates, with unscaled low replacements T_k and deletion of the other indicated coefficients:

| Coordinate phi | Low T | High correction indices | Pair |
|---|---|---|---|
| b+9b^11+21b^21+12b^31+31b^41 | 10:46,20:23,30:43,40:32 | 2210,2220,2230,2240,2250,2350 | (2350,10) |
| b+21b^11+31b^21+19b^31+41b^41 | 10:46,20:44 | 2210,2220,2230,2240,2250,2350,2820 | (2820,9) |

In each case P has pi^k(G_k-T_k) z^k at the low indices and pi^n G_n z^n at the high indices. Both attain the all-order bound by Theorem 1. Python search finds no support <=8, and no support <=9 at cap 2819; the separate C++ control visits 15,114 and 84,046 nodes respectively and agrees, also finding a feasible relaxed jet at cap 2820. The independent rational-convolution/modular Horner witness checker confirms both explicit profiles and correction supports. Thus global degree and global support minima are not always jointly attainable. This is a finite exhaustive certificate of the example, not a general formula for unconstrained support.

## Audit and scope

All nine original SHA256 entries of the three original packages and all three frozen JSONs reproduced exactly. The degree-optimal criterion was run on all 19 qualifying pairs with even 4<=d<=60, d<p<220. Four cases (10,17),(10,37),(26,47),(10,47) compare all coefficient valuations and unit residues through M against independent exact rational convolution. For four additional completed unrestricted searches the minimum support equals the degree-conditioned one: (26,47):4, (10,37):8, (26,73):6, (34,89):6; (10,17):4 also reproduces the earlier result. These are finite checks. Search of (34,157) and a direct exact rational expansion of the p47 composed exponential timed out and are excluded from retained results. The witness checker instead uses exact rational source coefficients reduced mod p and modular Horner composition; no direct p47 exponential truncation claim. The analytic tail and chain arguments provide sufficiency at every order. The three original AI-assisted notes are the antecedent, not claimed as new here. Priority, external AI/human review, and remaining visible prime classes are open.
