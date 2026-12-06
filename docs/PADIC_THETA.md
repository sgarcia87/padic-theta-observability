# Lemniscatic formal multiplication, Cartier residues and local theta kernels

Working supplement l1–l3, 5 December 2026. Research direction: Sergi Garcia Mecinas. Derivations, computations and internal review assisted by ChatGPT. **Not independently audited by Claude, human peer-reviewed or Lean-formalized.** The previous finite-characteristic results retain their separate review status. Bibliographic priority is open. Rights notice: LICENSE.md.

## 1. Formal group and the first reflection defect

Let Y(a)=(1-a^4)^(1/2), Y(0)=1, h_j=binom(2j,j)/4^j, and

    L(a)=sum_(j>=0) h_j a^(4j+1)/(4j+1),
    I(a)=sum_(j>=0) h_j a^(4j+3)/(4j+3).
    x(t)=L^(-1)(t), A_n=x^(n)(0).

Thus x''=-2x^3 and x'=Y(x). The invariant derivation D=Y partial_a on the curve, with D(Y)=-2a^3, shows A_n are integers. Fix p=4m+3 prime, H=h_m. Valuations satisfy v_p(p)=1.

**Denominator bound.** For n=4j+1 and s=v_p(n), the residues of j modulo p^k for k<=s are (p^k-1)/4 for even k and (3p^k-1)/4 for odd k. The latter contribute a carry to the binomial valuation. Hence v_p(h_j)>=ceil(s/2), and

    v_p([a^n]L)>=-floor(s/2)>=-(n-1)/(p^2-1).       (1)

The last step follows from n>=p^(2 floor(s/2)) and (p^2)^k>=1+k(p^2-1). This weighted inequality survives compositional inversion: each product l_k x_(i1)...x_(ik), sum i_j=n, in L(x)=t has valuation >=-(k-1+sum(i_j-1))/(p^2-1). Induction gives

    v_p(A_n)>=v_p(n!)-floor((n-1)/(p^2-1)).          (2)

The same bound holds for the nth derivative of F(x(t)) at zero if F is integral in a, by the same product estimate. In particular L and x are integral in degrees <p^2. The leading term of (2) for fixed p is n p/(p^2-1)+O(log n). This local height-two estimate is classical in nature, not a novelty claim.

**Recovering the second digit.** Formal multiplication [p](a)=x(p L(a)) satisfies [p](a)=p L(a) mod p^3 in degrees <p^2, because x(t)=t+O(t^5) and the coefficients used in these degrees are integral. Independently of the derivative recurrence one can construct [p] by iterating the curve addition law (aY(b)+bY(a))/(1+a^2 b^2). Put U=[p](a)/(pa) in degrees <=p-3. Lagrange inversion yields A_n=(n-1)![a^(n-1)]U^(-n) mod p^2 for 1<=n<=p-2. The reflection of DUALITY.md holds mod p. Its defect for the lift kappa=A_(p-2) is E_p(n)=(n! A_(p-1-n)-kappa^n A_n)/p mod p. Writing U=U0+pU1 mod p^2, the first-order response is A_n=a_n+p b_n, where a_n=(n-1)![a^(n-1)]U0^(-n), b_n=-n![a^(n-1)]U1 U0^(-n-1) mod p. Substitution gives the defect; this is reconstruction from more information, not a formula from the mod-p symmetry alone.

For p=19,n=5 the two sides are 122 and 46 mod 361, hence E=4. The formal coordinate change phi(a)=a+19(a^13+7a^17) preserves the reduction and the jet of [p] mod p^2 through degree 17. Indeed [p] is divisible by p in those degrees and conjugation by phi changes it by O(p^2). Since L(a)^13=a^13+7a^17 mod (19,a^18), phi(x(t))=x(t)+19t^13 mod (361,t^18); only A_13 changes by 19*13! in this range. Wilson gives 5!13!=1 mod 19, so E becomes 5. This is a counterexample to sufficiency of the truncated multiplication mod p^2, not to a formula for the original fixed coordinate.

## 2. First theta obstruction

Define f=log theta by f(0)=f'(0)=0, f''=x^2. Analytically this is the square-lattice Weierstrass sigma translated to the half-period t0 with wp(t0)=0 (g2=4,g3=0), divided by sigma(t0) and multiplied by exp(-zeta_W(t0)t). Indeed -x^2 and wp(t+t0) satisfy u''=6u^2-2 with the same initial conditions. The arguments below use only the formal differential equation.

For F(a)=f(L(a)), F'=I/Y, whence

    [a^(4k)]F=(1/(4k)) sum_(j=0)^(k-1) h_j h_(k-1-j)/(4j+3).

The coefficients in degrees <p+1 are p-integral. In degree p+1 the sole new denominator is p in j=m; the coefficient has valuation -1 and p[a^(p+1)]F=H mod p. Exponentiating does not change the first nonintegral residue, since all factorials used to that degree have arguments <=(p+1)/4<p. Composition with L or x, integral and tangent to the identity through this degree, preserves it as well. Therefore theta itself has first nonintegral ordinary coefficient in degree p+1, and

    theta^(p+1)(0) = -H mod p.                       (3)

Here H is the coefficient of Cartier on a^2 da/Y in the normalization of DUALITY.md for p>3; the binomial formula also covers p=3. This shows why (2) for integral formal functions cannot automatically be applied to theta.

Let K(a,b)=theta(L(a)+L(b))/(theta(L(a))theta(L(b))), J=log K. The axes of K equal 1. It is integral below total degree p+1. The homogeneous degree p+1 part of pK reduces to H((a+b)^(p+1)-a^(p+1)-b^(p+1))=H(a^p b+a b^p). Multiplication by exp(-H(a^p b+a b^p)/p) makes K integral through degree p+1, not necessarily beyond.

## 3. Infinite tower and its limitations

The coefficient of b in both K and J is exactly I(a). For r>=0 put n=p^(2r+1), j=(n-3)/4. Then c_r=[a^n b]K=h_j/n and

    v_p(c_r)=-(r+1),
    p^(r+1)c_r=(-1)^r H mod p.                      (4)

Proof: the base-p digits of j, low to high, are m,3m+2,m,...,3m+2,m. Doubling j has exactly r carries, and the digits of 2j are 2m followed by 2r copies of 2m+1. Thus v_p(binomial)=r. For N with digits d_i, the unit of N! is (-1)^v_p(N!) times product d_i! mod p, by repeated separation of multiples of p and Wilson. The binomial unit is therefore (-1)^r binom(2m,m) times (((2m+1)!)/((3m+2)! m!))^(2r). The squared factor is 1 by Wilson; 4^j=4^m mod p by the digit sum. Dividing by 4^j and n proves (4).

No polynomial P(a,b) with zero constant can make exp(P)K integral in all degrees over Z_p: otherwise its restriction exp(P(a,0)) is an integral unit, so dividing its b derivative on that axis by the unit would make I(a)+partial_b P(a,0) integral. This contradicts (4) at arbitrarily high degrees. Nor does an infinite correction supported only on a^(p^(2r+1))b and their transposes suffice. At p=7 the coefficient [a^35 b]K=1287/229376 has valuation -1, with residue 6 after multiplying by 7. Degree 35 is not a power of 7.

## 4. All-order cancellation changes the object

The addition law gives

    partial_a partial_b J =
       (a^2 Y(b)/Y(a)+b^2 Y(a)/Y(b)+2ab)/(1+a^2 b^2)^2.

The first two terms are even in both variables. Let O be their double primitive with zero axes. It is odd in both variables. The third term is the mixed derivative of (1/2)log(1+a^2 b^2); the zero axes then give J=O+(1/2)log(1+a^2 b^2). Hence

    K(a,b)K(a,-b)=1+a^2 b^2,
    exp(-O)K=sqrt(1+a^2 b^2).                       (5)

The right sides are integral for every odd p. This is a classical-type theta addition identity, not a claim of priority. O itself has infinitely many nonintegral coefficients, and its removal deletes the whole odd-odd sector, including the derivatives linear in b. It cannot be substituted for an integral normalization preserving the original differential directions.

## 5. Height-two rescaling and Frobenius

Adjoin pi with pi^(p^2-1)=-p and reduce modulo the maximal ideal (pi), NOT modulo p. Put ell(z)=L(pi z)/pi, q(z)=x(pi z)/pi. Bound (1) shows ell is integral and the coefficient valuations are positive except potentially n=1,p^2 (strict Bernoulli inequality for higher powers). In degree p^2 the digits of j=(p^2-1)/4 are 3m+2,m, with one carry; the unit factorial calculation used above gives h_j/p=-1 mod p. Thus the residue of ell is z+z^(p^2); its integral compositional inverse reduces to

    qbar(z)=sum_(r>=0) (-1)^r z^(p^(2r)).

For n=4j+3, s=v_p(n), the residues of j modulo p^k for k<=s are (p^k-3)/4 at odd k and (3p^k-3)/4 at even k. The even k contribute carries, so v_p(h_j/n)>=-ceil(s/2). The weighted valuation of the coefficient of z^n in (p/pi^p)I(pi z) is at least 1+(n-p)/(p^2-1)-ceil(s/2), positive except possibly n=p (where it is zero). The inequalities follow directly from n>=p^s; the s=0 case is positive even at n=3. At n=p the coefficient is H. Composition with q therefore gives the integral derivative series

    D_p(z)=(p/pi^(p+1)) d/dz log theta(pi z)
    D_p bar(z)=H qbar(z)^p.                         (6)

For the linearly scaled kernel theta(pi(z+w))/(theta(pi z)theta(pi w)), the two derivatives of its log, normalized by p/pi^(p+1), reduce to H qbar(w)^p and H qbar(z)^p respectively. These equal the derivatives of H(qbar(z)^p qbar(w)+qbar(z)qbar(w)^p), because qbar is additive and qbar'=1.

**Unresolved:** derivative equality over the residue field cannot be integrated to assert a full coefficient normal form. For example, adding lambda z^p w^p with lambda=pi^(p+1)/p is invisible to the normalized residual derivatives but its exponential is not integral, since v_p(lambda)=1/(p-1)-1<0. This is an abstract obstruction, not a claim that the term occurs in this specific theta. A Dwork-type argument with the correct coefficient ring and Frobenius would be needed. No automorphic lift, global rank, determinant lower bound or Riemann-hypothesis proof follows.

## 6. Reproduction, provenance and literature

Run python verify_padic.py (Python 3.8+, no third-party packages, do not disable assertions). The check uses ordinary rational Taylor recursion from the ODE, composition, direct binomials and weighted valuations. It is finite corroboration, not a proof of the infinite statements. This public supplement selects the local mathematical core of l1–l3. The four original scripts, including a separate reproduction of Rubinstein's appendix A.4 model, were rerun in fresh extractions; all four JSON outputs matched byte for byte and 14/14 internal manifest entries passed. The original packets remain unaltered in private continuity storage. The external model is not a new result and is not included here.

Classical antecedents include L. Carlitz, *Some Arithmetic Properties of the Lemniscate Coefficients*, Math. Nachr. 22 (1960), 237–249, https://doi.org/10.1002/mana.19600220312 ; G. Shimura, *Theta functions with complex multiplication*, Duke Math. J. 43 (1976), 673–696; and NIST DLMF https://dlmf.nist.gov/20.7 (addition formulas). Priority of the particular residues and formulation has not been established by a complete literature comparison.

Motivation for comparing the height-two series and local pairing: M. O. Rubinstein's study guides, https://www.math.uwaterloo.ca/~mrubinst/alpoge_claude_grh/ (outline v1.5, 27 November 2026, sections 6 and 12). The author explicitly distinguishes outlined theorems A–C from those proved in the guide. Earlier work consulted indexed extracts, not the full visual PDFs or Lean development. The lemniscatic square-lattice specialization here is not the general CM setting of that proof. We do not claim independent verification of the external proof, its coefficient normal form or its global estimates.
