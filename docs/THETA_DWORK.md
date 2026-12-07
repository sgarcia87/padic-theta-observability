# Hidden Frobenius blocks and a finite theta normalization

Working supplement v0.1.3, 6 December 2026. Research direction: Sergi Garcia Mecinas. Derived with AI assistance and checked by ChatGPT, including exact reproduction of both private work packages and a further rational Lagrange-inversion check. Not human peer-reviewed, Lean-formalized or independently audited by Claude. Bibliographic priority remains open. See [LICENSE.md](../LICENSE.md).

We continue the fixed lemniscatic model in [PADIC_THETA.md](PADIC_THETA.md), not a general CM theta function. Let p=4m+3>=7 be prime, x=sl, f''=x^2, f(0)=f'(0)=0, theta=exp(f), and J(t,s)=f(t+s)-f(t)-f(s). Write h_j=binom(2j,j)/4^j, L(a)=a H(a^4), H(z)=sum H_j z^j, H_j=h_j/(4j+1). The inverse of L is x. Write f_d=[t^d]f.

## 1. Finite Frobenius congruence

**Proposition.** Coefficientwise in Q_p, in degrees below p^2,

    p f(t) = h_m t^(p+1) + f(t^p) mod p.

In this truncation both sides are integral. The ordinary time variable is not yet ramified.

**Proof.** The coefficients of L below degree p^2 are p-integral: if 4j+1<p^2 is divisible by p, the low digit of j is u=3m+2, forcing a carry in the central binomial coefficient. Thus x and x^2 are integral through the needed degrees by compositional inversion. The support of f is in degrees divisible by four; f_d=[t^(d-2)]x^2/(d(d-1)). Below p^2 the only possible nonzero residues of p f_d are at d=(4k+1)p+1 or d=4kp. Lagrange inversion gives

    [t^n]x^2 = (2/n)[a^(n-2)]H(a^4)^(-n).

The following coefficient identities are all in F_p. Put S=(1-z)^(-1/2), so S=H+4zH' wherever the low coefficients are used; put I_0=sum h_j z^j/(4j+3), with denominators units in the ranges used below.

For d=(4k+1)p+1 (0<=k<=m), n=d-2. Frobenius reduces the needed H power to H(z) H(z^p)^(-(4k+1)), at index kp+m. Lucas gives H_(ap+m)=h_a H_m for a<=k, since 4m+1=-2 mod p. Hence the coefficient reduces to H_m [z^k]S H^(-(4k+1)). For k>0 this vanishes, by taking the degree-k coefficient of

    H^(-4k) - z (H^(-4k))'/k.

At k=0 the residue of p f_(p+1) is h_m.

For d=4kp (1<=k<=m), n=4kp-2. For the required blocks a<=k-1, low digits 0<=r<p obey

    H_(ap+r)=h_a H_r (r!=u),
    H_(ap+u)=h_a H_u * 3(2a+1)/(4a+3).

The exceptional formula follows by separating the single carry in the binomial coefficient: after division by p, the high-block factor in the binomial unit is (2a+1)h_a; the denominator contributes 3/(4a+3). There is no second carry in this range. In the first block H_r vanishes above 2m+1 except at u. The values H_(2m+1)=1 and H_m H_u=-1/3 follow from Wilson: removing the factor p from h_u gives h_u/p=-((2m+1)!)/(u!^2 4^u), and h_m h_u/p=2.

The coefficient of z^(jp+p-1) in H^2 (j<=k-1) therefore comes from low digit pairs (2m+1,2m+1), (m,u), (u,m). Their sum, by symmetry of the high digits a,b with a+b=j, is

    sum_(a+b=j) h_a h_b (1-2(2a+1)/(4a+3))
      = [z^j] S I_0.

Here n=4kp-2, so the coefficient needed for Lagrange inversion is at kp-1 in H^2 H(z^p)^(-4k), and 2/n=-1 mod p. Dividing by d(d-1)/p gives

    p f_(4kp) = (1/(4k))[z^(k-1)] S I_0 H^(-4k) = f_(4k) mod p.

The final equality is Lagrange inversion for F(a)=f(L(a)), with F'(a)=a^3 I_0(a^4) S(a^4). These two families exhaust the possible residues and prove the proposition.

## 2. First hidden mixed block

Taking total degrees at most 4p (which is below p^2 for p>=7), the proposition yields

    pJ(t,s) = h_m (t^p s + t s^p)
       + (t^(3p)s^p + t^p s^(3p))/3 + t^(2p)s^(2p)/2
       mod (p, (t,s)^(4p+1)).

Here f_4=1/12 and p f_(4p)=1/12 mod p. The degree-4p block is nonzero and both ordinary partial derivatives annihilate it in characteristic p. The possible lower mixed monomial t^p s^p is exactly absent because 2p is not divisible by four. Thus this is the first nonzero mixed block in the common derivative kernel of the stated unscaled residue. It is not a claim about the first hidden block of a different normalized CM kernel.

After the scaling pi^(p^2-1)=-p and normalization p/pi^(p+1), the block acquires a factor pi^(3p-1) and disappears modulo (pi). This distinction matters: the residue here is pJ before that scaling.

## 3. Dwork integrality and the deletion control

Set g=f-f_(p+1)t^(p+1), W=exp(g). The proposition gives

    g(t^p)-p g(t) in p Z_p[[t]] mod t^(p^2).

The finite-degree Dieudonne-Dwork criterion gives W integral below degree p^2. For completeness, if n were the first nonintegral coefficient of W, the coefficient of degree n of W^p-W(t^p) would be p W_n plus a multiple of p from lower, integral coefficients (Frobenius). Since W^p/W(t^p) is the exponential of p g-g(t^p), its coefficients beyond the constant are in p Z_p in this truncation; the degree-n difference then also belongs to p Z_p, a contradiction.

At degree 4p, after separating f_(p+1), the contributions that can have a p denominator are f_(4p) and f_4^p/p!. Their residues after multiplying by p are respectively 1/12 and -1/12. They cancel. Removing f_(4p) by hand gives a coefficient of valuation -1 at degree 4p; after scaling its pi-valuation is 4p-(p^2-1)<0. The mixed kernel W(t+s)/(W(t)W(s)) reflects the same cancellation in the three mixed Frobenius monomials. Consequently the hidden logarithmic block is necessary in this particular normalization.

The finite ramified factorization is

    theta(pi z) = W(pi z) exp(f_(p+1) pi^(p+1) z^(p+1)) mod z^(p^2),

with an exact scalar f_(p+1), not merely its first residue. W(pi z) is integral through the specified truncation.

## 4. Sharp unscaled boundary

At degree p^2, the first nonintegral coefficient of L has p times its coefficient equal to -1 mod p (see PADIC_THETA.md, section 5). Inversion implies p[t^(p^2)]x=1 mod p. Consequently p[t^(p^2+1)]x^2=2 mod p. Thus in degree d=p^2+3 one has p f_d=1/3 mod p. There is no term of g(t^p) in that degree.

By the support in degrees divisible by four there are no intervening coefficients. Setting the coefficient g_d to zero extends the Dwork integrality argument through d; restoring it changes W_d by f_d, of valuation -1. Therefore the first nonintegral coefficient of W without scaling is exactly at p^2+3. This coefficient becomes integral after ramified scaling; it does not establish a boundary for W(pi z).

## 5. Reproduction, provenance and limits

The private original packages were reproduced byte for byte: six manifest entries, the 99-prime first-block test, and the 12-prime finite congruence check (8,052 coefficients), with exact exponential and deletion checks at p=7,11,19. A further exact rational Lagrange-inversion implementation is included here as [verify_theta_dwork.py](../verify_theta_dwork.py); it checks 132 congruences, three exact boundaries and three deletion controls. The original private ZIPs are not redistributed.

Run: python verify_theta_dwork.py (Python 3.8+, standard library; assertions enabled).

The integrality criterion is classical (Dieudonne-Dwork; see e.g. Beukers and Vlasenko, Dwork Crystals III, IMRN 2023, Lemma 7.10, https://academic.oup.com/imrn/article/2023/23/20433/7174376). Motivation: Rubinstein's outline, equation 6.19 and section 12, https://math.uwaterloo.ca/~mrubinst/alpoge_claude_grh/rh-outline.pdf. The comparison with that outline is a research direction, not an identification of the factor Xi in the general proof. This supplement neither proves RH nor supplies a complete coefficient normal form or an all-order ramified integrality theorem. It does not resolve the symmetric-reflection classification modulo p^2. The claims concern the specified fixed lemniscatic coordinate.
