# Prime classes of the local theta model — consolidated working extension

6 December 2026. Research direction: Sergi Garcia Mecinas; AI-assisted mathematical derivation and computational review. Baseline: [v0.1.6 and its all-order audit](https://github.com/sgarcia87/padic-theta-observability/tree/6f90a57bea0ab150390eac20dc275018e4d17269). This research supplement does not replace the versioned manuscript, claim a new DOI, or imply human/formal review.

## Common model

For even d>=4 and prime p>d, keep the same local logarithm F, D=p²−1, pi^D=−p, G=F composed with a strict integral coordinate phi. The correction polynomial P is over Q_p(pi), and the problem is integrality of exp(G(pi z)−P(z)). Let A be the integer in 1..d−1 satisfying Ap=−1 mod d, N=D+p, M=2D+p. Separate the unscaled exponential from the ramified correction problem. Degree and global support size are different optimization objectives.

| Prime class | Absolute minimum correction degree | Global minimum number of terms |
|---|---:|---:|
| p=1 mod d | No correction | 0 |
| p=−1 mod d | p+1 | 1 |
| d/2<A<d−1, p²≠−1 mod d | d | 1 |
| d/2<A<d−1, p²=−1 mod d, d<p<2d | 2dp | 4 |
| Same exceptional class, p>=2d | dp ceil(p/d) | >=4; >=5 outside the arithmetic subfamily below; exact general minimum open |
| A<d/2, p≠−1 mod d | Open | Open |

## Unscaled classification and nonexceptional invisible branch

The coefficient formula in the original model is F=sum C_(dk) x^(dk), C_(dk)=B_k/(dk), B_1=1/(d−1), B_(k+1)/B_k=(dk+d/2−1)/(dk+d−1). The first reduced defect pF(x)−F(x^p) occurs at Ap+1 if A<d/2 (visible in its derivative), and at dp if d/2<A<d−1 (invisible in its derivative). These are assertions in the initial integral window through dp. For A=d−1, equivalently p=1 mod d, complete residue blocks cancel in the valuation of B_k and each partial block has nonnegative balance. Extracting the factors divisible by p gives B_(pk)=B_k U_k where the unit product U_k is 1 modulo p^(1+v_p(k)): the remaining progressions traverse the same units in complete blocks. Consequently pF−F(x^p) belongs to p Z_p[[x]] and Dieudonne–Dwork proves exp(F) integral at every order. The nonzero defects in other classes exclude integrality. Strict integral substitutions have integral inverses, so the unscaled dichotomy is invariant under them.

For d/2<A<d−1 and p²≠−1 mod d, only p-divisible degrees survive in the reduced defect Delta=(pG−Q^p) through N, Q the degree-p truncation of G. The first coefficient in degree dp is nonzero. The square-prime valuation layer can first become negative only at degree >=3p²+1, so the entire scaled tail above N is healthy after accounting for the possible poles of C_n. Each active degree pk forces a distinct Artin–Hasse chain, and the lowest usable correction position is k (including the boundary k=p). Replacing G_k by an integral lift of pG_(pk) mod p for the active k and dividing out E_p(pi^k T_k z^k) leaves a log whose scaled coefficients have valuation >=p+1. Legendre's inequality gives integrality at every order. Thus the fixed-coordinate simultaneous minima are |supp Delta| and max(supp Delta)/p. Inverting the strict d-th root coordinate of the unit part of the Frobenius root of Delta concentrates the defect at dp. The absolute minima are (d,1).

The complete original proofs and programs for these two statements and for the exceptional degree formula are retained in the separately supplied consolidation ZIP; the summary above is not a substitute for their detailed valuation arguments. The first two reports cover 323 and 82 parameter pairs respectively; these are finite controls, not proofs.

## Exceptional invisible class and Pareto frontier

Here A=r=p mod d, d/2<r<d−1, p²=−1 mod d. Write e=d ceil(p/d). The first double pole in the critical window occurs at degree ep; its scaled valuation is negative and 2 mod p, whereas the lower chain contribution is 1 mod p. Hence a correction at ep itself is necessary in every coordinate. Normalizing the Frobenius root of the reduced double-pole profile concentrates it at e; the remaining first-layer obstructions admit Artin–Hasse repairs below ep. This yields the absolute degree minimum ep.

[Three-profile theorem and exact support criterion](../exceptional-support/NOTE.md): W,U,V are the finite Frobenius-root/ordinary profiles of the first-layer invisible defect, first-layer p-unit coefficients and second-layer poles, respectively. Their leading degrees are d,p²+1,e. The theorem gives the minimum support for each fixed coordinate as |supp W_phi|+|supp U_phi|+|supp V_phi|, and the exact minimum support among degree-optimal coordinates. No symmetry restriction is imposed in the lower bounds. The finite global searches include arbitrary strict mod-p jets. In particular (d,p)=(10,37),(26,73),(34,89) have global minimum 8,6,6 terms. For (10,47) the complete Pareto frontier is {(2350,10),(2820,9)}, verified by two search implementations and independent rational-convolution witnesses. Four terms cannot suffice throughout p>=2d.

[The four-term theorem](four_terms/NOTA.md) proves a global lower bound of four for the whole exceptional class, and simultaneous attainability in d<p<2d. The coordinate phi(x)=x+t x^(d+1), t=−1/(6d) mod p, gives correction support {d,p²+1,p²+1+d,2dp}. For (26,47) the original (3666,5) becomes (2444,4). The supplied checker reproduces 120 residue cases, 19 first-interval cases and two exact rational corrected-exponential expansions.

[New first-order support obstruction](new_bound/NOTE.md): in the later interval p>=2d, compare the three cancellation roots at relative order d. The global support is >=5 unless

    p = r + d(4d−5r−5)/4.

The proof is conditional on the three-profile theorem and does not determine the minimum in this remaining arithmetic subfamily. All 101 eligible pairs with p<=1000 in the later interval have distinct roots. (178,4217), r=123, is a genuine coincidence of two roots, not a witness of a four-term correction. Separate external review of this new lemma remains pending.

## Reproduction and audit status

The four-term note and checker retain their original file contents. The included `four_terms/resultados.json` is a fresh finite replay of the unchanged checker on 8 December 2026, not a byte-identity claim about an unavailable private archived output. Its local manifest covers the note, checker and replay output.

    (cd four_terms && sha256sum -c SHA256SUMS && python3 comprobar.py | diff -u resultados.json -)
    python3 new_bound/check.py
    cd ../exceptional-support
    python3 degree_support.py
    python3 witness_check.py
    g++ -O3 -std=c++17 independent.cpp -o independent
    python3 verify_independent.py

The complete local consolidation ZIP contains the four original AI-assisted notes, source checkers, frozen outputs and manifests, the previous support/Pareto archive, the first-order lemma and its exact checker. This public supplement preserves selected text and code and references the earlier public source; it does not redistribute the private source ZIPs. All four original manifests and the support/Pareto manifest were checked in consolidation. The latest original checker was rerun with byte-identical output; the first three retained replay outputs were matched to their frozen JSONs, not counted as new executions. The first-order lemma checker was executed afresh. Counts overlap and are not independent samples. Earlier timeouts (global search d=34,p=157; direct rational exponential expansion p=47) remain excluded. All-order claims rest on analytic chain and tail proofs, not finite regression. Remaining visible prime classes, general global support, literature priority and human/formal review are open. No general CM theta, RH or new license claim.
