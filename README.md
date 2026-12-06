# p-adic theta observability

**Working manuscript v0.1.6 — 6 December 2026**

Optimal polynomial corrections for the integrality of a specified ramified local theta exponential. Dedicated research repository directed by Sergi Garcia Mecinas, with AI-assisted mathematical derivation, computation and review.

**[Consolidated manuscript](docs/THETA_CONSOLIDATED.md)** · [Audit and reproduction status](docs/THETA_AUDIT.md)

## Main results

For even d>=4 and a prime p>d congruent to -1 modulo d, the manuscript studies a local logarithm F derived from a classical time integral L_d, the ramification pi^(p^2-1)=-p, and strict integral coordinate changes G=F composed with phi. The problem is to subtract a polynomial P so that exp(G(pi*z)-P(z)) has integral coefficients.

- A finite Frobenius defect determines the simultaneous minimum degree and support size. The degree has an exceptional contribution at 2p.
- The inverse of the classical time integral truncated below degree p^2 attains the absolute optimum (p+1, 1).
- Exact precision thresholds distinguish observation of a normalized logarithm from its differential, including the p^2 coefficient.
- All jointly optimal supports can be enumerated by independent choices along Artin–Hasse chains.
- The late failure of a correction at degree 2 is resolved either by correcting 2p in the fixed parameter or by an explicit coordinate repair.

Example: p=23,d=6. The original coordinate needs degree 504 and 51 monomials; the adapted coordinate needs degree 24 and one. For a profile with active indices 24,46,69,92,529,551, eight supports attain the simultaneous minima (551,6).

The statements concern this fixed model, ramification and class of coordinates. Higher d are formal models, not necessarily elliptic curves. The classical time integral belongs to Honda's hypergeometric formal-group theory; this work does not claim discovery of that integral.

## Research extension: additional prime classes (6 December 2026)

[Consolidated working supplement](https://github.com/sgarcia87/padic-theta-observability/blob/d821a731f362ccd3e3262218d974f0508e2a384e/research/prime-classes/CONSOLIDATION.md) in the research branch collects the unscaled integrality dichotomy (integral exactly for p=1 mod d), the one-term optimum in the nonexceptional invisible class, the exceptional minimum degree dp ceil(p/d), and Dot's four-term optimum for d<p<2d. The three-profile criterion gives exact support at fixed coordinates and at minimum degree; the (d,p)=(10,47) example separates the two optimization objectives, with Pareto pairs (2350,10) and (2820,9). A further first-order lemma excludes four terms for p>=2d outside an explicit arithmetic subfamily; that subfamily is not solved. Proofs, selected reproduction code and limitations are in the linked research supplement. The remaining visible classes and general global support problem are open. This is a working extension with external review and bibliographic priority pending; v0.1.6, its proofs and audit ledger are unchanged.

## Review status

The manuscript supplies all-order working proofs. Independent AI-assisted audits reproduced computations, reconstructed the base defect from the ODE and checked the Artin–Hasse device. Complete independent human/formal review, especially the infinite-tail inequalities and precision lifts, and bibliographic priority remain pending. No general CM normalization, intrinsic curve invariant or RH claim is made. The numerical verifiers are not a formal proof.

### All-order audit follow-up (6 December 2026)

[Analytic follow-up](docs/ALL_ORDER_AUDIT.md) checks the infinite-tail inequalities, exceptional chains, support choices and whole-series precision lifting. An additional independent regression checks 50,977 coefficient valuations across 61 admissible (p,d) pairs; the original coordinate, precision, support and repair verifiers were also rerun. The theorem statements are unchanged. This is AI-assisted review, not independent human/formal certification or a priority claim.

## Reproduction

Python 3.8+ standard library; assertions enabled.

    sha256sum -c SHA256SUMS
    python verify_padic.py
    python verify_theta_dwork.py
    python verify_optimal.py
    python verify_coordinates.py
    python verify_theta_precision.py
    python checks/theta_supports/verify_supports.py
    python checks/theta_supports/verify_repair.py
    python checks/all_order_audit/verify_bounds.py

The source notes and scripts are retained byte-for-byte from [elliptic-fourier-duality v0.1.6](https://github.com/sgarcia87/elliptic-fourier-duality/tree/95ceffd9d285579391e541f1b4b3bd7989c54477). References to DUALITY.md and PADIC_LIFTS.md in the historical notes refer to those companion notes in the original repository; small link stubs identify their stable location. See [migration provenance](PROVENANCE.md). No new DOI or Zenodo publication is asserted.

## Related research and rights

[IA_m](https://github.com/sgarcia87/IA_m) is the research hub. [elliptic-fourier-duality](https://github.com/sgarcia87/elliptic-fourier-duality) retains the original Fourier and p-adic reflection-lift studies. The mathematical statements here are not a claim of superiority of IA_m.

[Original rights notice](LICENSE.md): all rights reserved to the extent applicable. No general reuse license is granted. Cite the version and commit. Existing permissions and third-party rights are unchanged.
