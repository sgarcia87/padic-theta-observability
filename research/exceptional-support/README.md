# Exceptional invisible theta — support and Pareto frontier

Research supplement (2026-12-06), not yet merged into the v0.1.6 manuscript. [Mathematical note](NOTE.md): exact support at a fixed coordinate, exact support under the minimum-degree constraint, and the complete two-point Pareto frontier for d=10, p=47. The antecedents are the three privately supplied AI-assisted notes; the original packages are not redistributed here. Independent external review and bibliographic priority remain open.

## Reproduce

Python 3.10+ (standard library) and a C++17 compiler; assertions enabled. From this directory:

```sh
python3 degree_support.py
python3 global_search.py 10 47
python3 global_search.py 10 47 2000000 3289
python3 global_search.py 10 47 2000000 2819
python3 witness_check.py
g++ -O3 -std=c++17 independent.cpp -o independent
python3 verify_independent.py
```

The Python search exhausts the relevant jets or reports an incomplete search. The capped search uses a relaxed necessary constraint for lower bounds, not a certificate of a capped upper bound. The separate witness checker certifies the two attainable profiles. The all-order Artin–Hasse and tail argument is in NOTE.md.

Expected key results: 19 degree-conditioned cases; for d=10,p=47, 10 terms at degree 2350, and 9 terms at degree 2820; no support of size 8, and no support of size 9 below degree 2820. The independent C++ decision outcomes are false, false, true for the three supplied queries, respectively. Full frozen JSON records and the SHA-256 manifest are retained in the separately supplied reproducibility ZIP. No direct rational expansion of the p=47 exponential is claimed: that attempted run timed out. The current stable repository and its historical checksums are unchanged.
