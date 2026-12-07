# Second-order obstruction and the case (d,p)=(178,4217)

Working research, 6 December 2026. Research direction: Sergi Garcia Mecinas. General second-order argument supplied with AI assistance; independent residue checks and the large-case bounds by ChatGPT. Baseline: [three-profile theorem](https://github.com/sgarcia87/padic-theta-observability/blob/d821a731f362ccd3e3262218d974f0508e2a384e/research/exceptional-support/NOTE.md) and [first-order obstruction](https://github.com/sgarcia87/padic-theta-observability/blob/d821a731f362ccd3e3262218d974f0508e2a384e/research/prime-classes/new_bound/NOTE.md). All conclusions about polynomial correction support are conditional on those analytic chain and tail results. This is not human/formal peer review, nor a priority claim.

## 1. Closing the possible four-term exception

Let d be even, p>d prime, p²=-1 mod d, r=p mod d with d/2<r<d-1, and b=d-r. Retain the same ramification pi^(p²-1)=-p and arbitrary strict integral coordinates. The three profiles W,U,V have leading degrees d, a=p²+1, e=p+b respectively, with caps p,N=p²+p-1,2p. By the three-profile theorem their support sizes add to the exact minimum correction support at a fixed coordinate. Let H=phi(x)/x. The previous first-order argument shows that when p>=2d, the three relative-order-d cancellation roots are distinct except possibly when W and V share a root. That coincidence requires

    A=d²-5db+d+4b=0 mod p.

Assume a correction of at most four terms exists. There are three leading terms. Before relative order d, a first nonzero H coefficient would activate all three profiles, so none occurs. At order d one must use t=[x^d]H=-1/(2(b+d)) to cancel W and V, leaving U active. No further coefficient may survive. In particular V's leading derivative is nonzero, so triangular cancellation forces all intermediate H coefficients between orders d and 2d to vanish. U and V both have their relative order 2d within the critical caps: p>=2d+r>2d+b, and 2d<=p-2. W need not be in range there.

The coefficient recurrence B_(k+1)/B_k=(dk+d/2-1)/(dk+d-1), C_(dk)=B_k/(dk), gives the first two ratios in U as 1/[2(1+d)] and 3/[8(1+2d)] relative to its leading coefficient. Indeed the consecutive B ratios mod p are 1/2 and 3/4, using a=1 mod p. For V, each increment of its root degree by d adds p recurrence steps; in each complete block the unit factors cancel, while the factors divided by p have successive ratios 1/2 and 3/4 (their stripped denominator is d then 2d mod p, nonzero). Dividing by the new coefficient index gives b/[2(b+d)] and 3b/[8(b+2d)]. This follows from the same block extraction as the first-order argument, now applied twice. All denominators are units since p>=2d+r>2d+b.

Write s=[x^(2d)]H. After composition and division by each leading derivative, the relative-order-2d coefficients are

    U: s+t/2+3/[8(1+2d)]
    V: s+(b-1)t²/2+t/2+3/[8(b+2d)].

Here a=1 and e=b mod p; the binomial coefficient of the leading term supplies (b-1)t²/2 for V. Their equality after inserting t is equivalent to

    B=d²-4db-3b²+2d+b=0 mod p,

because the difference is (b-1)B/[8(b+d)²(b+2d)(1+2d)]. Subtracting A from B gives (b+1)(d-3b)=0 mod p. Since 3<=b<d/2 and p>2d, this forces d=3b as integers. But A then becomes b(7-6b), nonzero mod p (0<6b-7<2d<p). Contradiction. Consequently the global support is >=5 for the entire later exceptional interval p>=2d, even with no degree cap. In d<p<2d, the previous construction attains the exact minimum 4. No sufficiency of five is established.

`verify.py` recomputes the stripped numerator and denominator products separately and checks both new ratios and their first-order predecessors for all 101 eligible pairs with p<=1000, plus (178,4217). At that case b=55, the first-order cancellation roots (W,U,V) are (3484,1708,3484); with t=3484 the second-order roots are (3054,1877,2556). The finite checks support, but do not replace, the proof.

## 2. A stronger global lower bound for (178,4217)

At these parameters all three profiles are active throughout the first four relative multiples of d (orders through 712). Their distinct leading exponents modulo p are 178,1,55. The following argument rules out support <=8, i.e. at most five non-leading terms in total. It uses no symmetry hypothesis on the allowed coordinate.

For an order j, once all previous H coefficients are fixed, each of the three profile coefficients is affine in H_j, with nonzero slope. A cancellation root is the unique value making that profile coefficient zero. The immediate support cost is the number of roots different from the chosen value. A first nonsymmetric nonzero H_j (j not divisible by d), if it occurs within the prefix, has three zero-base affine forms, so costs three extra terms. A symmetric jet is compressed in x^d; the exact checker enumerates all p values whenever the remaining budget permits the cost of a nonroot (3), and otherwise enumerates every distinct cancellation root. The first two symmetric orders cost at least three extra terms: a nonroot at the first already costs three, and both root choices have two-order cost >=3. For budget five the numbers of symmetric prefixes at levels 0,1,2,3 are 1,4217,21076,14; every retained level-three prefix has cost five and needs at least two more terms at level four. Thus no symmetric prefix through 4d fits the budget.

To cover arbitrary nonsymmetric coordinates, let j be the first nonsymmetric nonzero index. If j>4d or there is none, the symmetric prefix exclusion applies. If d<j<=4d, the symmetric coefficients at d and 2d are unaffected by any nonsymmetric coefficient: if j<2d, a product contributing to a multiple of d needs at least two nonsymmetric factors and has degree >=2j>2d. These two symmetric levels cost at least three, and the first nonsymmetric index costs another three, exceeding five.

Suppose 0<j<d and put h=H_j !=0. The cost at j is three, leaving at most two. Up to the next nonlinear interaction, a coefficient at any index not generated by the already nonzero orders and d would activate all three profiles, so is forced to vanish. If 2j<d, at order 2j the three roots are -(E-1)h²/2, where E ranges over 178,1,55. They are distinct, hence cost at least two and exhaust the budget. At the next relevant order min(3j,d), an additional cost is unavoidable: if 3j<d the roots are

    -(E-1)h H_(2j) - (E-1)(E-2)h³/6.

This quadratic in E has nonzero quadratic coefficient, so cannot be equal at all three distinct E. If 2j<d<3j, all previously permitted nonzero orders are j and 2j, and the first original symmetric order d has its original unequal roots. The equality 3j=d is impossible because 3 does not divide 178. If d<2j<2d, the order d first costs at least one (the original roots apply because 2j>d), and at order 2j the same three distinct quadratic roots in h occur, costing at least two: d and j cannot combine at an order <=2j. This exceeds the remaining budget. In each interval, any intervening nonzero coefficient not generated by the stated orders would itself cost three, hence is excluded by the budget.

The only resonance not covered is 2j=d, j=89. The preceding argument forces all intermediate coefficients not multiples of j to vanish through 3j, as they would cost three. Enumerate h in F_p\{0} and H_(2j) among the distinct roots at 2j (a nonroot costs three). For every choice with cost at most two, the roots at 3j force a total cost at 2j and 3j greater than two. The checker exhausts 12,644 such choices, including the four choices with cost one. This completes the exclusion of every coordinate with <=8 active terms. Hence the global minimum is at least nine. This is a finite prefix proof, not an unrestricted exhaustive search of all jets.

## 3. Exact degree-conditioned support and a feasible smaller support

For d=178,p=4217 the degree minimum is ep=18,015,024, with e=4272. The relative-order caps in W,U,V are 4039,4215,4162. Under the degree bound the normalization of V fixes the jet through L=p-b-1=4161 by Theorem 2 of the baseline. Every symmetric index in W and U lies at or below L (22 and 23 multiples of d, respectively). Inverting V's triangular equations in the compressed variable x^d gives profile support counts (22,24,1), hence the exact degree-conditioned minimum 47. This is not merely the optimum among symmetric coordinates: Theorem 2 forces the prefix for all coordinates and its upper-bound construction applies. The checker computes these coefficients by direct modular polynomial multiplication.

A feasible coordinate using 46 monomials is phi(x)=x H(x^d), where the ascending coefficients of H are

    [1,3484,2556,2093,240,1742,364,2588,70,1119,1836,362,
     1494,2004,130,3574,3052,396,583,3759,67,2422,844,2330].

The three profiles have counts (14,18,14); the support construction in Theorem 1 uses the W indices, U indices and p times the V indices. The largest of these is 33,778,170. A seeded greedy search of 20,000 symmetric coordinates produced this witness; the search is a heuristic upper bound, not an optimality certificate. The independent multiplication checker confirms the explicit support, without calling the heuristic. Therefore

    9 <= global minimum support <= 46,
    minimum support at minimum degree = 47.

This establishes another strict incompatibility of the global degree and support objectives, but does not establish a Pareto frontier, the global support optimum, or a minimum degree for 46 terms. No direct rational expansion of the full corrected exponential for p=4217 was performed. All-order sufficiency relies on the earlier analytic theorem, not this finite computation.

## 4. Reproduction and audit

Run `python3 verify.py > replay.json` and compare against `results.json` (assertions enabled). To reproduce the heuristic witness, compile `g++ -O3 -std=c++17 search_upper.cpp -o search_upper` and run `./search_upper < upper_input.txt`. The recorded witness is independently checked even without a C++ compiler. The source profile data and the input to the heuristic are included. The earlier theorem proofs are preserved by versioned reference and included in the addendum. Audit requests: check the second stripped block ratio at the general parameters; check the arbitrary-jet prefix exclusion, especially the half-step and nonsymmetric interactions; independently reconstruct the 47 and 46 support counts; if possible improve either global bound without a symmetry assumption. No stable IA_m release, theta manuscript replacement, or Zenodo update is part of this addendum.
