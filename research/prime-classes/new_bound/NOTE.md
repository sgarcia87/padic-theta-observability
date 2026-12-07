# First-order obstruction to four terms in the later exceptional interval

Working lemma, 6 December 2026. Research direction: Sergi Garcia Mecinas; AI-assisted follow-up to the four-term theorem and the three-profile support criterion. External review pending.

Let d be even, p prime, p>=2d, r=p mod d with d/2<r<d-1 and p²=-1 mod d. Write e=d ceil(p/d). In the three-profile criterion, W,U,V have leading degrees d,p²+1,e. They each have a coefficient at relative order d within their respective truncations (p,p²+p-1,2p). All earlier relative coefficients vanish in the original coordinate by d-symmetry.

If a strict coordinate can attain support <=4, every relative coefficient of order 1 through d-1 must vanish modulo p: the first nonzero such coefficient would make all three profiles active at that order, giving six chains including their three leading chains. Thus at relative order d all three cancellation conditions depend only on t=[x^(d+1)]phi. The roots are

    t_W = -(2d²+5dr-d-4r)/(4d(d+r)(2d-1)),
    t_U = -1/(2(d+1)),
    t_V = -1/(2(2d-r)),

in F_p. For W, the block extraction in B_(kp) gives

    B_p = (r-d/2)/(r(d/2-1)),
    B_(2p) = B_p (r+d/2)/(r+d)

mod p, since r+d<p. W_d=B_p/d-C_d and W_(2d)=B_(2p)/(2d)-C_(2d), where C_d=1/(d(d-1)) and C_(2d)=(3d/2-1)/(2d(d-1)(2d-1)). The cancellation root -W_(2d)/(d W_d) simplifies to t_W. The U,V roots are the earlier first-order ratios; e=d-r mod p.

The roots t_U,t_V differ: e=d-r is not 1. All denominators are nonzero as p>=2d+r>5d/2. For t_W=t_U one would need p|A, A=-2d²+dr+d+4r. Indeed their difference has numerator -(d-1)A after putting over a common denominator. If A=mp, reducing modulo d gives m=4 mod d. But -3d²/2+3d<A<-d²+5d<0, and 4-d<m<0 for d>=10. No such integer m exists. (The exceptional class cannot occur for d=4,6,8.) Thus these two roots always differ.

For t_W=t_V one would need p|B, B=-4d²+5dr+5d-4r (their difference has numerator -r B over a unit denominator). If B=mp then m=-4 mod d. The bounds -3d²/2+3d<B<d²+d and p>5d/2 imply -d-4<m<d-4. The only possible multiple in this congruence class is m=-4. Conversely B=-4p gives the equality. Hence the roots are pairwise distinct except possibly for

    p = r + d(4d-5r-5)/4.

When distinct, at least two of the three coefficients at relative order d survive under every coordinate with the earlier zero jet. If the earlier jet is nonzero, the first such coefficient already costs three additional chains. By the three-profile chain criterion the global support is therefore at least five, with no restriction on correction degree. In the exceptional arithmetic subfamily this first-order test establishes only the previous lower bound four. It does NOT prove that four can be attained there.

`check.py` compares all three expressions to the original coefficient recurrence for all 101 eligible pairs with p<=1000 and p>=2d. Every case has three distinct roots. The prime example (d,p)=(178,4217), r=123, is a genuine collision of the first-order roots (3484,1708,3484), so the remaining subfamily is nonempty; it is not a four-term correction witness. This lemma is not a general support classification, nor a priority claim. All computations use exact modular integers or rational numbers.
