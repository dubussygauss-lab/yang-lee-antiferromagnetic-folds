

Route 4 at width four, items 1 to 6
Prepared 2026-09-11 for C.-F. Kam. Target: G_a G_ww < 0 at every real collision of G(a, .) for a in (0,1), w < -2, cylinder C_N x P_4.
Tags: [F] verifiable from the computation or source named; [O] judgement. Provenance: computed (this session, double precision
unless marked exact, ranges stated), opened, recalled, stated (your brief). Conventions differ from yours in one sign: my rho =
log|lambda_c| - log|lambda_R|, so my J = - your J. The invariant that matters below, M = J/theta_w, has the same sign in both
conventions.
- Verification of the transfer matrix (your first constraint)
(L, N)a, zTr T^N (exact integers, T(s,s') = z^m(s) a^(A_col(s) +
agree(s,s')))
Brute-force sum over 2^(LN) configurationsEqual
## (2,4)2, -32020582620205826yes
## (2,6)2, -39075303483490753034834yes
## (3,4)2, -3387178800370387178800370yes
## (4,4)2, -374497458951199067449745895119906yes
## (3,6)2, -3240713932119506362240713932119506362yes
[F] computed, exact integer arithmetic (Python ints), five points including (4,4) with 65536 configurations and (3,6) with 262144. The double-precision
matrix used everywhere else is the same array with z^(m - L/2) in place of z^m, i.e. multiplied by the scalar z^(-L/2), which is exact for L = 4 and real
for real negative z. So G(a, w) = Tr T^N = sum of the sixteen eigenvalues to the power N, each with coefficient 1.
- The inequality without transcendental functions
1.1 Sector decomposition
ObjectResultStatus
Reflection of the column (s1
s2 s3 s4 -> s4 s3 s2 s1)
Commutes with T. Symmetric sector dimension 10, antisymmetric sector dimension 6. No
other symmetry: spin flip is broken by the field, and P_4 has no other automorphism.
[F] computed, exact block form
verified at three rational points
Factorisation of the
characteristic polynomial
over Q(a, z)
chi_T = P_10 (symmetric) x P_6 (antisymmetric). Each factor is irreducible: at (a, z) = (1/3,
-2), (2/5, -3/7), (7/11, -5/2) the specialised factors are irreducible over Q, and irreducibility at
a specialisation implies generic irreducibility. So the degrees are 10 and 6, not 8.
[F] computed (sympy 1.14,
exact)
Sector membership at T* =
## (0.488491064,
## -8.604654148)
lambda_R = 0.51630 and pair 2 (-0.32036 +/- 0.40489 i) are roots of P_10; pair 1 (-0.23889
+/- 0.45770 i) is a root of P_6; the sixth eigenvalue (0.41972, ratio 0.81294) is the real root of
P_6. Your triple point (residual 2.8e-13, ratio 0.81294) is reproduced.
[F] computed
1.2 Rational form of the collision quantities
For any eigenvalue lambda with P(a, z, lambda) = 0 (P the sector polynomial), lambda_a = -P_a/P_lambda and lambda_z =
-P_z/P_lambda, and w = z + 1/z gives d/dw = (z^2/(z^2 - 1)) d/dz. With l(lambda) = log lambda, the quantities entering the fold are b
= d/da log(lambda/lambda_R) and d = d/dw log(lambda/lambda_R), rational in (a, z, lambda, lambda_R); second derivatives are
rational likewise. Write zeta_k = 2 (lambda_k/lambda_R)^N for a pair (so |zeta_k| = 2 e^(N rho_k), arg zeta_k = N theta_k) and g =
G/lambda_R^N. Exact identities for a dominant group D consisting of lambda_R and pairs:
QuantityExact expression in the dominant group (tail of the other eigenvalues written r)Status
g1 + Re sum_k zeta_k + r[F] identity
g_wN Re sum_k d_k zeta_k + r_w[F]
g_aN Re sum_k b_k zeta_k + r_a[F]
g_wwN^2 Re sum_k d_k^2 zeta_k + N Re sum_k d_k,w zeta_k + r_ww[F]
One pair (R + pair): solve g
= g_w = 0 for zeta
zeta = -1 - i rho_w/theta_w, i.e. Re zeta = -1, Im zeta = -rho_w/theta_w (needs theta_w != 0)[F] elimination of N and the
phase, no transcendental
function left
One pair: g_a at the
collision
g_a = -N J/theta_w =: -N M, with J = rho_a theta_w - rho_w theta_a. Exact within the truncated
group, no N-correction.
## [F]
One pair: g_ww at the
collision
g_ww = N^2 (rho_w^2 + theta_w^2) - N (rho_ww - theta_ww rho_w/theta_w). Positive for N >
N_1 := |rho_ww - theta_ww rho_w/theta_w| / (rho_w^2 + theta_w^2).
## [F]
One pair: the target
G_a G_ww < 0 iff M = J/theta_w > 0 (for N > N_1 and after truncation). This is the sign
condition to certify on every R-type branch. In your L = 2 notation M = -2a/(1+a^2) (your sign)
was already the object. [recalled: your L2_fold_theorem]
[F] derivation; the sign of M
on the branches is in Section
## 2
Pair collapsing on an axis
(P-type endpoint, theta -> pi
or theta -> 0)
zeta = -1 - i rho_w/theta_w degenerates as theta_w -> 0 (the square-root branch of theta at the
collapse). The one-pair formula is not usable there; the collision sits at distance O(1/N^2) from
the branch point in w and needs the two-real-eigenvalue normal form, as your (1/sqrt 2, 1)
argument at L = 2 did. Not treated in this session.
## [O]
Two pairs (corner model)g = g_w = 0 is two real equations for (zeta_1, zeta_2) in R^4: an affine 2-plane. The target
Re(b_1 zeta_1 + b_2 zeta_2) x Re(d_1^2 zeta_1 + d_2^2 zeta_2) < 0 is a product of two affine
functions on that plane and therefore cannot hold on the whole plane. No N-free inequality
exists; see Section 4.
[F] algebra
- Dominance map for a in (0,1), w < -2
Scan: a from 0.02 to 0.98 step 0.02 (refined to 0.005 near corners), w = -2 - exp(u) with u from -4 to 9.2 (w from -2.018 to -9900) on
1400 points, endpoints refined by 60 bisections. A 'pair-dominant interval' is a w-interval where the eigenvalue of largest modulus is a

conjugate pair; these are the intervals that carry real w-zeros for large N. Endpoint types: R+ (pair equimodular with a positive real
eigenvalue), R- (with a negative real eigenvalue), P (the dominant pair itself collapses onto the negative axis, theta -> pi), P+
(collapses onto the positive axis, theta -> 0). 'gap' is the ratio of the next distinct modulus to the dominant one at the endpoint (the
truncation parameter t).
a rangePair-dominant intervals (w from ... to ...) and endpoint
types
Pair angle at the
near (small |w|)
endpoint
gap t at the near
endpoint
## Notes
0.02 to 0.04none inside the scan window (|w| <= 9900)[O] the zero region scales like w ~ -1/a^3
## (a = 0.06: -5104; 0.10: -1129; 0.20: -145);
it leaves the window, it does not disappear
0.06 to 0.10one: [R+, R+], e.g. a = 0.10: -1128.8 to -1147.01.850.98 to 0.99 (a
second pair; gap4
column)
narrow interval, second pair within 1 to 2
percent
0.12 to 0.38two: I1 = [R+, R+] (a = 0.30: -42.41 to -48.21), I2 = [R+,
P+] (a = 0.30: -179.1 to -718.8)
I1: 1.83 to 1.91; I2:
1.59 to 1.79
I1: 0.89 to 0.98; I2
left: 0.13 to 0.43
I2 is the 'far branch': good gap. I2 right
end is P+ (theta -> 0.001) with gap 0.41.
For a <= 0.14 the I2 right end is beyond
the window
0.39 to 0.395 (corner
## C1)
I1 right endpoint changes from R+ (pair 1, theta 1.76) to
a pair with theta 2.97 to 3.02, then P for a >= 0.40
0.40 to 0.485I1 = [R+ (pair 1), P], I2 = [R+, P+]; from a = 0.46 an extra
thin interval [P, R+] appears between them (a = 0.46:
-18.51 to -20.52)
I1: 1.92 to 2.04I1: 0.91 to 0.994near branch, pair 1; second pair closes in
toward T*
## 0.4885, -8.6047
## (corner T*)
triple point lambda_R = |pair 1| = |pair 2|; for a just below
a* the pair-1 and pair-2 boundaries are separate and
enclose a real-dominant island (a = 0.48: real dominant
on (-9.17, -8.37))
## 2.05 / 2.240.813 (sixth
eigenvalue)
corner, two pairs
0.49 to 0.605I1 = [R+ (pair 2), P] (a = 0.50: -6.41 to -12.51), I2 = [P,
P+] (a = 0.50: -14.40 to -86.5)
I1: 1.98 to 1.55I1: 0.965 to
## 0.9998
near branch, pair 2; gap -> 1 at the next
corner
0.605 to 0.610
## (corner T2)
I1 left endpoint switches from pair 2 (theta 1.55) to pair 3
(theta 2.53); triple point near (0.607, -3.45), gap 0.9998
at a = 0.605
0.61 to 0.625I1 = [R+ (pair 3), P]2.53 to 2.770.99pair 3 heads for the negative axis
0.63 (corner C3)I1 left endpoint is P at a = 0.630 (pair 3 collapses on the
axis exactly at the boundary, w = -2.522); for a >= 0.635
it is R- (pair 4, theta 0.77, against the negative real
eigenvalue born from pair 3); gap 0.9999 at a = 0.635
0.635 to 0.825I1 = [R-, P] (a = 0.70: -2.29 to -5.10), I2 = [P, P+] (a =
0.70: -5.41 to -18.9)
0.77 down to 0.240.97 down to 0.64near branch of type R-; gap improves with
a
0.83 to 0.98I1 reaches w = -2 (no near endpoint inside the window):
[edge, P]; I2 = [P, P+]
P endpoints: 0.65
to 0.72
all zeros for a -> 1 sit at w = -2 [recalled]
[F] computed for every row except the [O] marked cells. Corners on the near branch: C1 (0.39, -23.5), T* (0.48849, -8.6047), T2 (0.607, -3.45), C3
(0.630, -2.52), plus the point where the near endpoint reaches w = -2 (a between 0.825 and 0.83). The far branch I2 left endpoint is R+ with gap 0.13
to 0.49 for a in [0.16, 0.44] and P for a >= 0.50 (it becomes the right end of the P-P thin line). Every interval for a >= 0.40 has at least one P endpoint,
and I2 has a P+ endpoint everywhere: the collapse-type analysis that at L = 2 covered only a >= 1/sqrt 2 is needed on most of the map at L = 4.
- Truncation to the dominant group
With tail T = complement of the dominant group, |r_a|/N <= n_T C_1 t^N where C_1 bounds |b_k| over the tail and n_T = 13 for R +
one pair. The one-pair value |g_a|/N = |M| is decided by the dominant group once n_T C_1 t^N < |M|, i.e. N > N_0 := log(n_T
C_1/|M|)/log(1/t). The same for g_ww against N^2 (rho_w^2 + theta_w^2), which is weaker on every branch computed. Values along
the endpoints (C_1 from finite differences of the tail eigenvalues, h = 1e-4):
Branchaw0thetatheta_wJ (mine)M =
## J/theta_w
N_1t (gap)C_1N_0min |lambda_i -
lambda_j|/lambda_R
## (top 5)
near, pair 10.30-42.411.854+0.0155+0.0029+0.1900.20.90619.2730.094
## 0.34-28.741.875+0.0237+0.0057+0.2390.10.88616.3560.115
## 0.38-20.181.905+0.0353+0.0100+0.2820.10.90114.2620.62
## 0.42-14.531.946+0.0517+0.0167+0.3240.00.92812.6830.51
## 0.46-10.662.001+0.0752+0.0276+0.3670.00.96211.21540.34
near, pair 20.49-6.911.984-0.1309-0.1747+1.3344.80.9656.51160.25
## 0.52-5.641.913-0.1959-0.2911+1.4861.60.9715.91320.38
## 0.56-4.541.811-0.3805-0.6752+1.7741.20.9855.22430.54
## 0.60-3.641.599-0.6348-1.2697+2.0000.60.99854.522940.84
near, pair 30.615-3.212.586+0.4554+0.3219+0.7070.10.9926.45951.06
## 0.625-2.812.769+0.7086+0.6171+0.8710.10.98755.83550.73
near, R- (pair 4)0.68-2.350.732-1.842-4.708+2.55611.60.866n/cn/c0.15
## 0.72-2.240.674-2.408-4.524+1.8795.50.771n/cn/c0.26
## 0.80-2.070.442-4.745-6.086+1.2831.50.675n/cn/c0.39
far, R+0.16-1852.51.598+0.0004+0.0001+0.3190.40.1803340.31
## 0.24-407.21.636+0.0023+0.0011+0.4770.60.2762750.47
## 0.32-141.21.703+0.0089+0.0055+0.6150.90.3682860.61
## 0.44-41.51.936+0.0405+0.0307+0.7580.70.4901580.76
I1 right end, R+0.30-48.211.771+0.0131+0.0028+0.2170.70.964201920.036

Branchaw0thetatheta_wJ (mine)M =
## J/theta_w
N_1t (gap)C_1N_0
min |lambda_i -
lambda_j|/lambda_R
## (top 5)
## 0.36-28.891.763+0.0228+0.0030+0.1300.70.972162570.41
[F] computed (n/c: C_1 not computed on the R- branch because the tail bound was coded for a positive lambda_R). Three readings. (i) M > 0 at
every sampled endpoint of every R-type branch, including across the corners: J and theta_w change sign together at T* (pair 2 rotates the other
way), so the invariant is M, not J. This is the branch inequality of route 4 and it is numerically true everywhere it was evaluated. (ii) The far branch
has t <= 0.49 and N_0 <= 8: there the one-pair truncation is decided for N >= 8, and your exact certificates for N <= 10 [recalled] cover the rest. That
branch transfers. (iii) The near branch has t between 0.89 and 0.9998 and N_0 between 56 and 2294, diverging at T2 and large everywhere: the
second pair is never negligible for any N that an exact certificate can reach. On the near branch the dominant group is R + two pairs for all a in [0.36,
0.63], not only at the corners.
- The corner
4.1 Explicit form
At T* with x = N(a - a*), y = N(w - w*), the leading-order model is g = 1 + Re(zeta_1 + zeta_2), zeta_k = 2 exp(u_k + i phi_k), u_1 =
1.2699 x - 0.01985 y, u_2 = 1.0276 x + 0.00999 y, phi_1 = alpha_1 - 4.2943 x + 0.09812 y, phi_2 = alpha_2 + 9.3066 x - 0.20675 y,
with alpha_k = N theta_k* mod 2 pi (theta_1* = 2.0525, theta_2* = 2.2401). Collision: g = 0 and Re(d_1 zeta_1 + d_2 zeta_2) = 0 with
d_1 = -0.01985 + 0.09812 i, d_2 = 0.00999 - 0.20675 i. Target: L_1 L_2 < 0 with L_1 = Re(b_1 zeta_1 + b_2 zeta_2), b_1 = 1.2699 -
4.2943 i, b_2 = 1.0276 + 9.3066 i, and L_2 = Re(d_1^2 zeta_1 + d_2^2 zeta_2) (the N^2 term; the N term and the 0.813^N tail
dropped). [F] as a definition; the coefficients are the T* Jacobian rows computed last session.
TestResultStatus
Sign census of L_1 L_2 on the
collision plane, parametrised by (Re
zeta_1, Im zeta_1) in [-8, 8]^2,
641601 states
L_1 L_2 > 0 on 10026 states (1.6 percent): amplitudes e^u1 in [0.62, 4.21], e^u2 in
[0.15, 1.95]; 700 of them with both amplitudes <= 1. So the inequality fails on part of
the plane, adjacent to the set L_2 = 0.
[F] computed
Reachable collisions: random phase
offsets (alpha_1, alpha_2) uniform
on the torus, 4000 draws, collisions
solved in (x, y) with |x| <= 3, |y| <=
200: 15273 collisions
L_1 L_2 < 0 at all 15273.
[F] computed; [O] sampling by
fsolve is biased away from
near-singular collisions (small
## L_2)
Simultaneous g = g_w = g_a =
g_ww = 0 in (x, y, alpha_1, alpha_2)
one solution found (x = -0.643, y = -41.44, amplitudes 1.006 and 0.341); 688
collisions in its neighbourhood all have L_1 L_2 < 0.
[F] computed
Triple collisions g = g_w = g_ww = 0
(a one-parameter family in the
torus)
656 found; 205 with both amplitudes in [0.1, 2] and |L_1| > 0.1.[F] computed
Orientation of the two folds that
merge at a triple collision
Normal form g ~ w^3 + p w + q with (p, q) moving with alpha: folds at w = +/- sqrt(-p/3)
have g_ww = +/- 6 sqrt(-p/3) (opposite) and g_a ~ q_a (equal near the cusp, q_a =
L_1 != 0). So on the three-zero side of every generic triple collision one of the two
folds has L_1 L_2 > 0. I could not resolve this pair numerically (local continuation
returned single folds); the prediction stands on the normal form alone.
[O] normal-form argument,
generic; not exhibited
Full spectrum, no model: collisions
of G_N near T*, a in [0.44, 0.53], w
in [-12, -6], even N from 12 to 296,
25 random starts each: 297
collisions
G_a G_ww < 0 at all 297. Margins: |G_a|/N >= 0.276, |G_ww|/N^2 >= 0.0046 (G
normalised by the largest modulus to the N; the individual signs of G_a and G_ww flip
together in 19 cases, which is the normalisation, not the orientation).
[F] computed
Full spectrum: count of real w-zeros
of G_N(a, .) on w in [-2, -1002], a
from 0.30 to 0.98 step 0.01, N = 10,
20, 40, 80 (6000 log-spaced w
points, bisection refinement)
No increase of the count as a decreases at N = 10, 20, 40. At N = 80 eight apparent
increases on the coarse grid, all eight removed by a 60000-point grid (missed close
pairs near w = -2 where all 2N = 160 zeros are real for a >= 0.83). Count changes
come in steps of 2 or 4.
[F] computed; [O] a fine-grid
recheck was run only at the
flagged pairs
4.2 What the corner inequality is and what its margin is
There is no N-free inequality at the corner: with two free phases the collision states fill an affine plane on which the orientation
product is indefinite, and the states that violate it are a set of positive area adjacent to the triple-collision set L_2 = 0. The normal form
at a generic triple collision says the violating states are attained on one side of that set. The reachable states, for integer N, are the
plane points whose phase offsets (N theta_1*, N theta_2*) mod 2 pi fall in the right place; these offsets equidistribute if 1, theta_1*/pi,
theta_2*/pi are rationally independent (not checked; [O] expected), so at leading order the violating states are approached for a
positive density of even N. What this session can say is: (a) no violation in 297 full-spectrum collisions up to N = 296 and none in the
count test up to N = 80, so the density is small or the violating states sit where the leading-order model is invalid (amplitudes far from
1, i.e. |y| large, which is |w - w*| = O(1) rather than O(1/N)); (b) the margin near the corner is therefore not a function of the distance
to the corner; it is a function of the phase offsets, and it is zero on the triple set. [O] I expect route 4 to be false at rare N near T* while
B survives, because a wrong-orientation fold is a fold. Route 4 remains true as an inequality on every R-type branch away from the
corners (M > 0), which is the part that a proof of B actually needs.
## 5. Certification

ItemStatusReason
Interval Newton for the
eigenvalues of P_10 and P_6
not runNo enclosure code exists in this sandbox (filesystem reset; no network for Arb / python-flint). The relevant
number is the root separation: min over the top five of |lambda_i - lambda_j|/lambda_R is 0.09 to 0.84 along
the near branch, 0.31 to 0.76 on the far branch, 0.036 at the I1 right endpoint a = 0.30, 0.028 at a = 0.64 next
to C3. Krawczyk or complex Newton on the 2 x 2 real system contracts for boxes a few times smaller than the
separation, so boxes of order 1e-2 in (a, w) on the far branch and 1e-3 next to corners; the degree (10 versus
3) changes the evaluation cost, not the contraction, since only P, P_lambda and their a-, z-derivatives are
needed. [O]
Certifying M > 0 on the R-type
branches
not runThe far branch (a in [0.16, 0.44], t <= 0.49, N_0 <= 8) is the one place where the full L = 2 pipeline transfers:
enclose M, N_1 and the tail bound n_T C_1 t^N on boxes along the ρ = 0 curve; with your N <= 10 certificates
this would close the orientation on that branch for all N. The near branch needs the two-pair group retained (t
up to 0.9998), so the object to enclose is the two-pair system with N as a variable; no compact-box
formulation was found (Section 4). [O]
Statistics requested (boxes,
depth, narrowest box, failures,
wall time)
nonenothing certified
- What does not transfer
ItemTransfers?ReasonWidth-four only, or every L > 2?
- Rational formyesSector polynomials of degree 10 and 6, implicit differentiation,
phase elimination for one pair. [F]
every L: the reflection sector always exists,
degrees 2^(L-1) + 2^(L/2 - 1) and 2^(L-1) -
2^(L/2 - 1) for even L [O]
- Dominance mapyes, but it is a
different object
At L = 2 one curve with one distinguished point (a_pi = 1/sqrt 2)
[recalled]. At L = 4: five corners on the near branch, two
pair-dominant intervals with P and P+ endpoints for every a >=
0.40, and a region escaping to w -> -infinity as a -> 0. [F]
every L: triple equimodular points are
codimension 2 in (a, w), hence isolated
points that appear as soon as three or more
branches exist; 2^L eigenvalues guarantee
that [O]
- Truncation N_0only on the far
branch
t <= 0.49 there (N_0 <= 8, within your exact certificates). On the
near branch t is 0.89 to 0.9998 (N_0 = 56 to 2294) because a
second pair sits inside the band for all a in [0.36, 0.63]; no exact
certificate reaches N_0. [F]
every L >= 4 [O]: spectral density near the
leading modulus increases with L; the near
branch is the one that carries the small-|w|
folds
- Corner inequalitynoNo N-free form; the orientation product is indefinite on the collision
plane and the normal form at triple collisions produces
wrong-orientation folds on one side. Route 4 as stated is therefore
expected false at rare N near each corner (not exhibited; none
found to N = 296). B is not affected by orientation. [O]
every L >= 4, since it is a property of two
competing phases [O]
- Certificationnot attemptedsee Section 5the far-branch certification is feasible at
every L with a good gap; the near branch is
not [O]
Net position [O]. What survives of route 4 is exactly the part a proof of B needs and no more: on every R-type branch the fold is
decided by M = J/theta_w, M > 0 at every point sampled, and M is continuous in sign through the corners because J and theta_w flip
together. What fails is the promotion of that branch statement to a global orientation law: at a corner the two phases are free, and
orientation is a phase-dependent property. The consequence for B is that the corner still has to be handled as in your previous
assessment (a two-equation system in (a, w) after eliminating a real N, with N even as the one discrete excess), and that the near
branch at L = 4 is a two-pair problem for all N, not a one-pair problem with a tail. The far branch is the one place where the L = 2
pipeline (rational form, truncation at N_0 <= 8, enclosure of M) transfers without change; if you want a certified statement at width
four, that branch is where it can be obtained.
## 7. Provenance
ItemStatus
Transfer-matrix check (Section 0)computed, exact integers
Sector decomposition, factor degrees (1.1)computed, exact (sympy)
Rational form and one-pair elimination (1.2)derived here; no external source
Dominance map, corners, branch quantities (2, 3)computed, double precision, finite differences h = 1e-4; ranges as stated
Corner model tests, full-spectrum collision search, count test (4)computed, double precision; sampling by random starts (biased near singular
collisions); count test on a 6000-point grid with rechecks on 60000 points
Swallowtail normal form (4)standard singularity theory, no source opened; [O]
Your triple-point confirmation, your 29 folds, your exact certificates to N = 10,
your L = 2 quantities M, a_pi
stated in the brief or recalled; not recomputed
Hou, Jiang, Newman; Nishimori and Griffithsnot used in this report