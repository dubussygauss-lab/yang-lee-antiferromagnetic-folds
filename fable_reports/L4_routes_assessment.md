## Assessment of three routes to Conjecture B for the cylinder at width four and beyond

Prepared 2026-09-11 for C.-F. Kam. Setting, conjecture and the settled L = 2 case as in the brief; L = 2 is not touched here. Tags. [F] objective fact (verifiable from a source opened this session or from the computation described); [O] judgement. Provenance. computed = run in this session (range stated); opened = source read this session; recalled = from memory or from your brief, not opened; stated = your brief. Numerics are double precision, no enclosures. All eigenvalue computations use my own reconstruction of the transfer matrix (Section 1.1), matched to a brute-force enumeration at one point, not to your code.

## 0. Summary

| Route | Verdict | Basis |
| --- | --- | --- |
| 1. Three-modulus local | Failure is not excluded and cannot be excluded by counting. The 'sign change of J' is a change | computed, Sections 1.2 |
| model at L = 4 | of branch at a triple point (positive real eigenvalue and two conjugate pairs equimodular), not a | to 1.5; derivation [F], |
|   | zero of J on a smooth branch. The correct local model has two free phases, so no open | model validity [O] |
|   | condition of the J-not-zero type exists. The degeneracy system is two equations in (a, w) after |   |
|   | N is eliminated, codimension zero, overdetermined by exactly one discrete condition (N an |   |
|   | even integer), the same excess L = 2 would have had if J had vanished. In a sample of 44 |   |
|   | model collisions near the triple point every collision is a fold with an O(1) margin. |   |
| 2. Hou, Jiang, Newman | Negative as a proof route. Simplicity of all zeros for every value of the parameter is an input | opened (arXiv PDF v1), |
| (arXiv:2208.00917) | (their Proposition 1, taken from Nishimori and Griffiths), not an output; it is the content of B | Section 2; [F] |
|   | itself. Their parameter is one edge weight, on which Z is affine; on a uniform coupling a the |   |
|   | partition function is a polynomial of degree |E| and Lemmas 3 and 4 have no analogue. Reality |   |
|   | of all zeros (Lee-Yang) is used in every sign argument. Also: 'monotone and non-crossing' does |   |
|   | not imply 'fold'; a cusp is monotone and non-crossing. |   |
| 3. Positivity of repeated | The observation holds on every 2-connected graph with 4 or 6 vertices (3 repeated factors, all | computed (118 |
| factors | coefficients positive) but it is not specific to 2-connectivity: the two cut-vertex graphs on 6 | connected graphs on 4 |
|   | vertices that have a repeated factor also have all-positive repeated factors. The claimed | and 6 vertices, 10 |
|   | dichotomy fails at |V| = 6 under my definitions. No source of the positivity identified. | named graphs on 8), |
|   |   | Section 3; [F] |
| 4. (new) Uniform fold | Prove G_a G_ww < 0 at every real collision, equivalently the count of real w-zeros never | Section 4; [O] |
| orientation | increases as a decreases. Stronger than B, but it is an open inequality, the only kind of |   |
|   | statement your L = 2 method proves, and it removes the arithmetic coincidence from the corner |   |
|   | problem. Supported by all 62 model collisions computed here and by your 29 exact folds. |   |

## 1. Route 1: the three-modulus local model at L = 4

## 1.1 Definitions used

| Item | Definition | Status |
| --- | --- | --- |
| Transfer matrix | States s in {+1,-1}^L (one column, path P_L, free ends). T(s,s') = z^(m(s) - L/2) | [F] Tr T^N matched brute force at |
|   | a^(A_col(s)) a^(agree(s,s')), A_col = agreeing column edges, agree = number of rows | (L,N,a,z) = (2,4,0.37,-1.7) to 1e-15; for L |
|   | where s and s' agree. G(a,w) = Tr T^N exactly, so every eigenvalue enters with coefficient | = 4 the exponent m - 2 is an integer so T |
|   | 1. | is real for real negative z. |
| Real w-zeros | w = z + 1/z real with w < -2 corresponds to real z in (-1,0); this is the only region examined | [F] range restriction; [O] that nothing |
|   | (all 29 of your exact folds have w0 < -2). |w| < 2 (unit circle z) not examined. | relevant lies in |w| < 2 |
| Labels | lambda_R = real eigenvalue of largest modulus (sign recorded); lambda_c = non-real | [F] |
|   | eigenvalue of largest modulus with Im > 0; rho = log|lambda_c| - log|lambda_R| (note: |   |
|   | opposite sign to your rho, so my J = - your J); theta = arg lambda_c; J = rho_a theta_w - |   |
|   | rho_w theta_a by central differences (h = 1e-4 and 2e-5 agree to 4 digits away from |   |
|   | corners). |   |
| Local model | G / lambda_R^N = 1 + 2 e^(N rho) cos(N theta) + [third term] + | [F] as an identity with the tail written out; |
|   | O((|lambda_4|/|lambda_R|)^N). Third term: e^(N sigma) if the third modulus is a real | [O] as an approximation |
|   | eigenvalue; 2 e^(N sigma) cos(N psi) if it is a second pair. |   |

## 1.2 Where the two-eigenvalue model breaks

Scanning a in [0.30, 0.95] and log(|w|-2) in [-3, 5], the region of the real (a, w) plane where a conjugate pair dominates (dense real zeros for large N) is bounded by a piecewise smooth equimodular curve. On each smooth piece the labelled pair is a fixed eigenvalue branch and J keeps one sign; the pieces meet at corners where three moduli coincide. Rows below are on the piece nearest to w = -2 (the one your folds sit on).

| a | w0 on |lambda_c| = | lambda_R | lambda_c | theta | |lambda_3|/|lambda_R | J (my sign) |
| --- | --- | --- | --- | --- | --- | --- |
|   | |lambda_R| |   |   |   | | (type) |   |
| 0.30 | -42.412 | +0.6294 | -0.1757+0.6043i | 1.854 | 0.906 (real) | +0.00295 |
| 0.36 | -23.995 | +0.6144 | -0.1922+0.5836i | 1.889 | 0.887 (pair) | +0.00756 |
| 0.40 | -17.080 | +0.5929 | -0.2051+0.5563i | 1.924 | 0.914 (pair) | +0.01296 |
| 0.44 | -12.423 | +0.5629 | -0.2196+0.5183i | 1.972 | 0.943 (pair) | +0.02153 |
| 0.46 | -10.657 | +0.5449 | -0.2273+0.4952i | 2.001 | 0.962 (pair) | +0.02761 |


| a | w0 on |lambda_c| = | lambda_R | lambda_c | theta | |lambda_3|/|lambda_R | J (my sign) |
| --- | --- | --- | --- | --- | --- | --- |
|   | |lambda_R| |   |   |   | | (type) |   |
| 0.48 | -9.167 | +0.5252 | -0.2354+0.4695i | 2.036 | 0.987 (pair) | +0.03540 |
| 0.485 | -8.831 |   |   |   | 0.9943 (pair) | +0.03768 |
| 0.488491 -8.604654 (triple point |   | +0.51630 | pair 1: -0.23889+0.45770i; pair | 2.052 / | 1.0000 (pair 2 | J(pair 1) = +0.03937; J(pair 2) = |
|   | T*) |   | 2: -0.32036+0.40489i | 2.240 | equimodular); next | -0.30539 |
|   |   |   |   |   | 0.813 |   |
| 0.49 | -6.909 | +0.5218 | (pair 2 now labelled) | 2.24 | 0.965 (pair) | -0.1747 |
| 0.50 | -6.411 | +0.4905 | -0.1850+0.4543i | 1.958 | 0.966 (pair) | -0.2016 |
| 0.54 | -5.038 | +0.4479 | -0.1311+0.4282i | 1.868 | 0.978 (pair) | -0.4442 |
| 0.58 | -4.087 | +0.4018 | -0.0639+0.3967i | 1.731 | 0.992 (pair) | -0.9602 |
| 0.60 | -3.641 | +0.3767 | -0.0107+0.3765i | 1.599 | 0.9985 (pair) | -1.2697 |
| 0.62 | -3.027 | +0.3480 | -0.3076+0.1626i | 2.655 | 0.989 (pair) | +0.4068 (a third pair: another corner |
|   |   |   |   |   |   | between 0.60 and 0.62, not located) |
| 0.66 to | -2.41 to -2.07 | negative | 0.231+0.216i to 0.179+0.085i | 0.75 to | 0.92 to 0.67 | -5.7 to -6.1 (pair against a negative |
| 0.80 |   | (-0.317 to |   | 0.44 |   | real eigenvalue) |
|   |   | -0.198) |   |   |   |   |

[F] computed. Reading: J does not vanish on the branch of pair 1 (positive from a = 0.30 to the corner) nor on the branch of pair 2 (negative from the corner to at least a = 0.60). What you saw as a sign change is the corner T* = (0.488491, -8.604654), where lambda_R, |pair 1| and |pair 2| coincide to 1e-15 and the next modulus is 0.813 lambda_R. At T* the 2 x 4 Jacobian of (rho_1, theta_1, rho_2, theta_2) with respect to (a, w) has rank 2 (singular values 10.38 and 0.034; the small one reflects the w scale, the rows are not parallel), and all six 2 x 2 minors are nonzero: J[rho1,theta1] = +0.0394, J[rho2,theta2] = -0.3054, J[rho1,rho2] = +0.0331, J[theta1,theta2] = -0.0253, J[rho1,theta2] = -0.0778, J[theta1,rho2] = -0.1437. So 'two Jacobians vanishing simultaneously' does not happen there; that condition (rank drop) is also not the degeneracy condition, see 1.3. [O] The far branch at |w| > 30 (a <= 0.46, J > 0, third modulus a real eigenvalue at 0.89 to 0.96) and the a >= 0.64 branch were not examined for corners.

## 1.3 Codimension of the degeneracy

Write u = N rho, v = N theta (and t = N sigma, v' = N psi for the third modulus) and Phi(a,w) = N(rho, theta, ...) . The model is g = g~(Phi(a,w)) with g~ = 1 + 2 e^u cos v + [third]. A real collision at fixed a is g = g_w = 0. It fails to be a fold if g_a = 0 (a singular point of the zero curve: node or cusp; disc_w of order 2 or 3) or if g_ww = 0 (three zeros meet; order 2). Since grad g = (d Phi)^T n with n = grad g~, the node/cusp condition grad g = 0 says n is orthogonal to the image of d Phi, i.e. the image plane is tangent to the hypersurface {g~ = 0}. This is a tangency condition, not a rank condition on d Phi. [F] by the chain rule.

| Model | n = grad g~ | Conditions at leading order | Unknow | After eliminating N | Open obstruction available? |
| --- | --- | --- | --- | --- | --- |
|   |   |   | ns | (real) |   |
| R + pair (L = 2 | (2e^u cos v, -2e^u sin | n in ker (dPhi)^T and g~ = 0. If J != 0 then ker | a, w, N J = 0 and one more |   | Yes: J != 0 on the whole branch (what |
| situation) | v) | is {0}, impossible since e^u > 0. If J = 0: ker is |   | equation: isolated | closed L = 2) |
|   |   | a line, n fixed, then N rho = u and N theta = v |   | points |   |
|   |   | (mod 2 pi): 2 equations, 1 unknown N. |   |   |   |
| R + pair + real third (2e^u cos v, -2e^u sin |   | n parallel to Phi_a x Phi_w = (J[theta,sigma], | a, w, N | Two equations: | Partly: necessary sign condition |
|   | v, e^t) | -J[rho,sigma], J[rho,theta]) with factor kappa; |   | isolated points | J[rho,theta] (J[theta,sigma] + |
|   |   | e^t = kappa J[rho,theta] > 0 and g~ = 0 give |   |   | J[rho,theta]) < 0, and if the third |
|   |   | kappa = -1/(J[theta,sigma] + J[rho,theta]). |   |   | eigenvalue is subdominant (sigma < |
|   |   | Then N from three moduli/phase equations. |   |   | 0) also J[theta,sigma]/J[rho,theta] < -2. |
|   |   |   |   |   | In particular no degeneracy exactly |
|   |   |   |   |   | where J[rho,theta] = 0. [F] derived |
|   |   |   |   |   | here; not evaluated on the far branch. |
| R + pair + pair (the | (2e^u cos v, -2e^u sin | n in the 2-dimensional orthogonal complement | a, w, N, | Two equations: | No sign condition survives: cos and |
| corner T*) | v, 2e^t cos v', -2e^t sin | W of the image plane, and 1 + n_1 + n_3 = 0: a | s | isolated points | sin of a free phase take every sign. |
|   | v') | line of admissible n. Both phases are free, so |   |   | The only remaining constraint is that N |
|   |   | every n on that line with (n1,n2) != 0 != (n3,n4) |   |   | be an even integer >= N_0 (one |
|   |   | is realised; magnitudes give u, t and phases |   |   | discrete condition). |
|   |   | give v, v'. Then (u, v, t, v') = N(rho, theta, |   |   |   |
|   |   | sigma, psi): 4 equations, unknowns N and the |   |   |   |
|   |   | line parameter. |   |   |   |
| Triple mode (g = |   | g~ = 0, n . d = 0, d^T H d = 0 with d = Phi_w | a, w, N | Two equations: | R + pair: impossible at leading order |
| g_w = g_ww = 0), |   | and H the Hessian of g~ |   | isolated points | (forces cos v = 0, contradicting g~ = |
| any model |   |   |   |   | 0). Two-pair model: no obstruction |
|   |   |   |   |   | found. |

Answer to the question as posed: the degeneracy condition at the corner is two equations in the two unknowns (a, w) once N is treated as real, so it is codimension zero and a failure is possible in principle. The excess is exactly one discrete condition (N even, N >= N_0); it is the same excess that L = 2 would have had if J had vanished, and it cannot be 'used' except by computing the finitely many model solutions and checking their N*. [F] for the count; [O] that the leading-order model is faithful within O((0.813)^N).

## 1.4 Model collisions near the corner

Pairs labelled by nearest eigenvalue to their values at T*. For each real N the system g = g_w = 0 was solved in (a, w) from random starts, and g_a and g_ww were evaluated at every solution. Numerical derivatives of (rho_1, theta_1, rho_2, theta_2) by central differences, h = 2e-6.

| Box in (a, w) | N grid | Starts per | Collisions | N with | g_a / N | g_ww / N^2 | Degenerate (g_a = 0 |
| --- | --- | --- | --- | --- | --- | --- | --- |
|   |   | N | found | collisions |   |   | or g_ww = 0)? |
| [0.478, 0.498] x [-9.6, -7.8] | 6 to 60 step | 40 | 18 | 15 to 57 | all negative; |.| in [1.85, 2.72] | all positive; in [0.044, | none |
|   | 1 |   |   |   | (min, median) | 0.068] |   |


| Box in (a, w) | N grid | Starts per | Collisions | N with | g_a / N | g_ww / N^2 | Degenerate (g_a = 0 |
| --- | --- | --- | --- | --- | --- | --- | --- |
|   |   | N | found | collisions |   |   | or g_ww = 0)? |
| [0.462, 0.510] x [-10.6, -7.0] 6 to 60 step |   | 40 | 44 | 11 to 58 | all negative; |.| in [0.96, 2.02] all positive; in |   | none |
|   | 1 |   |   |   |   | [0.0124, 0.0238] |   |

[F] computed. [O] Coverage is partial (random starts; for most N the box contains at most one or two collisions, and the pair labelling failed at the corner (a, w) = (0.51, -10.6), so a few points near that corner may carry the wrong pair). The smallest |g_a|/N occur where both e^(N rho_i) are 0.2 to 0.3, i.e. the reduction is the natural scaling with the amplitudes, not an approach to zero. Signs: g_a < 0 and g_ww > 0 at every collision means the real zeros exist for a > a_0 and vanish as a decreases, which is your observed count monotonicity at leading order.

## 1.5 Verdict on route 1

[O] The corner is the right place to look, and the answer is: the model neither forbids nor produces a failure. It produces, for each even N, a finite list of collisions all of which are folds with margin of order one in the sample computed. A counterexample search based on this model would solve the two-equation system for real N*, list the solutions with N* within, say, 0.05 of an even integer, and test the exact G for that N by resultant. The same list, if empty for N* up to some bound and combined with an asymptotic argument for larger N, is the shape of a proof of B at L = 4 near this corner; but it is a proof by exhaustion of an arithmetic coincidence, not a sign argument.

## 2. Route 2: Hou, Jiang and Newman, arXiv:2208.00917

Source opened this session: arXiv PDF, v1 of 1 Aug 2022 (16 pages); the ADS record gives J. Stat. Phys., March 2023, doi 10.1007/s10955-023-03066-x (record seen, journal version not opened). Their model: fixed ferromagnetic couplings J on a finite graph with G_{>0} connected, one edge weight t >= 0 varied, field written as ix so that Lee-Yang puts every zero on the real x line, y_k = sin^2 x_k. Theorem 1: each zero is constant, strictly decreasing or strictly increasing in t (this part they attribute to Nishimori and Griffiths, J. Math. Phys. 24 (1983) 2637, Theorem 4.8; not opened), and trajectories of distinct zeros are disjoint as sets. Theorem 2 is the Curie-Weiss all-edges case, proved by a cooperative ODE system; the all-edges statement for a general

connected graph is stated as an open conjecture of Nishimori and Griffiths (their Remark 4).

| Ingredient (their | What it says | Where positivity or Lee-Yang enters | Survives for a in (0,1) on a uniform coupling? |
| --- | --- | --- | --- |
| numbering) |   |   |   |
| Lemma 1 (factorisation) | Z_t(x) = Z_t(0) prod (sin^2 x_j - sin^2 | Hadamard is general, but the real ordered | Algebraically yes, with complex w_j; the |
|   | x)/sin^2 x_j | zeros x_j are Lee-Yang. In your variables it is | ordering used later does not. |
|   |   | just the factorisation of G(a, .) in w, with y = |   |
|   |   | sin^2 x = (2 - w)/4. |   |
| Proposition 1 (all zeros | From Nishimori and Griffiths, needs | This is the statement that no two zeros ever | No. It is an input to the ODE (implicit function |
| simple for every t) | ferromagnetic J and G_{>0} | meet. For a in (0,1) real zeros do meet (your | theorem), not a consequence. |
|   | connected | 29 folds), so it is false there, and B is |   |
|   |   | precisely about how they meet. |   |
| Lemma 3 (relation | Z_{t-delta} = -sinh(delta) dZ_t/dt + | None. It holds because Z is A e^t + B e^{-t} in | Only for one edge weight. For uniform a, Z is a |
| between Z at t and t - | cosh(delta) Z_t, any J | one edge weight. | polynomial of degree |E| in a and no two-term |
| delta) |   |   | identity exists. The correct uniform analogue is |
|   |   |   | F_a = sum_e F_{Gamma - e}/(1 - a) at a zero |
|   |   |   | (your accepted edge decomposition). |
| Lemma 4 (zeros of Z_s at | prod (y_j(0) - y_k(t))/y_j(0) = -K prod | K > 0 uses Z_s(0), Z_0(0) > 0 (true for any | The sign bookkeeping fails: most w-zeros are |
| zeros of Z_t) | (y_j(s) - y_k(t))/y_j(s), K > 0 | real J) and sinh; the sign bookkeeping uses | non-real for a in (0,1), so the sign of |
|   |   | real ordered y_j. | G_{Gamma - e}(a, w_k) at a real zero w_k is |
|   |   |   | not fixed by a count. |
| Lemma 5 (ODE for y_k) | y_k' = -(1/sinh t) y_k / ( sinh t + cosh | Derivation: Lemma 1 + Lemma 3 + | Derivation needs simplicity; the sign needs |
|   | t) prod (y_j(0) - y_k)/y_j(0) prod_{j != | Proposition 1. Sign: || <= 1 (any real J) and | reality. Neither survives. |
|   | k} y_j/(y_j - y_k) | the ordering of real y's. |   |
| Proposition 2 and proof of | Interlacing y_k(s) in (y_{k-1}(0), | Entirely sign-based on real ordered zeros | No. |
| Theorem 1 | y_{k+1}(0)) by sign contradictions |   |   |
| Section 3 (Theorem 2) | Backward heat equation, | Laguerre-Polya class is the class of | No. |
|   | Laguerre-Polya class, cooperative | real-rooted limits |   |
|   | system |   |   |

[F] every row is from the opened text. Your second-hand description is right that Lemma 3 is positivity-free and that positivity fixes the sign of the right-hand side of the ODE; it omits that simplicity of the zeros (Proposition 1) is assumed for every t and is what makes the ODE exist, and that the parameter is a single edge weight.

Equivalence claim in the brief. 'Monotone motion together with non-crossing is equivalent to every collision being a fold' is not correct as stated. Local normal forms of a real collision at (a_0, w_0):

| Normal form | Real zeros for a near a_0 Monotone? |   | Trajectories | Order of | Fold? |
| --- | --- | --- | --- | --- | --- |
|   |   |   | cross? | disc_w at a_0 |   |
| (w - w_0)^2 = c (a - a_0), c != 0 (fold) | two on one side, none on | yes, speed ~ |a - | no | 1 | yes |
|   | the other | a_0|^{-1/2} |   |   |   |
| (w - w_0)^2 = c (a - a_0)^3 (cusp: G_a = 0, | two on one side, none on | yes, speed ~ |a - | no | 3 | no |
| G_ww != 0) | the other | a_0|^{1/2} (zero |   |   |   |
|   |   | speed at collision) |   |   |   |
| (w - w_0)^2 = c (a - a_0)^2 (node) | two on both sides | yes | yes | 2 | no |
| (w - w_0)^3 + p (a - a_0)(w - w_0) + q (a - a_0) | three on one side, one on | not for the middle zero the third passes |   | 2 | no |
| = 0 (three meet) | the other |   | through the pair |   |   |

[F] by direct expansion (the cusp row: two real branches w_0 +/- sqrt(c)(a - a_0)^{3/2}, monotone, disjoint, and (w_1 - w_2)^2 = 4c(a - a_0)^3). So what monotone-plus-non-crossing buys is the exclusion of nodes and triple meetings; a cusp, which is exactly the G_a = 0 failure of 1.3, survives. The correct equivalence is: every collision is a fold if and only if at every real collision G_a != 0 and G_ww != 0; and the extra sign, G_a G_ww < 0, is what makes the count monotone in the observed direction. This is route 4.


[O] Verdict: nothing in the paper transfers to the antiferromagnetic uniform-coupling problem beyond the trivial identity that Z_t is A e^t + B e^{-t} in one edge weight, which you already use in the form F_a = sum_e F_{Gamma - e}/(1 - a). The count monotonicity you observe is, at leading order, the sign statement g_a < 0, g_ww > 0 of Section 1.4; upgrading it to monotonicity of each zero would require the interlacing bookkeeping, which has no meaning when most zeros are complex.

## 3. Route 3: positivity of repeated factors

Definitions: |V| even, F(a, z) = sum_sigma a^{A(sigma)} z^{m(sigma)}, G(a, w) = z^{-|V|/2} F written in w by z^j + z^{-j} = P_j(w) (P_1 = w, P_{j+1} = w P_j - P_{j-1}), disc_w G by sympy, factored over Q; 'repeated' means multiplicity >= 2 of an irreducible factor other than a, a - 1, a + 1. Survey: every connected graph on 4 and 6 vertices (networkx atlas), plus ten named graphs on 8 vertices. Runtime 2.4 s plus 0.1 s.

| Class | Graphs | With a repeated | Repeated factors found | All coefficients | Roots in (0,1) / |
| --- | --- | --- | --- | --- | --- |
|   |   | nontrivial factor |   | of one sign? | positive roots |
| 2-connected, |V| = 4 or | 59 | 3 (all with |V| = | 3a^2 + 3a + 4 (mult. 2; theta graph with paths 1, | yes, yes, yes | 0 / 0 in all three |
| 6 |   | 6) | 2, 4, |Aut| = 2); 3a^3 + 3a^2 + 6a + 2 (mult. 2; 8 |   |   |
|   |   |   | edges, degrees 2,2,2,3,3,4, |Aut| = 2); a^2 + 2 |   |   |
|   |   |   | (mult. 2; 3-sun, degrees 2,2,2,4,4,4, |Aut| = 6) |   |   |
| with a cut vertex, |V| = | 59 | 2 (both |V| = 6) | 3a + 1 (mult. 3; the tree with degrees | yes, yes | 0 / 0 in both |
| 4 or 6 |   |   | 1,1,1,2,2,3); 3a^2 + 3a + 2 (mult. 2; triangle |   |   |
|   |   |   | 0-3-4 with pendants 1,2 at 4 and 5 at 3) |   |   |
| named 2-connected, | 10 (cube = C_4 x | 0 |   |   |   |
| |V| = 8 | P_2, C_8, K_{4,4}, |   |   |   |   |
|   | Wagner, wheel |   |   |   |   |
|   | W_7, K_{2,6}, |   |   |   |   |
|   | antiprism C_8(1,2), |   |   |   |   |
|   | circular ladder |   |   |   |   |
|   | CL_4, K_8, K_4 x |   |   |   |   |
|   | K_2) |   |   |   |   |

[F] computed. Consequences. (i) The half of the observation that concerns 2-connected graphs is confirmed on this sample (3400 graphs on your side, 69 here; the three 6-vertex cases with their factors are listed so that you can check them against yours). (ii) The other half, 'every repeated factor on a graph with a cut vertex has a sign change', fails at |V| = 6 under these definitions: both cut-vertex examples are all-positive. If your sign-change examples come from the one-vertex-separation mechanism with isomorphic sides, note that a single cut vertex with isomorphic sides forces |V| odd, where G is not a polynomial in w; so the two observations were probably made with different variables (w for even |V|, something else for odd), and the dichotomy should be re-tested with one definition. (iii) [O] All five repeated factors here have no real root at all, not merely no positive root; positivity of coefficients is a stronger and less structural property than what B' needs. Nothing in this session points to a source for it. The three 2-connected examples all have nontrivial automorphisms, but so do most 6-vertex graphs, so this is not evidence.

[O] Verdict: worth keeping as a data-collection line, not as a proof line, until the cut-vertex half is re-established with a single definition. A proof of positivity of repeated factors would need a reason why a factor appears squared in disc_w G at all; the only mechanisms in your framework produce squares of polynomials in the coupling that carry their sign structure from the sides, and the three 2-connected examples do not come from that mechanism.

## 4. A fourth route: uniform fold orientation

| Statement | Relation to B | Evidence | How it would be proved | Why it is more tractable than |
| --- | --- | --- | --- | --- |
|   |   |   |   | B at a corner |
| At every real collision (a_0, w_0) | Strictly stronger than B | Your 29 exact folds (all type | On each smooth piece of the | Section 1.3 shows the corner |
| of G(a, .) with a_0 in (0,1): | (B is G_a != 0 and | (R), count change four, i.e. | equimodular boundary, the | degeneracy is an |
| G_a(a_0,w_0) G_ww(a_0,w_0) < | G_ww != 0). It is also | two folds of the same | two-eigenvalue argument with the sign of | isolated-point condition that |
| 0. Equivalently: as a decreases | strictly stronger than | orientation each time: | J gives the orientation as well as the fold | no sign argument excludes. |
| from 1 to 0 the number of real | your observed count | recalled); all 62 model | (the orientation is the sign of J relative to | An open inequality on the |
| w-zeros never increases, and | monotonicity, which | collisions of Section 1.4 | the direction of theta_w; at L = 2 you | collision set is a different |
| each decrease is by a fold. | allows a fold to be | (g_a < 0, g_ww > 0: | already have M = J/theta_w = -2a/(1 + | object: if it holds it holds with |
|   | compensated by an | computed); the L = 2 sign of | a^2)). Near each corner, prove the | a margin, and a margin is |
|   | opposite fold elsewhere. | J (recalled, your | inequality g_a < 0 on the model collision | what an enclosure can certify. |
|   |   | L2_fold_theorem). | set {g = g_w = 0} for N in [N_0, infinity), a | In the sample the margin is |
|   |   |   | three-variable inequality on a compact | |g_a|/N >= 0.96 against a |
|   |   |   | box after the substitution N -> 1/epsilon, | median of 2.0. A failure of the |
|   |   |   | with the same resultant-plus-enclosure | inequality would itself be a |
|   |   |   | tools as L = 2, then transfer to the exact | counterexample candidate for |
|   |   |   | G with the O(0.813^N) tail. | B or would show that the |
|   |   |   |   | count monotonicity is |
|   |   |   |   | accidental. |

[O] Ranking after this session: 4 (as the statement to aim at), then 1 (as the computation that decides whether 4 is true near the corner), then 3 (data only), then 2 (closed). A clear negative for 2; a partial positive for 1 in the sense that the corner has been located and characterised and the model gives no counterexample in the range computed; an open flag for 3.

## 5. Provenance list

| Item | Status |
| --- | --- |
| Hou, Jiang, Newman, Motion of Lee-Yang zeros, arXiv:2208.00917v1 | opened (full text); journal record J. Stat. Phys. 2023 seen in a search |
|   | result only |
| Nishimori and Griffiths, J. Math. Phys. 24 (1983) 2637 (Theorem 4.8, Lemma | not opened; cited as in HJN |
| 4.2, Theorem 3.6) |   |


| Item | Status |
| --- | --- |
| Heilmann and Lieb (matching polynomial real-rooted); Godsil, Algebraic | not opened; recalled from your brief and earlier notes |
| Combinatorics, Thm 4.5 p. 102 (path-cover bound) |   |
| Beraha-Kahane-Weiss (zeros accumulate on equimodular curves) | not opened; used only as background, no step depends on it |
| Transfer-matrix reconstruction, dominance map, boundary table, triple point, | computed this session, double precision, ranges as stated in each |
| Jacobians, model collision search (Sections 1.1 to 1.4) | table |
| Discriminant survey (Section 3) | computed this session, exact over Q (sympy 1.14) |
| Codimension derivation and normal forms (1.3, 2) | derived this session; no external source |
| Your 29 folds, the L = 2 closure, the 3400-graph test, the Kac-Ward factorisation, | stated in the brief or recalled from earlier sessions; not recomputed |
| the genus bound |   |
