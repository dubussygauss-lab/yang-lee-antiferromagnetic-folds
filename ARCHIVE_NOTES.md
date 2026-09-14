# Antiferromagnetic Yang-Lee zeros: full technical archive
Assembled 12 September 2026. Two sources, kept separate.

## kam_scripts/   (written in this conversation, all verified by running here)

1D and the zero variety
  zvar*.py alg*.py check3.py     exact Ztilde, discriminant, node vs fold test
  surface.py amoeba.py body.py body3.py   branched cover, amoeba, 3D sheets, branch body
  foldcurve*.py endpts.py        anisotropic fold arc, endpoint minimal polynomials
  aniso.py cusp*.py              anisotropic variety, A2 cusp search

Newton polygon / edge polynomials
  dp.py dp2.py newton.py newtonform.py   tropical DP, c_m and N(m), hull, slopes = degrees
  proof62.py proof63.py proof64.py       slope-4 = independence polynomial; slope-3 = 2u^a(1+u)^N
  correct.py T8.py                       corrections; non-real roots of interior indep. polys
  edgeTM*.py closed.py tmedge*.py        edge transfer matrices, closed forms
  big.py locus.py oddL.py                bit-trick scaling to L=13, equimodular loci
  entropy.py kappa.py whatfib.py         hard-square constant kappa to 15 digits, Fibonacci = F_L

Clifford point a = z = i
  clifford.py sympl.py minpoly.py gateS.py   U is Clifford, symplectic matrix, minimal polys
  scan_a100.py modscan.py scan68.py mult68.py fix68.py   GPU scan, v2 rule, multiplicities
  per2.py step4.py stab.py               period m(L), stabilizer trace formula

Existence / asymptotics
  exist*.py smooth.py                    endpoint counting, smoothness <=> squarefree
  verifyA.py verifyB.py                  Fable's Theorem 1 counts, matching-polynomial asymptotics
  matroid.py outer.py                    contraction identity, disc_z = G(2)G(-2)(disc_w G)^2
  rho*.py compete*.py                    cancellation ratio, per-edge residues
  checkfable2.py aJ.py tstar.py          cross-checks of Fable's claims

Probe protocol
  probe.py probe_signature.png           fixed time t* = pi/(2 beta lambda), field sweep, 8 -> 4

## fable_reports/   (as delivered, not re-typeset)
  ising_zeros_conjectures_report.pdf   Conjecture A proved (Newton inequality at k = alpha-1)
  ising_collision_report.pdf           residue, edge decomposition, symmetry theorem
  conjecture_B_round3.pdf              codimension count; total positivity provably fails
  promptA_matroid_report.pdf           cone matroid; B' for 2-connected graphs
  promptA_followup_report.pdf          five routes all negative, with reasons
  outer_factors_report.pdf             Kac-Ward form of the outer factors; field cannot enter
  route1_fixed_L_large_N.pdf           the J criterion; L=2 explicit, L=4 breaks
  L2_fold_theorem.pdf                  conditional theorem
  L2_fold_closure.pdf / .md            unconditional, a in (0,1), all even N >= 4
  L4_routes_assessment.md              three routes closed
  L4_positive_route.md                 exact identity for any L; near branch obstruction
  L4_route4_report.md                  orientation route; corner analysis

## fable_code/
  L2_closure_code.zip   prover2.py aa.py ia.py polys.py tailprover.py validate*.py + raw json
                        (interval + affine arithmetic; runs here, 600 samples, 0 violations)
  core.py kw.py factors.py roots.py fourier.py disc_check.py   Kac-Ward round
  SL_order.py SL_orders.txt                                    symplectic order, Fibonacci recursion

## Not here
Fable's L=4 scripts (tm2.py spec4.py folds2.py map4.py branches.py Elib.py stretch2.py
arcs56.py check_mp.py exactpoly.py hp4.py corner.py pslq.py lll_cert.py corner_model.py
gamma_scan.py nstar_full.py) stayed in its sandbox and were never delivered. Ask for them.
