# L = 4 session bundle (C_N x P_4, arc 4 and corner T*), 11 and 14 September 2026

Scripts, logs and data produced in this session. The earlier session's scripts
(tm2.py, spec4.py, folds2.py, map4.py, branches.py, Elib.py, stretch2.py, arcs56.py,
check_mp.py) were lost with the sandbox reset and are NOT in this bundle; the
transfer matrix, sector polynomials and every quantity used here were rebuilt from
scratch (see tm.py, exactpoly.py, hp4.py).

Conventions: weight a per agreeing edge, z per up spin, T = D M, F = tr T^N,
w = z + 1/z, z in (-1,0). rho = ln lambda_R - ln|lambda_c| (sign as in the user's
notation), J = rho_a theta_w - rho_w theta_a.

## Core
- tm.py            transfer matrix (numpy), brute-force check at (2,4), L=2 equimodular check
- exactpoly.py     exact P10 (symmetric sector) and P6 (antisymmetric) over Z[a,z,x]; writes P10P6.pkl
- hp4.py           mpmath roots of P10, P6 with implicit derivatives; Level objects; arc4_data()
- core4.py, eiglib.py   double-precision eigenvalues and log-derivatives (scans)
- newton.py        real Newton (1D, nD) with finite-difference Jacobian
- cornerlib.py     level identification at the corner (R, pair 1, pair 2)

## Locus and arc 4
- scan4.py, scan4b.py, zoom.py, line4.py, arcs.py   dominance scans and crossing tables (scan4b.png, zoom.png)
- aJ.py            a_J on arc 4 (rho = 0, J = 0), 50 digits
- nstar.py         three-level model f, solve_star(), C123 on-arc quantities
- nstar_tab*.py    on-arc tables along arc 4 (nstar_tab3.log, arc4_table3.pkl are the final ones)
- gamma_scan.py    curve Gamma: (C1) = (C2) with N eliminated (gamma_scan.txt, gamma_pts.pkl)
- nstar_solve*.py, nstar_full.py   real N* on the near branch, three-level and full spectrum (nstar_full.log, nstar_full.pkl, nstar_rows.txt)

## Corner T*
- corner.py, pslq.py   T* to 80 / 130 digits (corner.pkl, corner130.pkl), PSLQ on (1, th1/pi, th2/pi)
- lll_cert.py      exact-rational LLL certificate of absence of small integer relations
- corner_model.py  singular line of the two-pair model, torus curve Sigma (corner_curve.npy, corner_torus.png)
- corner_viol.py   route-4 orientation-violating set on the collision plane, torus image, even-N hits (corner_hits.pkl, corner_viol.png; corner_viol.npz omitted, 200 MB, regenerable)
- hess.py          second derivatives at T* (hess.npy) and the dropped N-term
- corner_nstar.py, corner_grid.py   full-spectrum real-N singular points near T* (corner_grid.log)
- corner_check.py  G_N, derivatives, collision Newton (full spectrum, even N)
- corner_scan.py, corner_enum.py, corner_enum_np.py, run_enum.sh   enumeration of full-spectrum collisions near predicted states (enum_82/172/276/632.log)

## Report
- report.tex, report.pdf, report.md, mkreport.py (generator of the first version; later edits applied to report.tex directly)
