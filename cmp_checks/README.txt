Programs for "Collisions of Lee-Yang zeros in the Ising antiferromagnet on coupled chains".
Requires python3 with numpy, scipy, sympy, mpmath, matplotlib and python-flint, and gcc for sec7_counts.py.
File names follow the section numbers of the paper. The list below gives the statement that each program
checks and the arithmetic it uses. "exact" means integer, rational or symbolic arithmetic, and "certified"
means interval arithmetic with rigorous error bounds.

  figures.py              Figures 1, 3, 4 and 5                                             double
  figure_plane.py         Figure 2                                                          certified, double
  sec3_chain.py           (2.4), (2.6), Proposition 3.1                                     exact, double
  sec4to6_edges.py        Lemma 4.1, Propositions 4.2 and 5.1, Theorem 6.1                  exact
  sec7_cube.py            (7.1), (7.2), (7.3)                                               exact
  sec7_interior.py        Corollary 7.3 for L=4,5                                           60 digits
  sec7_lemmas.py          counting steps in the proof of Theorem 7.4                        exact
  sec7_counts.py          number of non-real zeros in Theorem 7.4                           certified
  sec8_limit.py           Theorem 8.1, (8.9)                                                40 digits
  sec9_ladder.py          Lemma 9.1, Proposition 9.6, (9.17)                                exact
  sec9_above.py           Lemma 9.3, (9.11), Theorem 1.2(i) for N<=64                       certified
  sec9_table.py           Table 2                                                           certified
  sec9_criterion.py       Table 3 and the failure below the thresholds                      double
  sec9_jordan.py          Jordan blocks at the thresholds for L=2,4,6                       double
  sec9_four_chains.py     threshold for L=4 in Remark 9.9                                   200 digits
  sec9_thresholds.py      thresholds for L=4,6 in Remark 9.9                                50 digits
  sec9_threshold_def.py   definition of T*(L) in Remark 9.9, L<=6                           double, 300 bits
  sec10_lemmas.py         Lemmas 10.1-10.5 and the odd case                                 double
  sec10_limit.py          Lemma 10.6, Proposition 10.7 for L=2                              double
  sec11_simple.py         simple zeros of the discriminant                                  exact
  sec11_even.py           T*(L) for even L<=14                                              double
  sec11_odd.py            T*(L) for odd L<=13                                               double
  sec11_scan.py           no jump of the eigenvalue above T*(L), L<=7                       double, 300 bits
  appB_secular.py         (B.7), (B.9)                                                      exact

Every program runs without arguments, for example:  python3 sec9_ladder.py
Two programs also take arguments:
  sec11_even.py      largest number L of chains (default 14):  python3 sec11_even.py 10
  sec9_thresholds.py L and starting values a0, u0 (default L=4):
                     python3 sec9_thresholds.py 6 0.8792 -0.0516

figures.py writes Figures 1, 3, 4 and 5 of the paper as PDF files, and figure_plane.py writes Figure 2.
sec7_counts.py compiles sec7_partition.c first.
Most programs finish within two minutes on a laptop. The longer ones took, on two cores,
sec11_scan.py 6 to 10 min, sec9_above.py 5 min, sec10_lemmas.py 4 min, sec9_thresholds.py for L=6 4 min,
sec7_counts.py 3 min, sec9_threshold_def.py 3 min and sec10_limit.py 2 min.
sec9_jordan.py prints the singular values quoted in Remark 9.9, divided by the modulus of the eigenvalue.
