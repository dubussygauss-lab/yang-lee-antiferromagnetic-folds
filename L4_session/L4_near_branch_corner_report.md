Tags: \[F\] fact verifiable from the computation, \[O\] judgement.
Status labels: **computed** (precision and range stated),
**reconstructed** (rebuilt this session, not taken from the earlier
report), **open**.

# 0. Reconstruction and identification {#reconstruction-and-identification .unnumbered}

\[F\] The sandbox held none of the earlier scripts, so the $L=4$
transfer matrix was rebuilt: $T=DM$ with
$D=\mathrm{diag}(a^{\mathrm{intra}}z^{\mathrm{up}})$,
$M_{st}=a^{\mathrm{agree}(s,t)}$, $F=\operatorname{tr}T^N$. The
convention was checked against brute force at $(L,N)=(2,4)$ and against
your $L=2$ equimodular quadratic. The reflection $j\mapsto5-j$ splits
$T$ into a symmetric $10\times10$ block and an antisymmetric $6\times6$
block. Their characteristic polynomials $P_{10}$ (1334 terms) and $P_6$
(220 terms) were computed exactly over $\mathbb Z[a,z,x]$ and
$P_{10}P_6$ was checked to equal the full characteristic polynomial at a
rational point.\
All high-precision quantities below come from the roots of $P_{10},P_6$
(mpmath, 30--130 digits) and from implicit differentiation
$\partial_a\lambda=-P_a/P_x$, $\partial_z\lambda=-P_z/P_x$, with
$w=z+1/z$.\
Identification of arc 4 (**reconstructed**): the narrow tongue in the
real region $z<0$ where the top complex pair overtakes the top real
eigenvalue has an entry crossing and an exit crossing. On the exit
crossing $J=\rho_a\theta_w-\rho_w\theta_a$ changes sign at
$$a_J=0.19545714671578495341\ldots,\qquad \log(-z_J)=-5.0420729933\ldots,\qquad w_J=-154.79702281\ldots,$$
which agrees with your $a_J=0.19545715$ to all quoted digits. On this
arc the dominant real $\lambda_R$ lies in the symmetric sector and both
the pair $\lambda_c$ and the third level $\lambda_3$ (real, positive)
lie in the antisymmetric sector. On-arc values of
$N_{C1}=\ln(-J/J_3)/\ln t_3$ have their minimum $45.50$ at
$a\approx0.144$, matching your $N_{C1}\approx45$.\
Identification of $T^*$ (**reconstructed**): the exit arc runs up to the
triple point $|\lambda_R|=|\lambda_{c_1}|=|\lambda_{c_2}|$ at
$$a^*=0.48849106372651139553\ldots,\quad z^*=-0.11782970254549073576\ldots,\quad w^*=-8.60465414830803614922\ldots,$$
with $\lambda_R$ in the symmetric sector, $c_1$ antisymmetric, $c_2$
symmetric, and the fourth level a real eigenvalue at log-gap $0.20710$.
\[F\] Confirmed against your L4_route4_report.pdf and
L4_routes_assessment.pdf (received 2026-09-14): same $a^*$, $w^*$ to
nine digits, same sector membership (their $\lambda_R=0.51630$ is my
$0.0071682$ times $z^{*-2}$, their normalisation), same sixth-eigenvalue
ratio $0.813=e^{-0.2071}$. Their $\theta_1^*=2.0525$ (double precision
at the triple point) differs from the 130-digit value $2.051842$ by
$6\cdot10^{-4}$; the 130-digit value stands. Arc 4 is their arc 4
($R{+}S$ against $CA$), the entry crossing of the tongue is their arc 5
($R{+}A$ against $CA$), and their Table 2 values of $t_3,J,J_3$ on arc 4
agree with mine.

# 1. The phases at the corner {#the-phases-at-the-corner .unnumbered}

\[F\] **computed**, 130 digits, Newton residual $<2\cdot10^{-130}$ on
the two equimodular conditions: $$\begin{aligned}
\theta_1^*&=2.05184209254074813437753253663809780255356419652429012548501612473580173847908658\ldots\\
\theta_2^*&=2.24016732968794557131002984198097713997556032953345759834718043869610464081361568\ldots\\
\theta_1^*/\pi&=0.65312162294375642508594730453479108163057983360594335181760239098611746966081010\ldots\\
\theta_2^*/\pi&=0.71306740774561622825821545120141343052627388851531185649777568671702370816443656\ldots
\end{aligned}$$ \[F\] PSLQ on $(1,\theta_1^*/\pi,\theta_2^*/\pi)$ with
tolerance $10^{-120}$ and coefficient bounds
$10^{6},10^{10},\dots,10^{50}$ returned no relation, and the same for
the three pairs.\
Certification by LLL (own implementation in exact rational arithmetic,
three vectors, scaling $10^{110}$): the shortest reduced vector has norm
$3.80\cdot10^{36}$, hence no integer relation
$p+q\,\theta_1^*/\pi+r\,\theta_2^*/\pi=0$ exists with
$\max(|p|,|q|,|r|)\le 6.7\cdot10^{35}$, given that the 130-digit values
are correct to $10^{-120}$ (the polynomial coefficients are exact
integers and Newton converged quadratically).\
**Answer to item 1.** No relation up to that bound. Equidistribution of
$(N\theta_1^*,N\theta_2^*)\bmod2\pi$ over even $N$ is the reasonable
expectation. \[O\] Not a proof of irrationality.

# 2. Where the violating states sit at the corner {#where-the-violating-states-sit-at-the-corner .unnumbered}

\[F\] Terminology, fixed after reading your route-4 report: a violating
state is a collision with the wrong orientation, $L_1L_2>0$ where
$L_1=\mathrm{Re}(b_1\zeta_1+b_2\zeta_2)$ and
$L_2=\mathrm{Re}(d_1^2\zeta_1+d_2^2\zeta_2)$, i.e. a failure of route 4
($G_aG_{ww}<0$), not of B. The singular set of B ($g_a=0$, i.e. $L_1=0$)
is a line inside the collision plane and a curve in the torus; the first
version of this report analysed that set and objected to the word
"region" on that basis. The objection is withdrawn: for orientation the
violating set has positive area.\
Local two-pair model at $T^*$, in your notation ($x=N(a-a^*)$,
$y=N(w-w^*)$, $\zeta_k=2e^{u_k+\mathrm i\phi_k}$):
$$g_1=(-1.26986,\ 0.019849),\ g_2=(-1.02756,\ -0.0099866),\ h_1=(-4.29428,\ 0.098124),\ h_2=(9.30657,\ -0.206754),$$
$u_k=-g_k\cdot(x,y)$, $\phi_k=N\theta_k^*+h_k\cdot(x,y)$,
$b_k=-g_{k,a}+\mathrm i h_{k,a}$, $d_k=-g_{k,w}+\mathrm i h_{k,w}$. Your
census is reproduced: on the chart
$(\mathrm{Re}\,\zeta_1,\mathrm{Im}\,\zeta_1)\in[-8,8]^2$ ($1601^2$
states) the violating states are $1.56\%$, with $u_1\in[0.62,4.21]$,
$u_2\in[0.146,1.95]$ (amplitudes $e^{u}$ in your table). Mapped to
$(x,y)$: $x\in[-1.29,0.82]$, $y\in[-60.1,-17.5]$, i.e. $|w-w^*|$ between
$17/N$ and $60/N$ and $|a-a^*|\le1.3/N$. Mapped to the torus of phase
offsets, the violating states cover $1.23\%$ of the area
(400$\times$`<!-- -->`{=html}400 raster); all chart collisions cover
$97.6\%$.\
Second derivatives at $T^*$ (finite differences of the exact first
derivatives, 30 digits, $h=10^{-7}$): $\rho_{1,aa}=9.724$,
$\rho_{1,aw}=-0.08661$, $\rho_{1,ww}=0.002806$, $\theta_{1,aa}=5.865$,
$\theta_{1,aw}=0.009200$, $\theta_{1,ww}=0.01432$,
$\rho_{2,aa}=-128.27$, $\rho_{2,aw}=2.8066$, $\rho_{2,ww}=-0.06264$,
$\theta_{2,aa}=125.82$, $\theta_{2,aw}=-3.2951$,
$\theta_{2,ww}=0.04644$. Hence the $N$-term dropped from $g_{ww}$ in
your Section 4.1 is $N\,\mathrm{Re}(d_{1,w}\zeta_1+d_{2,w}\zeta_2)$ with
$d_{1,w}=-0.002806+0.014315\,\mathrm i$,
$d_{2,w}=0.062643+0.046438\,\mathrm i$.\
Amplitude regime, answer to the question as posed. The violating states
are inside the linear range of the model: the second-order correction to
$u_2$ is $y^2|\rho_{2,ww}|/2N$, which at $N=632$ is $0.020$ at $y=-20$
and $0.18$ at $y=-60$, and the corrections to $u_1$ and to the phases
are ten to twenty times smaller; all shrink like $1/N$. So the
alternative "no violations because the model is invalid there" is not
available. What does hold is the following: every violating state has
$|L_2|\le0.013$ (they are the wrong-orientation side of the
triple-collision set $L_2=0$, as your normal-form argument says), while
the dropped $N$-term is $0.0001$ to $0.002$ in the same units and flips
the verdict of 4 of the first 12 even-$N$ hits listed below. In addition
a collision with $L_2\approx0$ moves in $y$ by $O(1)$ under a phase
change of $10^{-3}$ (at $N=632$ a torus distance of $0.0007$ moved the
predicted collision from $y=-20.3$ to $-19.1$ and $L_1$ from $-0.19$ to
$-0.84$). \[O\] For $N\lesssim10^3$ the leading-order model therefore
does not decide the orientation of any violating state; it only locates
the thin set (1.2% of the torus) where a violation is possible.\
Even $N\le3000$ whose offsets $(N\theta_1^*,N\theta_2^*)\bmod2\pi$ fall
in the violating image: 45 values, the first being
$82,106,112,114,172,186,216,218,276,320,322,380,400,412,424,426,526,528,530,632$;
ranked by the corrected margin $|L_1|\,|L_2+\text{$N$-term}|$ the best
are $N=632$ ($1.6\cdot10^{-3}$), $172$, $276$, $426$, $1522$, $2600$.\
Full spectrum, no model. For $N=82,172,276,632$ every real collision of
$G_N$ in a box of half-width $4$ to $10$ in $x$ and $40$ to $100$ in $y$
around the predicted violating state was enumerated (sign changes of
$G_N(a,\cdot)$ on a $1001$-point $w$ grid for $121$ to $161$ values of
$a$, count changes refined by Newton on $(G,G_w)$ at 30 digits,
residuals $<10^{-15}$). Every collision found is a fold with the normal
orientation:

::: center
    $N$         $a$           $w$        $x$       $y$    $G_a/N$   $G_{ww}/N^2$
  ----- ----------- ------------- ---------- --------- ---------- --------------
     82   0.4865568   $-8.998011$   $-0.159$   $-32.3$   $+0.709$      $-0.0256$
    172   0.4901620   $-8.550705$   $+0.287$    $+9.3$    $-2.45$      $+0.0768$
    276   0.4893900   $-8.568692$   $+0.248$    $+9.9$    $-2.45$      $+0.0763$
    276   0.4906599   $-8.686836$   $+0.599$   $-22.7$   $+0.927$      $-0.0318$
    632   0.4865927   $-8.689213$   $-1.200$   $-53.4$   $-0.594$      $+0.0169$
    632   0.4869372   $-8.583022$   $-0.982$   $+13.7$    $-1.46$      $+0.0412$
    632   0.4874856   $-8.613187$   $-0.636$    $-5.4$    $-1.26$      $+0.0327$
    632   0.4893190   $-8.628895$   $+0.523$   $-15.3$   $-0.890$      $+0.0248$
:::

($G$ normalised by $|\lambda_{\max}|^N$; the sign of $G_aG_{ww}$ is
normalisation-independent.) At $N=632$ the model collisions for the
actual offsets are $(x,y)=(-1.20,-53.1)$, $(-0.63,-5.2)$,
$(0.49,-19.1)$, $(-0.85,18.8)$, all folds, matching the four
full-spectrum collisions; the model's violating collisions at those
offsets sit at $u_1\approx0.09$, $u_2\approx0.025$ ($x\approx-2.9$,
$y\approx-70$) or at $u_1\ge10$, where the model is not trustworthy, and
have no full-spectrum counterpart in the box.\
**Answer to item 2.** Inside. No explicit even $N$ with a violating
state was produced: at $N=82,172,276,632$ the full spectrum has only
normally oriented folds near the predicted points. \[O\] The 297 clean
collisions are explained by the violating set being thin (1.2% of the
torus) and, at these $N$, unresolved by the leading-order model, not by
rarity in the sense of small density. A decisive instance would need the
same enumeration at the hits $N=1522,2076,2284,2388,2492,2600$, where
the dropped terms are three to four times smaller.

# 3. The list of $N^*$ on the near branch {#the-list-of-n-on-the-near-branch .unnumbered}

\[F\] Correction to the framing. (C2) reads
$N\rho=-\ln\!\big(\tau\sqrt{A_c^2+A_s^2}/2\big)$ with $\tau=-J/J_3$,
$A_c=(\ell_a\theta_w-\ell_w\theta_a)/J$,
$A_s=(\rho_a\ell_w-\rho_w\ell_a)/J$, $\ell=\ln t_3$, so a singular point
has $\rho>0$ and sits off arc 4. Eliminating $N$ between (C1) and (C2)
gives a curve $\Gamma$ in the $(a,\log(-z))$ plane at distance
$0.02$--$0.18$ (in $\log(-z)$) to the right of arc 4. Along $\Gamma$ the
model value of $N$ rises monotonically from $\approx3.6$ at $a=0.084$ to
$\infty$ at $a_J$; on-arc $N_{C1}$ values (minimum $45.5$) are not the
singular-point $N$. The earlier picture of $N^*$ accumulating as $a\to0$
is withdrawn. No branch of $\Gamma$ was found for $a<0.084$ inside the
scanned window.\
Solutions: (C3) along $\Gamma$ gives one crossing per integer $k$ with
spacing close to $2\pi/\theta\approx3.4$. Each was refined by Newton on
the three-level model and then on the full spectrum (real $N$, negative
real eigenvalues continued as $|\lambda|^N$), 30 digits, residuals
$<2\cdot10^{-36}$. The two agree to $O(t_4^N)$, as they must.

::: center
    $k$   $N^*$ (full spectrum)       $a^*$      $w^*$   $\rho$   $N^*-$nearest even   $t_4^{N}$
  ----- ----------------------- ----------- ---------- -------- -------------------- -----------
      4            14.813141754   0.1449541   -350.844   0.0321             +0.81314     2.4e-03
      5            18.214620290   0.1490408   -326.967   0.0263             +0.21462     7.8e-04
      6            21.626376640   0.1570933   -281.547   0.0227             -0.37362     2.9e-04
      7            25.040914511   0.1618918   -258.998   0.0199             -0.95909     1.1e-04
      8            28.458869721   0.1663002   -240.200   0.0177             +0.45887     4.0e-05
      9            31.879164746   0.1697333   -226.896   0.0159             -0.12084     1.6e-05
     10            35.301393528   0.1726274   -216.446   0.0145             -0.69861     6.0e-06
     11            38.725160816   0.1750242   -208.302   0.0133             +0.72516     2.4e-06
     12            42.150168427   0.1770459   -201.766   0.0123             +0.15017     9.2e-07
     13            45.576188368   0.1787576   -196.461   0.0114             -0.42381     3.6e-07
     14            49.003033811   0.1802187   -192.094   0.0106             -0.99697     1.4e-07
     15            52.430558925   0.1814735   -188.458   0.0099             +0.43056     5.6e-08
     16            55.858644204   0.1825575   -185.400   0.0093             -0.14136     2.2e-08
     17            59.287193672   0.1834995   -182.806   0.0088             -0.71281     8.6e-09
     18            62.716128612   0.1843223   -180.587   0.0083             +0.71613     3.4e-09
     19            66.145384733   0.1850450   -178.674   0.0079             +0.14538     1.3e-09
     20            69.574909054   0.1856827   -177.015   0.0075             -0.42509     5.1e-10
     21            73.004657871   0.1862482   -175.565   0.0072             -0.99534     2.0e-10
:::

Local spacings $N^*_{k+1}-N^*_k$: 3.4015, 3.4118, 3.4145, 3.4180,
3.4203, 3.4222, 3.4238, 3.4250, 3.4260, 3.4268, 3.4275, 3.4281, 3.4285,
3.4289, 3.4293, 3.4295, 3.4297.\
$k=1,2,3$ ($N\approx4.7,8.0,11.4$): the three-level model gives $8.0243$
for $k=2$ but the full-spectrum Newton did not converge (residual 3.3),
$k=1$ failed in the line search, $k=3$ was not reached; at these $N$ the
fourth level is not small ($t_4^N\ge0.05$) and the model is not
meaningful. $N=8$ is covered by your exact $N\le44$ check.\
Distances to the nearest even integer for $k\ge4$:
$0.81,0.21,0.37,0.96,0.46,0.12,0.70,0.73,0.15,0.42,1.00,0.43,0.14,0.71,0.72,0.15,0.43,1.00$.
Minimum $0.121$ ($k=9$, $N^*=31.879$), minimum above $N=44$: $0.141$
($k=16$, $N^*=55.859$). The corrections from the neglected levels are
$10^{-7}$ to $10^{-10}$ there, far below these margins.\
The distances show no structure: the two values near $1.00$ ($k=14,21$)
are $N^*$ near odd integers, which are irrelevant, and the rest look
equidistributed on $[0,1]$. No exact identity is suggested. On this
stretch the conjecture holds by margin, not by structure, for
$N^*\le73$. Beyond $k=21$ the crossings continue with $N^*\to\infty$ as
$a\to a_J$ and were not computed.\
**Answer to item 3.** Second outcome. No $N^*$ lands on an even integer
in the computed range.

# 4. What this decides {#what-this-decides .unnumbered}

\[O\] Two different statements were in play and they separate cleanly.\
B on the near branch: the evidence points to B being true and not
provable by the leading-order route. On arc 4 the real-$N$ singular
points form a discrete set with spacing $\approx3.4$, the full-spectrum
values $N^*_k$ ($k=4,\ldots,21$) avoid even integers by at least $0.12$,
and nothing structural was found. At $T^*$ the singular set is a curve
in the torus (codimension one), so equidistribution gives density zero
of exact hits; item 1 removes the only mechanism that could have made
this structural.\
Route 4 (uniform orientation) near $T^*$: expected false at a positive
density of even $N$, about $1.2\%$, for large $N$, because the violating
set has positive area and the offsets equidistribute (item 1). It is not
falsified in the computed range: every full-spectrum collision at
$N=82,172,276,632$ near the predicted states is a normal fold, and the
model cannot name a violating $N$ below about $10^3$ because the
violating states sit within $|L_2|\le0.013$ of the triple set where the
dropped $O(N)$ term and the fold-position sensitivity are of the same
size. The 297 clean collisions are consistent with this and do not need
rarity.

# Method notes and gaps {#method-notes-and-gaps .unnumbered}

-   **computed**: everything tagged \[F\] above, precisions as stated.
    No proved statements in this session.

-   **recalled**: none. No citations were used or opened.

-   Gaps: (i) the corner $N^*$ table (real-$N$ singular points near
    $T^*$) is partial: $98.85$ and $69.71$ only; (ii) $k\le3$ on the arc
    not settled; (iii) the LLL certificate uses a self-written routine,
    not an established library, and no interval arithmetic was used
    anywhere; (iv) no Arb / python-flint available in the sandbox; (v)
    the full-spectrum enumerations near $T^*$ cover four values of $N$
    and one box each, with a double-precision scan deciding where Newton
    is started; (vi) the earlier session's scripts (tm2.py, spec4.py,
    folds2.py, map4.py, branches.py, Elib.py, stretch2.py, arcs56.py,
    check_mp.py) were lost with the sandbox reset and none of their
    numbers were re-derived except where stated.

Files: see README.md in the code bundle L4_session_code.zip (all
scripts, logs and data of this session).
