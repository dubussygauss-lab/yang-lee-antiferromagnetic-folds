# **Closing the four residual inequalities in the L = 2 fold theorem** 

CN × P2, N even. Report of 11 September 2026, revised with the two tails a ≤ 0.02 and a ≥ 0.99. Tags: [F] verifiable fact (exact, or rigorous enclosure), [O] editorial judgement or assumption, [R] recalled from the earlier report as stated in the brief, not re-derived here. 

## **0. Summary** 

|Item|Status|Where|
|---|---|---|
|θw> 0 on a∈[0.02, 0.706],ρ ≤0.2, pair<br>complex|proved (interval arithmetic, route one)|§3, Table 3.2|
|θw> 0 on a∈[0.706, 0.99], pair complex|proved (route one); includes the former gap (0.706, 0.71)|§3, Table 3.2|
|J < 0 on a∈[0.02, 0.706], 0≤ ρ ≤0.2|proved (route one)|§3|
|r<sup>2</sup>< 3 on the pair-dominant side|proved in the sharper formΞ< 4 (which absorbs theλ3term) for<br>a∈[0.02, 0.99]|§2.3, §3|
|inf |M| > sup t<sup>4</sup>|B~| on the band|proved (route one): |NJ| > t<sup>4</sup>|N3| verified on each of the 79000 + 5<br>band boxes; the global certified constants are loose (|M|≥<br>1.1e-06, t<sup>4</sup>|B~|≤0.0492), the point values 0.0400 / 0.0118 stand|§3|
|Band in N|ρ ≤(ln 2)/N at every zero; table for N = 4, ..., 20|§4|
|Interval (1/√2, 1)|exact: C is connected there andρ< 0 on it; no residual numerics|§5|
|Tail a∈(0, 0.02]|closed: scaled variables (b, y) = (a<sup>2</sup>,−z/a<sup>3</sup>), leading terms by<br>hand, enclosure on the box that includes b = 0; 240 boxes, 0.8 s|§6|
|Tail a∈[0.99, 1)|closed: scaled variables (σ, v) = (√(1−a), (z+1)/σ), enclosure on<br>the box that includesσ= 0; 3152 boxes, 16 s|§6|
|Route two (elimination)|not executed|§7|
|What remains assumed|identification of my reconstructed definitions with yours (§1);<br>rigour of the self-written interval and affine layers (§3.1, §8)|§8|



## **1. Reconstruction of the setting and identification checks** 

[O] The 11 September report was not available to me in this session; every object below was rebuilt from the model and then matched against the exact statements in your brief. The matches in Table 1.2 are what fix the identification. If one of your definitions differs from mine in a way that survives all six checks, the proofs still stand for the quantities as defined here. 

### **1.1 Transfer matrix and the four eigenvalues [F]** 

Rung states (s1, s2) ∈ {±}<sup>2</sup> ; T[s,t] = a<sup>(number of parallel edges among the two rails and the rung t)</sup> z<sup>(number of down spins in t)</sup> ; F(a,z) = tr T<sup>N</sup> . In the basis ++, (+−)+(−+), −−, (+−)−(−+) the matrix is block diagonal 3+1. The antisymmetric eigenvalue is λR = z(a<sup>2</sup> −1) = −z(1−a<sup>2</sup> ) > 0 for z < 0. The symmetric block gives the cubic 

P(µ) = µ<sup>3</sup> − e1µ<sup>2</sup> + e2µ − e3,   e1 = a<sup>3</sup> z<sup>2</sup> + a<sup>3</sup> + a<sup>2</sup> z + z,   e2 = a<sup>2</sup> z(a<sup>2</sup> −1)(a+z)(az+1),   e3 = a<sup>2</sup> z<sup>3</sup> (a<sup>2</sup> −1)<sup>3</sup> , whose roots are λ3 (real) and the pair λc, conj(λc) wherever discµP < 0. With the other edge convention (a to the number of antiparallel edges) the equimodular locus has no real branch at z < 0 and Q does not appear, so the convention above is forced [F]. 

### **1.2 Definitions used here** 

|Symbol|Definition|Remark|
|---|---|---|
|p, s|p = |λc|<sup>2</sup>= e3/λ3,   s = 2 Reλc= e1 − λ3|Vieta;λ3= e3/p > 0 on C|
|C|pair complex: 4p−s<sup>2</sup>> 0, i.e. c := 4e3 − λ3(e1−λ3)<sup>2</sup>> 0|equivalently discµP < 0|
|ρ,ρ3|ρ= lnλR −½ ln p,ρ3= lnλ3 −½ ln p|ρ ≥0 iffλR<br>2λ3 ≥e3|
|θ|argλc ∈(0,π), cosθ= s/(2√p)|sign convention fixed by Imλc> 0|
|t|λ3/λR|= a<sup>2</sup>on Q [F]|
|J, M|J =ρaθw − ρwθa, M = J/θw|w = z + 1/z,∂w= (z<sup>2</sup>/(z<sup>2</sup>−1))∂z|
|J3, B~|J3=ρ3,aθw − ρ3,wθa, B~ = J3/θw|identified through sup t<sup>4</sup>|B~| = 0.0118, Table 1.2|
|r, r3|r =ρw/θw, r3=ρ3,w/θw|independent of the choice z or w|
|Ξ|(1 + t<sup>4</sup>)<sup>2</sup>+ (|r| + t<sup>4</sup>|r3|)<sup>2</sup>|§2.3|



### **Table 1.2   Identification checks (all recomputed in this session)** 

|Statement in the brief|Recomputed|Tag|
|---|---|---|
|equimodular curve Q = a<sup>3</sup>z<sup>2</sup>+ (1−a<sup>4</sup>)z<br>+ a<sup>3</sup>|(e2−λR<br>2)λR<br>4 −e3(e1λR<br>2−e3) =−z5(a2−1)6Q; on C,ρ= 0 iff Q = 0|[F] exact|
|a* = 0.716672749|disczQ = (a<sup>4</sup>−2a<sup>3</sup>−1)(a<sup>4</sup>+2a<sup>3</sup>−1); root 0.716672749282287|[F] exact|
|aπ= 1/√2 via 2a<sup>2</sup>−1|s<sup>2</sup> −4λR<br>2 ≡4(2a2−1)z2on Q (using a4z−z−a3= a3z2on Q)|[F] exact|
|M =−2a/(1+a<sup>2</sup>) on the curve|agrees to 25 digits at a = 0.02, 0.1, 0.3, 0.5, 0.7|[F] numerical, 25<br>digits|
|inf |M| = 0.0400 on the band, a≥0.02|−2(0.02)/(1.0004) =−0.039984, attained on Q at a = 0.02|[F] 25 digits|
|sup t<sup>4</sup>|B~| = 0.0118 on the band|0.011767 at a = 0.6171, z =−0.2996,ρ= 0 (grid 80 × 120)|[F] 25 digits; fixes<br>B~ = J3/θw|
|J < 0,θw> 0,ρa ≠0 on the branch|signs reproduced with the conventions above|[F] numerical|
|D(a,−1)|= 4(a−1)<sup>4</sup>(a<sup>4</sup>+4a<sup>3</sup>+10a<sup>2</sup>+4a+1) > 0: the pair is real at w =−2 for every a∈<br>(0,1)|[F] exact, new|



## **2. Reduction to polynomial sign conditions** 

### **2.1 The collision equations with the** λ **term kept [F] 3** 

With u = e<sup>Nρ</sup> , v = e<sup>Nρ3</sup> = u t<sup>N</sup> and Φ = F/|λc|<sup>N</sup> = u + v + 2 cos Nθ, a real double zero (Φ = Φw = 0) with θw ≠ 0 satisfies cos Nθ = −(u+v)/2 and sin Nθ = (uρw + vρ3,w)/(2θw), hence (u + v)<sup>2</sup> + (u r + v r3)<sup>2</sup> = 4.     (2.1) 

If in addition Φa = 0, the vector (u, v, −2 sin Nθ) is orthogonal to both (ρa, ρ3,a, θa) and (ρw, ρ3,w, θw), which gives uJ + vJ3 = 0, i.e. J + t<sup>N</sup> J3 = 0, i.e. M + t<sup>N</sup> B~ = 0. Since 0 < t < 1 on the band (Table 3.2) and N ≥ 4, |M| > t<sup>4</sup> |B~| excludes this. This is the fourth inequality exactly as you stated it; it is a smoothness statement (Fa ≠ 0 at every real double zero), which is what Conjecture B needs. 

### **2.2 Why the pair must be complex at a zero [F]** 

N λR > 0 and λ3 = e3/p > 0 for z < 0. If the pair is real, all four eigenvalues are real and F = Σλi > 0 for even N. So every zero, and every collision, lies in C. Together with D(a, −1) > 0 this confines everything to the open set C ⊂ (0,1) × (−1, 0), up to z → 1/z. 

### **2.3 The pair-dominant side [F]** 

If ρ < 0 at a collision then u < 1 and (2.1) gives 4 = u<sup>2</sup> [(1+t<sup>N</sup> )<sup>2</sup> + (r + t<sup>N</sup> r3)<sup>2</sup> ] < (1+t<sup>4</sup> )<sup>2</sup> + (|r| + t<sup>4</sup> |r3|)<sup>2</sup> = Ξ whenever t ≤ 1 (t<sup>N</sup> ≤ t<sup>4</sup> ). So Ξ < 4 on C ∩ {ρ < 0} rules out collisions there for every even N ≥ 4; and Ξ < 4 forces t < 1 by itself. Your r<sup>2</sup> < 3 is the t = 0 limit of this. I proved Ξ < 4, which is what the theorem needs; the rigorous upper bounds on r<sup>2</sup> are reported as well. 

### **2.4 Sign conditions without transcendental functions [F]** 

Let nx = 2sxp − s px (x = a, z), so that θx = −nx/(4p<sup>3/2</sup> √(1−q<sup>2</sup> )), q = s/(2√p). For −1 < z < 0 the factor dz/dw = z<sup>2</sup> /(z<sup>2</sup> −1) is negative, and one gets 

|Inequality|Equivalent condition (on C,−1 < z < 0)|Note|
|---|---|---|
|θw> 0|nz> 0|no division by√(1−q<sup>2</sup>): valid up to the boundary of<br>C|
|J < 0|NJ:=ρanz − ρzna< 0|M = NJ/nz, B~ = N3/nz, N3:=ρ3anz − ρ3zna|
||M| > t<sup>4</sup>|B~|||NJ| > t<sup>4</sup>|N3||,,|
|Ξ< 4|r<sup>2</sup>= 4ρz<br>2p2(c/λ3)/nz<br>2, same for r3<br>2withρ3z|c = 4e3 − λ3(e1−λ3)<sup>2</sup>|
|0≤ ρ ≤0.2|,<br>e3 ≤ λR<br>2λ3 ≤1.49183 e3|1.49183 > e<sup>0.4</sup>, so the tested band contains yours|
|ρx,ρ3,x|λR,x/λR −px/(2p),λ3,x/λ3 −px/(2p)|λ3,x=−Px/Pµatλ3|



Everything is therefore a rational function of (a, z, λ3) built with +, −, ×, ÷ and one square root, and λ3 is the real root of the cubic. That is what makes route one work without any transcendental function library. 

## **3. Route one: rigorous enclosures** 

### **3.1 Method [F]** 

No rigorous library was available in the sandbox (python-flint / Arb is not installed, network is disabled), so the rigour is provided by three components written for this task and validated as described below. (i) Interval arithmetic on IEEE-754 

doubles with outward rounding by math.nextafter after every +, −, ×, ÷, √ (all correctly rounded operations); no libm transcendental is ever called. (ii) Affine arithmetic with two noise symbols (δa, δz), interval coefficients and a rigorous − remainder radius; multiplication, reciprocal and square root carry explicit Lagrange remainders (reciprocal: r<sup>2</sup> /(|c|<sup>2</sup> (|c| r)); square root: √c U<sup>2</sup> /(8(1−U)<sup>3/2</sup> ), U = r/c), each multiplied by (1 + 10<sup>−12</sup> ) to cover the rounding of the remainder formula itself. (iii) The root λ3 on a box: value and first derivatives at the box centre from a point interval Newton step (width ~10<sup>−16</sup> ), a box-wide enclosure Xb verified by the interval Newton test N(Xb) ⊂ int Xb (existence and uniqueness for every (a,z) in the box), and the second-order Taylor remainder bounded through the implicit second derivatives evaluated on Xb. Boxes are rectangles in (a, z), bisected in a or geometrically in z, starting from a 5 % grid. For region II the polynomials ei and their − partials are evaluated in factored form with (a<sup>2</sup> 1) kept as an explicit factor; the expanded Horner forms used in region I lose − − (a<sup>2</sup> 1)<sup>3</sup> to cancellation near a = 0.99 and stalled the subdivision at (a, z) = (0.98998, 0.95152) at relative width 10<sup>−6</sup> (Newton test never verified). Both forms are rigorous; only tightness differs. 

A box is accepted when either the pair is provably real on it (disc P > 0 by direct evaluation, or c < 0 through the root), or it µ lies at z ≤ −1 (mirror of the region under z → 1/z, which leaves ρ, θ and all w-derivatives invariant [F]), or every inequality required for the parts of the band / pair-dominant side that the box may meet holds on the whole box. A box that straddles ρ − = 0 must satisfy both sets of conditions. Boxes straddling z = 1 are never accepted by the inequalities (they would contain − the mirror side) and are refined until the discriminant test excludes them, which is guaranteed by D(a, 1) > 0. Validation of the enclosures: on 40 random boxes of relative width 0.5 % to 2 % in the band, 600 random points were evaluated with mpmath at 30 digits; all values of λ3, M, B~, t, nz, ρa, ρz lay inside the affine enclosures (0 violations). − − − Tightness: on a 1 % box at a = 0.30 the enclosure of M was [ 0.90, 0.64] for a true range of about 0.75 ± 0.01, i.e. the method overestimates by roughly 10× the true variation at that box size; the margins of the four inequalities absorb this, which is why the subdivision terminates. 

### **3.2 Results [F]** 

Table 3.1   Subdivision statistics. "Newton fail" boxes were split, not accepted. "failed" is the number of boxes reaching the depth limit 80 without <u>a verdict.</u> 

|region a|boxes|accepted<br>by<br>inequalities|excluded:<br>disc > 0|excluded:<br>c < 0|mirror z≤<br>−1|Newton<br>fail (split)|max<br>depth|narrowest<br>box (rel.)|failed|wall time s|
|---|---|---|---|---|---|---|---|---|---|---|
|[0.02,<br>0.706]|195717|87963|24607|21|0|1054|10|1.53e-03|0|1599|
|[0.706,<br>0.99]|25036|5235|7918|610|0|11215|17|8.56e-04|0|84|



Table 3.2   Rigorous bounds collected over the accepted boxes (each is a sup or inf of the box enclosures, hence a valid bound for the true <u>sup or inf over the region), next to the 25-digit point values.</u> 

|Quantity|region|rigorous bound|point value (25 digits)|margin|
|---|---|---|---|---|
|inf |M| on band|[0.02, 0.706]|≥0.00000|0.039984 at a = 0.02,ρ= 0|see next row|
|sup t<sup>4</sup>|B~| on band|[0.02, 0.706]|≤0.04923|0.011767 at a = 0.617,ρ= 0||NJ| > t<sup>4</sup>|N3| held box by<br>box; the two global<br>bounds are not attained<br>on the same box|
|inf |M| on band|[0.706, 0.7071]|≥0.49813|0.9396 at a = 0.706 on Q||
|sup t<sup>4</sup>|B~| on band|[0.706, 0.7071]|≤0.02711|||
|sup t on band|both|≤0.5005 / 0.5071|0.4993|t = a<sup>2</sup>on Q|
|sup t on C (all boxes withρ ≤<br>0.2)|both|≤0.5005 / 0.6841|0.493 / 0.608||
|sup r<sup>2</sup>on C∩{ρ< 0}|both|≤2.999 / 2.973|0.983 grid,→0.9976 as a→<br>0.02,ρ →0<sup>−</sup>/ 0.334|your r<sup>2</sup>< 3|
|supΞon C∩{ρ< 0}|both|≤3.999 / 3.975|1.983 (grid;→1.998 as a→<br>0.02,ρ →0<sup>−</sup>) / 1.338 at a =<br>0.706|needed: < 4; the box<br>bound near 4 in region II<br>comes from one loose<br>enclosure at a≈0.99<br>near the boundary of C|
|nz(θw> 0)|both|positive on all 166944 + 5271 boxes<br>meeting C∩{ρ ≤0.2}||worst lo/hi ratio 0.13 /<br>0.05|
|NJ(J < 0)|both|negative on all 79000 + 5 band<br>boxes|||



Region II contains only 5 band boxes: the band exists there only for a ∈ [0.706, 1/√2], as a sliver ending on the boundary of C at aπ; every other box meeting C was on the pair-dominant side, as §5 predicts. The run counts 11 215 Newton-test failures, all resolved by splitting (no box reached the depth limit). [O] The rigorous bounds in Table 3.2 are loose by the overestimation factor of the affine arithmetic at the accepted box sizes; they certify the four inequalities, they do not certify the fourth-digit values 0.0400 and 0.0118, which remain 25-digit point evaluations. 

## **4. Dependence on N of the band [F]** 

At any zero, λRN + λ3N = −2 Re λcN ≤ 2|λc|N, with both terms on the left positive (N even, λR, λ3 > 0 real). Hence eNρ(1 + tN) ≤bound 2/(1  2 and ρ ≤ (ln 2)/N, with no dependence on a. At a collision (2.1) gives the sharper e− a<sup>2N</sup> ) is implied and weaker; it would be the right form only if the sign of λ<sup>N</sup> 3<sup>ρ</sup> N = 2/ were unknown. Lower edge: √((1+t<sup>N</sup> )<sup>2</sup> + (r + t<sup>N</sup> r3)<sup>2</sup> ). Yourρ ≥ 0 by §2.3. 

|N|ρmax(N) = (ln 2)/N|your 2/(1−a<sup>2N</sup>) at a = 0.706|tested band|
|---|---|---|---|
|4|0.17329|0.18921|[0, 0.2]|
|6|0.11552|0.11810|⊂[0, 0.2]|
|8|0.08664|0.08712|⊂[0, 0.2]|
|10|0.06931|0.06941|⊂[0, 0.2]|
|12|0.05776|0.05778|⊂[0, 0.2]|
|14|0.04951|0.04951|⊂[0, 0.2]|
|16|0.04332|0.04332|⊂[0, 0.2]|
|18|0.03851|0.03851|⊂[0, 0.2]|
|20|0.03466|0.03466|⊂[0, 0.2]|
|general|(ln 2)/N, decreasing in N|||



So the constant is N0 = 4 with band [0, 0.1733], and the proofs on [0, 0.2] cover every even N ≥ 4. 

## **5. The interval (1/** √ **2, 1): exact argument [F]** 

|Step|Statement|How verified|
|---|---|---|
|5.1|For every a∈(0,1), the fibre Ca= {z∈(−1,0): discµP <<br>0} is a single open interval (zlo(a), zhi(a)) with simple<br>endpoints.|discz(Dfac) = a<sup>52</sup>(a−1)<sup>28</sup>(a+1)<sup>28</sup>(a<sup>4</sup>−4a<sup>3</sup>+10a<sup>2</sup>−4a+1)(a<sup>4</sup>+4a<sup>3</sup>+10a<sup>2</sup>+4a+1)(a<sup>6</sup>+<br>3a<sup>4</sup>+57a<sup>2</sup>+1)<sup>6</sup>; the three non-trivial factors have no real root in (0,1) (the<br>quartics are (a<sup>2</sup> −2a)<sup>2</sup>+ 6a<sup>2</sup> −4a + 1 and the same with a→ −a, both > 0<br>since 6a<sup>2</sup> −4a + 1 has negative discriminant). Dfac(a,−1) > 0, Dfac(a,0) = a<sup>10</sup>><br>0, leading coefficient a<sup>10</sup> ≠0, so the number of roots in (−1,0) is constant on<br>(0,1); Sturm count at a = 7/10, 3/4, 4/5, 9/10, 99/100 gives 2.|
|5.2|C>:=∪a∈(1/√2,1){a} × Cais connected.|union of a continuous family of open intervals over an interval|
|5.3|ρ ≠0 on C>.|ρ= 0 on C forces Q = 0 (Table 1.2, exact), and on Q with a≥1/√2 the pair is<br>real: s<sup>2</sup> −4λR<br>2= 4(2a2−1)z2 ≥0, contradicting (a,z)∈C|
|5.4|ρ< 0 at (a,z) = (4/5,−1/2)∈C>.|Dfac(4/5,−1/2) =−26447391/976562500 < 0 and P(e3/λR<br>2) =<br>628398/244140625 > 0 there; P has a single real root, so this meansλ3<<br>e3/λR<br>2, i.e.λR<br>2< p|
|5.5|Conclusion: on a∈(1/√2, 1), z∈(−1,0), the pair is real<br>orλcdominatesλR; no point hasλRdominant with a<br>non-real pair. Nothing numerical remains on this interval<br>for that statement.|5.1 to 5.4|



What is still needed on (1/(Table 3.1, second row); on (0.99, 1) nothing is proved here. The sliver [0.706, 1/√2, 0.99] is Ξ < 4 and θw ≠ 0 on C (collisions on the pair-dominant side), which route one proved√2], where the band still exists and degenerates into the boundary of C at aπ, is covered by the same run: none of the tested quantities vanishes at the point (aπ, zQ(aπ)) (M = −0.94 there, nz > 0, r → 0), so the subdivision terminated without special treatment. 

## **6. The two tails a** ∈ **(0, 0.02] and a** ∈ **[0.99, 1)** 

Both tails are closed by the same enclosure method, applied to rescaled quantities that are analytic up to and including the endpoint a = 0 or a = 1, so that the box may contain the endpoint. The leading terms at the endpoint are derived by hand and checked symbolically; they are what makes the inequalities visibly true there, and the enclosure supplies the uniform remainder on the whole tail. 

### **6.1 Tail a** → **0: scaling [F]** 

Put b = a<sup>2</sup> , z = −a<sup>3</sup> y and µ = a<sup>3</sup> bν<sup>^</sup> for the real root. Then e1 = a<sup>3</sup> (1 − y − by + b<sup>3</sup> y<sup>2</sup> ), e2 = a<sup>6</sup> y(1−b)(1−by)(1−b<sup>2</sup> y), e3 = a<sup>9</sup> b·c<sup>^</sup> 3 with c<sup>^− b e^− c^</sup> 3<sup>= y3(1−b)3, λ</sup> R<sup>= a3y(1−b), and ν^ is the root of P~(ν^) = b2ν^3</sup> 1<sup>ν^2 + e^</sup> 2<sup>ν^</sup> 3<sup>, which is linear at b = 0 with</sup> root y<sup>2</sup> . All eigenvalues carry the common factor a<sup>3</sup> , so ρ, θ and the ratios M, B~, r, r3, t are functions of (b, y) only; λ3 = a<sup>5</sup> ν<sup>^</sup> carries one more factor b. The physical derivatives convert as ∂a|z = 2a∂b − (3y/a)∂y, ∂z = −a<sup>−3</sup> ∂y; the (3y/a) terms cancel in every Jacobian, so M = 2a M<sup>^</sup> with M<sup>^</sup> = ρb − ρyθb/θy, B~ = 2a(ρ3,b − ρ3,yθb/θy) with ρ3,b = 1/b + ν<sup>^</sup> b<sup>/ν^− p^</sup> b<sup>/(2p^), r = ρ</sup> y<sup>/θ</sup> y<sup>,</sup> and sign(θw) = sign(θy), sign(J) = −sign(ρbn<sup>^</sup> y<sup>−ρ</sup> y<sup>n^</sup> b<sup>) (y reverses the orientation of z). The fold inequality becomes |M^| ></sup> b<sup>3</sup> (ν<sup>^</sup> /λ<sup>^</sup> R<sup>)4|1 + bG|, G = ν^</sup> b<sup>/ν^− p^</sup> b<sup>/(2p^) −ρ</sup> 3,y<sup>θ</sup> b<sup>/θ</sup> y<sup>: the 1/b of ρ</sup> 3,b<sup>is cancelled by b4 from t4.</sup> 

### **6.2 Tail a** → **0: leading terms by hand, verified symbolically [F]** 

|Quantity|b = 0 (exact)|first correction|remark|
|---|---|---|---|
|ν<sup>^</sup>|y<sup>2</sup>|−b y<sup>2</sup>(y<sup>2</sup>−2y+2)|P~(ν<sup>^</sup>) = O(b<sup>2</sup>) checked|
|p<sup>^</sup>= |λc|<sup>2</sup>/a<sup>6</sup>, s<sup>^</sup>|y,   1−y|b y(y<sup>2</sup>−2y−1),−b y(1+y)||
|pair complex|y<sup>2</sup>(−y<sup>2</sup>+6y−1) > 0, i.e. y∈(3−2√2, 3+2√2)||= D<sup>^</sup>(0,y) = y<sup>2</sup>−6y+1 < 0|
|ρ|½ ln y|−b(1−y)<sup>2</sup>/2|band 0≤ ρ ≤0.2 is y∈[1,<br>e<sup>0.4</sup>] + O(b); Q is y = 1 +<br>O(b<sup>2</sup>)|
|θ|arccos((1−y)/(2√y))|−b(y<sup>3</sup>−5y<sup>2</sup>−y+1)/(2√(−y<sup>2</sup>+6y−1))||
|θy|(1+y)/(2y√(−y<sup>2</sup>+6y−1)) > 0||θw> 0; n<sup>^</sup><br>y<sup>(0,y) =−(1+y)</sup>|
|M<sup>^</sup>= M/(2a)|−2y<sup>2</sup>/(1+y)||=−1 at y = 1, matching M<br>=−2a/(1+a<sup>2</sup>) on Q; J < 0<br>with margin 2y<sup>2</sup>in the<br>numerator|
|t<sup>4</sup>|B~|/|M||b<sup>3</sup>y<sup>4</sup>(1 + O(b))||≤3.3·10<sup>−10</sup>for b≤4·10<sup>−4</sup>,<br>y≤1.5|
|r<sup>2</sup>|(−y<sup>2</sup>+6y−1)/(1+y)<sup>2</sup>||increasing on y < 1, = 1 at<br>y = 1;Ξ0= 1 + r0<br>2 ≤2 onρ<br>≤0|



### **6.3 Tail a** → **1: scaling [F]** 

Put σ = √(1−a), z = −1 + σv, µ = σ<sup>2</sup> ν. Then e1/σ<sup>2</sup> , e2/σ<sup>4</sup> , e3/σ<sup>6</sup> and λR/σ<sup>2</sup> = (1−σv)(2−σ<sup>2</sup> ) are polynomials in (σ, v), and the scaled cubic is monic with σ = 0 limit ν<sup>3</sup> − (v<sup>2</sup> −4)ν<sup>2</sup> + 2v<sup>2</sup> ν − 8, whose discriminant is 4(v<sup>8</sup> − 24v<sup>6</sup> + 184v<sup>4</sup> − 672v<sup>2</sup> + 80): the pair is complex for v ∈ (0.35090, 3.80326) at leading order. So C collapses onto the corner z = −1 at the rate √(1−a), which is why the unscaled boxes stalled there. Here ∂z = σ<sup>−1</sup> ∂v, and only v-derivatives enter r, r3 and θv; sign(θw) = sign(nv) (v <u>preserves the orientation of z). No band exists on this tail (§5), so only</u> θ ~~w~~ ≠ 0 and Ξ < 4 are required, on all of C. 

|v (leading order,σ= 0)|0.36|0.5|1|~~w~~<br>2|3|3.5|3.8|
|---|---|---|---|---|---|---|---|
|λ3/σ<sup>2</sup>|1.2275|1.2195|1.1663|0.9068|0.5091|0.3707|0.3109|
|t =λ3/λR|0.614|0.610|0.583|0.453|0.255|0.185|0.155|
|nv|11.3|15.8|33.1|80.6|152.9|208.6|252.6|
|r<sup>2</sup>|4.0e-5|8.1e-4|0.0070|0.0721|0.1926|0.0954|0.0011|
|Ξ|1.304|1.297|1.257|1.178|1.206|1.098|1.002|
|ρ|−0.244|−0.247|−0.270|−0.395|−0.684|−0.843|−0.931|



### **6.4 Exact containment of C on each tail [F]** 

§5.1 gives, for every a ∈ (0,1), exactly two roots of Dfac(a, ·) in (−1, 0), so Ca is the interval between them. With D<sup>^</sup> 1<sup>(a, y) =</sup> Dfac(a, −a<sup>3</sup> y)/a<sup>10</sup> and D<sup>^</sup> 2<sup>(σ, v) = D</sup> fac<sup>(1−σ2, −1+σv)/σ8 (both polynomials), Sturm counts in sympy give: D^</sup> 1<sup>(a, 0.15) > 0,</sup> D<sup>^⊂ {0.15 < y < 6}; and</sup> 1<sup>(a, 6) > 0, D^</sup> 1<sup>(a, 1) < 0 for all a ∈ (0, 1/50] (no roots in the interval, sign at a = 1/100), hence C</sup> a D<sup>^∈ (0, 1/10], hence C⊂ {0.3 < v < 4} for a ∈ [0.99, 1). These two boxes</sup> 2<sup>(σ, 0.3) > 0, D^</sup> 2<sup>(σ, 4) > 0, D^</sup> 2<sup>(σ, 1) < 0 for all σ</sup> a are what the enclosures cover; outside them the pair is real and F > 0. 

### **6.5 Enclosure results on the tails [F]** 

|tail|box|boxes|accepted|excluded<br>(pair real)|Newton<br>(split)|fail<br>max depth|narrowest<br>(rel.)|failed<br>wall s|
|---|---|---|---|---|---|---|---|---|
|a∈(0,<br>0.02]|b∈[0,<br>4·10<sup>−4</sup>], y∈<br>[0.15, 6]|240|232|8|0|0|0.060|0<br>0.8|
|a∈[0.99,<br>1)|σ ∈[0, 0.1],<br>v∈[0.3, 4]|3152|264|1432|1454|10|0.042|0<br>15.7|
|tail|n (sign|ofθw)|J < 0 numerator|fold RHS||Ξ|r<sup>2</sup>|t|
|a∈(0, 0.02]|n<sup>^</sup><br>y <sup>∈ [-</sup><br>on all 2<br>meetin|<sup>2.63, -1.11]</sup><br>32 boxes<br>g C|≥1.386 on the 3<br>band boxes|2<br>≤9.9e-1|0|≤2.713 on 120<br>boxes withρ< 0<br>possible|≤1.713|≤0.0024|
|a∈[0.99, 1)|nv ∈[9.<br>on all 2<br>meetin|3, 291.1]<br>66 boxes<br>g C|not needed (no<br>band)|not need|ed|≤1.702 on all 264<br>boxes meeting C|≤0.683|≤0.6146|



Validation as in §3.1: 480 random points in 40 random tail-1 boxes and 240 points in 36 tail-2 boxes, evaluated in the 2 original variables with mpmath at 30 digits, lie inside the scaled enclosures of ν<sup>^</sup> , M<sup>^</sup> , t<sup>4</sup> B~/(2a), t, r<sup>2</sup> , r3 (0 violations), and the sign conventions (n<sup>^</sup> y<sup>< 0 iff θ</sup> w<sup>> 0, M^ < 0 iff J < 0, n</sup> v<sup>> 0 iff θ</sup> w<sup>> 0) were checked at 160 further points. On tail 2, two</sup> boxes could not exclude ρ ≥ 0 by enclosure alone; §5 settles the sign there exactly, and the two conditions were imposed on 

every box meeting C regardless. 

## **7. Route two [O]** 

Not executed. Route one closed all four inequalities, so the elimination was not needed. For the record, the resultant route would start from num(NJ) and num(2 Ξ − 4) as polynomials in (a, z, µ) of moderate degree, take Resµ with P, and then need the intersections with Q, with λR µ = 1.49183 e3 eliminated against P, and the critical points R = Rz = 0; a resultant of P with a degree-3-in-µ numerator already has degree about 30 in z, so the critical-point resultant is of degree in the thousands in a. It also proves less, since a complex root of P can make the resultant vanish where NJ at the real root does not. 

## **8. What the theorem now says and what is still assumed** 

|Item|Status|
|---|---|
|every real collision with 0 < a < 1, w <−2, even N≥4, is a smooth point of G<br>= 0 (Fa ≠0)|proved, given the two rows below; a∈[0.02, 0.99] by §3,<br>(0, 0.02] and [0.99, 1) by §6, each overlapping at the<br>shared endpoint|
|identification of the definitions in Table 1.2 with those of the 11 September<br>report|[O] assumed; six independent matches|
|independent re-run|not done: no Arb / python-flint in this sandbox and no<br>network; an Arb re-run replaces only the rounding layer<br>(ia.py), the affine layer and remainder formulas (aa.py,<br>tailprover.py) would still be this code, so a genuinely<br>independent check should use a different enclosure<br>method|
|floating-point rigour|[F] IEEE-754 correctly rounded +,−, ×, ÷,√with outward<br>rounding; the 10<sup>−12</sup>multiplicative margins in the two<br>remainder formulas cover about 10<sup>2</sup>roundings, far more<br>than they contain|
|J < 0 (as opposed to J≠0)|proved on the band, a∈[0.02, 0.7071]; only J + t<sup>N</sup>J3 ≠0 is<br>used by the theorem|
|the values 0.0400 and 0.0118|25-digit point values, not certified to that accuracy; the<br>certified statement is Table 3.2|



Files (L2_closure_code/): prover2.py, driver.py (§3), aa.py, ia.py, polys.py, polys2.py, tailprover.py, tp1.py, tp2.py, gen_tails.py, tails_bound.py, lead_check.py (§6), exact_a_large.py (§5), validate.py, validate_tails.py, res_*.json (raw statistics). 

