# Folds of the Yang–Lee zero variety of the antiferromagnetic Ising model

> **Programs for the paper.** The folder [`cmp_checks/`](cmp_checks) contains the programs that check the
> formulas and produce the figures and numerical values of *Collisions of Lee–Yang zeros in the Ising
> antiferromagnet on coupled chains* (C.-F. Kam). Its `README.txt` lists the statement that each program checks.
> The manuscript (PDF, LaTeX source and figures) is in [`paper/`](paper).
> The rest of this repository is the earlier working archive described below.

Working archive for an ongoing project on the zeros of the antiferromagnetic Ising
partition function on cylinders `C_N × P_L`. Scripts, reports, logs and data, kept in the
state they were produced rather than tidied afterwards.

## The problem

Yang and Lee proved in 1952 that the zeros of the ferromagnetic partition function lie on
the unit circle. Their argument for why the zeros never collide as the coupling varies was
physical intuition, and it took thirty years for Nishimori and Griffiths to make it
rigorous. That proof runs on positivity.

On the antiferromagnetic side none of it is available. The zeros leave the circle, most go
complex, and the intuition has had no mechanism behind it since.

What replaces it is geometric. The zeros form a variety over the coupling axis, and a
collision of two real zeros is a degeneracy of that projection. **Conjecture B**: every
such degeneracy is a fold, never a cusp, a node, or a triple meeting.

## Status

| | |
|---|---|
| Width two | **Closed, unconditionally**, every even `N ≥ 4`, every `a ∈ (0,1)`, with an interval-and-affine-arithmetic verifier |
| Conjecture A (escape of zeros) | **Proved**, through the failure of a Newton inequality at index `k = α−1` |
| Width four, far branch | Open, but the width-two pipeline transfers: gap ratio ≤ 0.49, truncation decided for `N ≥ 8` |
| Width four, near branch | Obstructed. A second conjugate pair sits within eleven percent of the leading modulus across `a ∈ [0.36, 0.63]` |
| Width four, corner `T*` | Reduces to an arithmetic statement: whether a sequence of real `N*` avoids the even integers |

Supporting results along the way: a Newton-polygon theorem identifying the maximisers at
zero temperature as independent sets; edge transfer matrices that reproduce the hard-square
entropy constant to fifteen digits from the Ising side; a claw criterion separating the
regimes through Chudnovsky–Seymour; a Clifford-point calculation realising the
Pendavingh–Vertigan criterion explicitly on the lattice; mod-p certificates for eighteen
pairs `(L,N)`; and a measurement protocol under which the count of coherence zeros drops
from eight to four as a fold is crossed.

## How this archive is organised, and why

The work is done with frontier models writing the numerics and me verifying the output, so
the archive is arranged to make the provenance of every number legible.

```
kam_scripts/      scripts I wrote and ran, all verified here
fable_reports/    reports delivered by model sessions, as delivered, not re-typeset
fable_code/       code from those sessions, including the width-two closure prover
L4_session/       the width-four near-branch and corner session: report, code, logs
ARCHIVE_NOTES.md  the original per-directory index
```

Sources are kept separate on purpose. Conventions are written out explicitly at the top of
each report, including sign conventions that differ between sessions, because that is where
reproduction fails first.

**Tagging.** Every claim in the reports carries two marks. One says whether it is verifiable
from a named source or from recomputation (`[F]`), or whether it is a judgement (`[O]`). The
other says whether the number was computed in that session, read from an opened source,
recalled, or supplied by me. The second exists because recall is where models fail quietly.

**What is not here.** Each report ends with a section listing what was not done. The scripts
from the first width-four session were lost in a sandbox reset and were never delivered;
they are named in `L4_session/README.md`. `corner_viol.npz` (200 MB) is omitted and
regenerable from `corner_viol.py`.

## Verification

- Transfer matrix traces matched against brute-force enumeration over all `2^(LN)` spin
  configurations in exact integers, at five points including `(4,4)` with 65536
  configurations and `(3,6)` with 262144.
- Sector factorisation verified exactly at three rational points; irreducibility at a
  specialisation gives generic irreducibility.
- Discriminant claims carry mod-p certificates (`p = 2^61 − 1`) for eighteen pairs `(L,N)`.
- Finite differences computed at two step sizes; only agreeing digits are used.
- The width-two closure is certified by interval and affine arithmetic: 600 sample points,
  no violations (`fable_code/L2_closure_code.zip`).
- Independent reconstruction: a later session held none of the earlier code, rebuilt the
  width-four transfer matrix, sector polynomials and every derived quantity from scratch,
  and agreed with the earlier values to all quoted digits — correcting one of them, a phase
  at the triple point carried forward from a double-precision root where 130 digits were
  needed (`L4_session/`).
- PSLQ found no integer relation among the two corner phases; an exact-rational LLL
  certificate rules one out below `6.7 × 10^35`. This is a bound, not an irrationality
  proof, and is tagged as such.

## Reading order

Start with `L4_session/L4_near_branch_corner_report.pdf` if you want to see how the work is
actually done. Start with `fable_reports/L2_fold_closure.pdf` if you want the one part that
is finished.

## Contact

Chon-Fai Kam — dubussygauss@gmail.com —
[Google Scholar](https://scholar.google.com/citations?user=38TPAxMAAAAJ)
