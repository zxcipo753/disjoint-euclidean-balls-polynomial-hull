# Disjoint Euclidean balls whose polynomial hull gains interior

Peiwei Wu and Qian Peng  
December 26, 2026, expanded December 27, 2026  
[Correspondence with Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Paper](main.pdf) · [LaTeX](main.tex) · [Merger checks](verify.py) · [Unit-ball checks and generator](verify_congruent.py) · [Lean 4 archive](KallinDisjointBalls_L124_verified.tar.gz)

## Unit balls at arbitrary separation

**Theorem 9.** Given any $\Lambda>0$, one finite list of centers in $\mathbb C^2$ works in every $\mathbb C^n$ with $n\ge2$ by appending zeros. For the union $K$ of the closed Euclidean unit balls,

$$
|c_i-c_j|>\max\{\Lambda,2\}\quad(i\ne j),\qquad
\overline B_n(0,1/2)\subset\widehat K\setminus K .
$$

Choose the centers on a single sphere about the origin, or choose all real coordinates in $\frac18\mathbb Z$. The number of balls depends on the required separation. The construction leaves the minimum number and the four-ball case undecided.

**Theorem 10.** For the explicit parameters in Sections 7–9, all center distances exceed 128. The spherical list has center norm $2^{1559}$. Each center of the rational list is less than $1/4$ from its spherical counterpart. In either case

$$
\overline B_2(0,2^{1558})\times \overline B_{n-2}(0,1/2)
\subset \widehat K\setminus K .
$$

Omit the second factor for $n=2$. For $n>2$ the hull lies in the slab $\lVert y\rVert\le1$ in the extra coordinates. The large radius applies only to the first two complex coordinates.

## Two constructions

Sections 2–4 use a sheared periodic potential to localize polynomial maxima on the boundary of a deformed ball in $\mathbb C^2$. Sections 5–6 merge overlapping covering balls. This proves Theorem 1 with possibly different radii. Proposition 7 bounds the hull of the resulting unscaled family in the extra coordinates, with lower and upper radii $2^{-1050}$ and $2^{-1027}$. Corollary 8 scales every center and radius by $2^{1049}$.

Sections 7–9 change the scales and translate the potential in each chart before defining the domain. The phase rule separates all retained centers without mergers. In the explicit construction two centers whose unshifted balls intersect become exactly 8,192 units apart after translation, dilation and rounding.

## Exact arithmetic and individual centers

Both scripts require Python 3.8 or later with assertions enabled and use only the standard library. Run them from this directory.

```sh
python3 -I -B -S verify.py
python3 -I -B -S verify_congruent.py
```

The first checks the algebra and scalar bounds for the merger construction. The second checks the determinant identities, phase rule, scale inequalities, rounding and slice margins for Theorem 10. It also tests 640 neighboring-block constraints and 36 distances between nine sample centers. The Lean proofs cover all indices and arbitrary $\Lambda$. Neither program enumerates the full family or the Fourier series.

To compute a single center from the rational list, supply the seven integers $m_1,m_2,m_3,m_4,k,\ell,j$. The symbol `Z` stands for $2^{1024}$. For example,

```sh
python3 -I -B -S verify_congruent.py --index Z 0 1 0 0 0 0
```

The program prints the phase, the sheared triple and the four integers $8c$ in the order $(\Re z_1,\Im z_1,\Re z_2,\Im z_2)$. Divide those integers by eight, append zeros for additional coordinates, and use radius one. Invalid chart or cap indices are rejected. The sixteen parity classes give recursion depth at most 15. Counting predecessor offsets by class gives at most 5,097 distinct blocks for any query.

## Lean 4 verification

The [companion archive](KallinDisjointBalls_L124_verified.tar.gz) contains proofs of all twelve numbered results under their stated hypotheses. The proofs construct the potential, covers and phases and establish the analytic estimates within Lean. They use no output from the Python programs. The adjacent-chart calculation in Section 7 is an unnumbered illustration outside this count.

| Result | Lean declaration | What it proves |
| --- | --- | --- |
| Theorem 1 | `Kallin.theorem1` | Strict separation, distance from zero greater than $1/2$ and the closed half-ball in the hull |
| Lemma 2 | `Kallin.Boundary.lemma2` | Boundary maximum test for a regular sublevel set |
| Lemma 3 | `Kallin.Boundary.lemma3` | Lattice separation, periodic potential, derivative bounds and horizontal Laplacian estimate |
| Proposition 4 | `Kallin.Boundary.proposition4` | Regular boundary, negative trace off the exceptional set and hull inclusion for every compact cover |
| Lemma 5 | `Kallin.Boundary.lemma5` | Every exceptional point lies within $5\tau s$ of a retained center |
| Lemma 6 | `Kallin.lemma6` | At most $M$ original indices per ball at every stage, for every legal merger order |
| Proposition 7 | `Kallin.proposition7` | Product and slab bounds for the specified merged family |
| Corollary 8 | `Kallin.corollary8` | Hull and distance identities, separation and half-ball inclusion after dilation |
| Theorem 9 | `Kallin.theorem9` | Spherical and eighth-grid lists chosen for each separation bound before the dimension is specified |
| Theorem 10 | `Kallin.theorem10` | Both lists on the prescribed index set, separation above 128, product inclusion and exact spherical distance |
| Lemma 11 | `Kallin.lemma11` | Lift separation above $192R$ for distinct retained indices |
| Lemma 12 | `Kallin.Boundary.lemma12` | Global hull inclusions for the translated potential and a lift within $R/2$ of every exceptional point |

Two further results explain what the construction gives and why the number of balls must grow. `Kallin.congruent_counterexample` supplies unit balls in each dimension $n\ge2$ and an analytic disk whose image, including its boundary, lies in $\widehat K\setminus K$. For $N$ unit balls, `Kallin.fixed_count` proves polynomial convexity whenever all center distances exceed $2(N-1)$. Each list in Theorem 10 therefore has at least 66 entries.

### Checking the archive

The recorded run used Lean 4.35.0 and Mathlib revision `56a005855ea17e0b0958f73ec801ae140b0a1679`. The 60 project modules contain 498 theorems. Both `leanchecker` and `nanoda_bin` accepted the same export of 39,415 declarations including dependencies. The only axioms are `propext`, `Classical.choice` and `Quot.sound`. The project uses no `sorry`, `admit` or `native_decide`.

Extract the archive in a fresh directory and run the following offline checks with Python 3.

```sh
tar -xzf KallinDisjointBalls_L124_verified.tar.gz
cd KallinDisjointBalls_L124
shasum -a 256 -c SHA256SUMS.txt
python3 -I -B -S check_bundle.py --inspect-export
```

These commands verify file hashes, stored checker reports, axiom dependencies and the declaration inventory without running a new kernel replay. Inside the archive, `SCOPE.md` explains the correspondence with the paper and `verification/headlines.log` gives the formal statements. The archived `reference/main.tex` is the exact source used in the recorded verification. The accompanying manuscript updates the abstract, introduction, Section 10 and disclosure. All twelve numbered statements are byte-for-byte unchanged.

## Build and license

From the directory containing `main.tex`, run `tectonic -X compile main.tex`. The source includes the figure and bibliography. The [MIT license](LICENSE) covers the authors' manuscript and companion code.
