# Disjoint Euclidean balls whose polynomial hull gains interior

Peiwei Wu and Qian Peng  
December 26, 2026, expanded December 27, 2026  
[Correspondence with Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Paper](main.pdf) · [LaTeX](main.tex) · [Merger checks](verify.py) · [Unit-ball checks and generator](verify_congruent.py) · [Lean 4 archive](KallinDisjointBalls_L84B_4K_verified.tar.gz)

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

The first checks the algebra and scalar bounds for the merger construction. The second checks the determinant identities, phase rule, scale inequalities, rounding and slice margins for Theorem 10. It also tests 640 neighboring-block constraints and 36 distances between nine sample centers. The proof for all indices and the argument for arbitrary $\Lambda$ are analytic. Neither program enumerates the full family or the Fourier series.

To compute a single center from the rational list, supply the seven integers $m_1,m_2,m_3,m_4,k,\ell,j$. The symbol `Z` stands for $2^{1024}$. For example,

```sh
python3 -I -B -S verify_congruent.py --index Z 0 1 0 0 0 0
```

The program prints the phase, the sheared triple and the four integers $8c$ in the order $(\Re z_1,\Im z_1,\Re z_2,\Im z_2)$. Divide those integers by eight, append zeros for additional coordinates, and use radius one. Invalid chart or cap indices are rejected. The sixteen parity classes give recursion depth at most 15. Counting predecessor offsets by class gives at most 5,097 distinct blocks for any query.

## Lean 4 verification

The [companion archive](KallinDisjointBalls_L84B_4K_verified.tar.gz) contains the 31 Lean project modules, the dependency lockfile, the compressed proof export, recorded verification results and instructions for replay. It uses Lean 4.35.0 and Mathlib revision `56a005855ea17e0b0958f73ec801ae140b0a1679`. The 392 explicitly named project declarations expand to 37,442 declarations including dependencies. The four results use only `propext`, `Classical.choice` and `Quot.sound`.

| Result | Export | Scope |
| --- | --- | --- |
| Theorem 1 | `Kallin.disjoint_balls` | Strict separation, distance from zero and the entire closed half-ball in the hull for every $n\ge2$ |
| Negative answer | `Kallin.negative_answer` | Refutation of universal polynomial convexity for finite disjoint families with positive radii |
| Proposition 7 | `Kallin.proposition7` | Both the product and slab inclusions for the specified merged family |
| Corollary 8 | `Kallin.corollary8` | Dilation of this same family, hull covariance, distance, gaps and the closed half-ball |

The formal proof of the quantitative lower bound uses a local graph maximum argument. Section 10 explains the relation to the global cutoff proof. The unit-ball theorems, the local phase rule and the rational construction are outside the Lean export.

To check the archive, extract it into a fresh directory and run the following commands. The receipt check uses Python and the `zstd` executable. It verifies recorded results and file identities. The archive README gives separate commands for kernel replay and a fresh build.

```sh
tar -xzf KallinDisjointBalls_L84B_4K_verified.tar.gz
cd KallinDisjointBalls_L84B
shasum -a 256 -c SHA256SUMS.txt
python3 -I -B -S verification/check_receipts.py ../main.tex
```

## Build and license

From the directory containing `main.tex`, run `tectonic -X compile main.tex`. The source includes the figure and bibliography. The [MIT license](LICENSE) covers the authors' manuscript and companion code.
