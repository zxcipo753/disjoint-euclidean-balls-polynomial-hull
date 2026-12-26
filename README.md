# Disjoint Euclidean balls whose polynomial hull gains interior

Peiwei Wu and Qian Peng · December 26, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Exact checks](verify.py) · [Citation](CITATION.cff)

For each $n\ge 2$, the paper constructs a finite union $K$ of closed Euclidean balls in $\mathbb C^n$ such that

$$
|c_i-c_j|>r_i+r_j\quad(i\ne j),\qquad
\operatorname{dist}(0,K)>\tfrac12,\qquad
\overline B_n(0,\tfrac12)\subset\widehat K.
$$

The radii are positive and may differ. This gives a negative answer to the unrestricted finite-union question. The least number of balls is unknown. In particular, the construction leaves the four-ball problem open.

## Reading the construction

Sections 2–4 locate a set of boundary patches on which every polynomial attains its maximum modulus over a deformed ball in two complex dimensions. Section 5 covers these patches by round balls. A count of the nearby charts bounds the size of every merger, even when different charts give the same starting center.

In Section 6 the initial lift to higher dimensions has a specific limitation. Its hull contains the product of the radius-$1/2$ ball in the first two coordinates and the radius-$2^{-1050}$ ball in the remaining coordinates. It lies in the slab $|y|\le 2^{-1027}$. Corollary 8 scales **both the centers and the radii** by $2^{1049}$ to obtain the stated common radius. In dimension two no scaling is needed.

## Reproduce the checks

Run the following from the directory containing this file. The verifier uses only the Python 3 standard library and requires assertions to be enabled.

```sh
OMP_NUM_THREADS=1 python3 -I -B -S verify.py
```

The checks use integers and exact fractions. They cover the frame and trace identities, the shear and frequency bounds, cutoff estimates, the spherical lift, merger constants and the final dilation. The upper bound for the real tangential trace of the defining Hessian away from the patches is $-1006632933/134217728$.

The ball family is specified by finite formulas. The script neither enumerates that family nor samples the Fourier sum. The maximum principle, analytic estimates, geometric induction and slice argument are proved in the paper. The script checks their algebraic and numerical inputs.

## Build and integrity

Check the distributed files before rebuilding. The manifest covers the other seven files, including the hidden metadata file.

```sh
shasum -a 256 -c SHA256SUMS.txt
```

The paper is self-contained in a single TeX source. The figure and bibliography are embedded. To compile a separate copy with Tectonic, run

```sh
mkdir -p build
tectonic --keep-logs --outdir build main.tex
```

The [MIT license](LICENSE) covers the manuscript and companion code.


## Lean 4 Formalization Archive (`v1.1.0`)

The verified Lean 4 companion archive `KallinDisjointBalls_L77_4K_verified.tar.gz` proves Theorem 1 (`Kallin.disjoint_balls`) and the negative answer to Bishop's finite-ball polynomial convexity conjecture (`Kallin.negative_answer`) unconditionally for every complex dimension $n \ge 2$ under standard axioms only (`propext`, `Classical.choice`, `Quot.sound`), independently checked across Lean 4 (`lake --wfail build`), `leanchecker`, `leanchecker-paranoid`, and `nanoda_bin`. The quantitative bounds and specific dilation constants of Proposition 7 and Corollary 8 remain analytic alongside `verify.py`.
