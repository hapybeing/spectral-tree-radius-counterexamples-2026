# Refuting Two Spectral Radius–Tree Radius Conjectures via Complete D-ary Trees

This repository contains the LaTeX manuscript and independent exact symbolic + full-graph sparse verification suite for:

**Gaurang Kumar**, *Refuting Two Spectral Radius–Tree Radius Conjectures via Complete $D$-ary Trees* (December 2026).

## Main Results

We refute two open spectral graph theory conjectures listed in Table 1 of Tristan Cazenave's December 5, 2026 paper (*Lemmas and Conjectures in Spectral Graph Theory*, `arXiv:2611.03879v2`):

1. **Row 38:** $\operatorname{rk}(\mathcal{L}) \le \lambda_1^{2+\operatorname{rad}}$
   - Disproved by $T(26,26,26,26)$ ($n = 475{,}255$, $\operatorname{rad} = 4$, $\lambda_1 = \sqrt{78}$, $78^3 = 474{,}552 < 475{,}254$, margin $+702$) and $T(31,15,16,31)$ ($n = 238{,}577$, $\operatorname{rad} = 4$, $\lambda_1 = \sqrt{62}$, $62^3 = 238{,}328 < 238{,}576$, margin $+248$).
   - Infinite family: complete $D$-ary trees $T_{D,r}$ for every fixed radius $r \ge 3$, with $\operatorname{rk}(\mathcal{L})/\lambda_1^{2+r} = \Omega(D^{r/2-1}) \to \infty$.

2. **Row 39:** $R \le \lambda_1^{1+\operatorname{rad}}$
   - Disproved by $T(16,16,16,16)$ ($n = 69{,}905$, $\operatorname{rad} = 4$, $\lambda_1 = 4\sqrt{3}$, $R = 256 + 65{,}540/\sqrt{17} \approx 16{,}151.7849 > 15{,}962.5802 = 9{,}216\sqrt{3}$, margin $+189.2046$) and $T(22,11,16,11)$ ($n = 46{,}729$, margin $+31.4894$).
   - Infinite family: complete $D$-ary trees $T_{D,r}$ for every fixed radius $r \ge 3$, with $R/\lambda_1^{1+r} = \Omega(D^{r/2-1}) \to \infty$.

## Verification

```bash
python3 verify_spectral.py
```

Requires `sympy`, `numpy`, and `scipy`. The script verifies all four counterexamples both symbolically (exact quotient characteristic polynomials, exact Perron–Frobenius eigenvectors, exact Randić indices) and on the full vertex-by-vertex sparse adjacency matrix (connectivity, tree edge count, 2-BFS diameter/radius, eigenvector residual $< 10^{-13}$, and direct edge-by-edge Randić summation).

## Files

- `spectral_tree_radius_counterexamples_2026.tex` — Self-contained `amsart` manuscript.
- `verify_spectral.py` — Independent symbolic and full-graph sparse verification suite.
- `CITATION.cff` — Citation metadata.
- `LICENSE` — MIT License.
