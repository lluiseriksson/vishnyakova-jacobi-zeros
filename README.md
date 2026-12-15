# Resolution of Vishnyakova's Conjecture on Real Zeros of Truncated Jacobi Theta Series

**Author:** Lluis Eriksson

This repository contains the LaTeX manuscript, PDF, and five independent verification layers for the paper:

> **Resolution of Vishnyakova's Conjecture on Real Zeros of Truncated Jacobi Theta Series, Mod-4 Axial Zeros, Modular Asymptotics, and the Critical Exponent $\beta_c = 1$**

## Summary of Main Results

Consider the truncated Jacobi triple-product polynomials
$$p_n(z) := \sum_{k=0}^{n} (-1)^k (2k+1)\, z^{k(k+1)} = q_n(z^2), \qquad q_n(x) := \sum_{k=0}^{n} (-1)^k (2k+1)\, x^{k(k+1)/2}.$$

1. **Theorem 1 (Resolution of Vishnyakova's AIM 2011 Conjecture 8.1 and Strict Monotonicity):**
   - For every even $n = 2m \ge 0$, $p_{2m}(z) > 0$ for all $z \in \mathbb{R}$ ($0$ real zeros).
   - For every odd $n = 2m+1 \ge 1$, $p_{2m+1}(z)$ has exactly $2$ real zeros $\pm \sqrt{x_{2m+1}}$, both simple, with $x_{2m+1} \in (0, 1)$ and $q'_{2m+1}(x_{2m+1}) < 0$.
   - The positive zeros are strictly increasing: $\frac{1}{3} = x_1 < x_3 < x_5 < \cdots < 1$ with $\lim_{m \to \infty} x_{2m+1} = 1$.

2. **Theorem 2 (Jacobi Modular Asymptotics):**
   With $N := n + \frac{3}{2}$, the odd-index zero satisfies
   $$t_{2m+1} := -\log x_{2m+1} = \frac{\pi}{N} - \frac{\log(2N) + 2\log(1 + e^{-\pi})}{2 N^2} + O\!\left(\frac{(\log N)^2}{N^3}\right),$$
   and the even-index global minimum $m_{2m} := \min_{z \in \mathbb{R}} p_{2m}(z)$ decays exponentially as
   $$m_{2m} = \frac{2^{9/4}}{\sqrt{1 + e^{-\pi}}}\, N^{5/4}\, e^{-\pi N/2}\!\left(1 + O\!\left(\frac{(\log N)^2}{N}\right)\right).$$

3. **Theorem 3 (Mod-4 Classification of Purely Imaginary Zeros and Two-Scale Asymptotics):**
   Every purely imaginary zero of $p_n(z)$ lies in $(-i, i)$ and is simple. For $n \ge 4$, the exact count of purely imaginary zeros is $(4, 0, 2, 2)$ for $n \equiv (0, 1, 2, 3) \pmod 4$ respectively (and $0$ for $n = 0, 1$; $2$ for $n = 2, 3$). The $n \equiv 0 \pmod 4$ roots exhibit a two-scale separation between a modular scale $s_{4m}^{(1)} \sim \frac{\pi}{2N}$ and a polynomial scale $s_{4m}^{(2)} = \frac{1}{n^2} - \frac{2}{n^3} + O(n^{-4})$ governed by the continuum scaling limit $\lim_{m \to \infty} p_{4m}(i e^{-\alpha/(32m^2)}) = (1 - \alpha) e^{-\alpha/2}$, certified via an exact fourth-order periodic Peano kernel.

4. **Theorem 4 (Critical Modular Exponent $\beta_c = 1$ and Limiting Minimum Trichotomy):**
   For $p_n^{(\beta)}(z) := \sum_{k=0}^{n} (-1)^k (2k+1)^\beta z^{k(k+1)}$ ($\beta \in \mathbb{R}$),
   $$p_{2m}^{(\beta)}(z) > 0 \quad \text{for all } m \ge 0 \text{ and } z \in \mathbb{R} \iff \beta \le 1,$$
   with $\lim_{m \to \infty} \min_{z \in \mathbb{R}} p_{2m}^{(\beta)}(z) = \beta_{\mathrm{Dir}}(-\beta) > 0$ for every $\beta < 1$ (exponential collapse at $\beta_c = 1$ where $\beta_{\mathrm{Dir}}(-1) = 0$, and sign change for every $\beta > 1$).

## Verification Layers

| Layer | File | What it certifies |
|---|---|---|
| (a) Zero-float exact $\mathbb{Q}$ | `verify/verify_zero_float.py` | Strict AST `(0, 0, 0)` (zero float literals/calls/imports): exact integer Vincent-Descartes root isolation for $q_n, r_n$ ($n = 1 \dots 12$), exact rational interval bounds for $C_4 < 15$, $D_4 < 28$, Peano cutoffs $(16, 14)$, modular bounds, supercritical witness $-529/729$, and cross-check against `paper/main.tex`. |
| (b) 50-120 digit `mpmath` | `verify/hp_check.py` | High-precision verification of modular identities ($< 10^{-100}$), odd roots and even minima up to $n = 121$, mod-4 imaginary zeros and two-scale asymptotics, and heat-kernel / Dirichlet beta identities ($< 10^{-40}$). |
| (c) Pytest + negative controls | `tests/test_verification.py` | Strict `pytest -W error` test suite with adversarial negative controls (AST float injection, double-root rejection, supercritical $\beta = 2$ sign changes). |
| (d) Lean 4.36.0 (`Init`-only) | `lean/Main.lean`, `lean/AuditAxioms.lean` | 20 constructive supporting algebraic and combinatorial lemmas covering increasing-head/valley positivity, mod-4 values at $1$, the Lemma 4.1 second-difference identity, threshold/cancellation inequalities, Peano cutoffs, and supercritical rational witnesses; `-DwarningAsError=true`, axioms strictly inside `{propext, Quot.sound}`. |
| (e) LaTeX manuscript | `paper/main.tex`, `paper/main.pdf` | Self-contained 20-page manuscript compiling with zero warnings, zero overfull/underfull boxes, and verified constant consistency. |

## Reproducing Locally

```bash
# Layer (a): Zero-float exact rational verification + TeX cross-check
python verify/verify_zero_float.py --check-tex paper/main.tex

# Layer (b): High-precision mpmath verification
python verify/hp_check.py

# Layer (c): Pytest suite with adversarial negative controls
pytest -W error

# Layer (d): Lean 4.36.0 Init-only formal verification and axiom audit
cd lean && lake build && lake env lean AuditAxioms.lean

# Layer (e): LaTeX manuscript compilation
cd paper && pdflatex -interaction=nonstopmode -halt-on-error main.tex
```

## License

MIT License. See [LICENSE](LICENSE).
