> **Moved.** This artifact is now maintained in [`Matthew-Eucaristo/math-problems`](https://github.com/Matthew-Eucaristo/math-problems/tree/main/problems/threshold-distance-two-level-inertia). This repository is retained as a read-only historical snapshot; corrections, verification updates, issues, and pull requests should use the consolidated repository.

# Positive Distance Eigenvalues of Two-Level Threshold Graphs

Complete analytic resolution of **Conjecture `conj:h2`** (the $h = 2$ case of Problem 1) from Dionatan R. Schmidt and Fernando C. Tura, *The inertia of the distance matrix of threshold graphs* ([arXiv:2612.02794](https://arxiv.org/abs/2612.02794), December 2026).

## Main Result

**Theorem.** A connected two-level threshold graph $G = G(0^{t_1} 1^{s_1} 0^{t_2} 1^{s_2})$ ($t_1, s_1, t_2, s_2 \ge 1$) has at least two positive distance eigenvalues ($i_+(D(G)) \ge 2$) if and only if its signature $(t_1, s_1, t_2, s_2)$ dominates entrywise at least one of the 15 minimal signatures:
$$
\begin{array}{lllll}
(1,1,1,9), & (1,1,2,4), & (1,1,3,3), & (1,2,1,7), & (1,3,1,6),\\
(1,5,1,5), & (2,1,1,5), & (3,1,1,3), & (3,3,1,1), & (4,2,1,1),\\
(5,1,1,2), & (5,1,5,1), & (6,1,3,1), & (7,1,2,1), & (9,1,1,1).
\end{array}
$$

## Proof Idea

1. **Reduced pencil monotonicity at $\infty$.** By Theorem 2.2 (Reduction) and Remark 2.5 of Schmidt–Tura, $i_+(D(G)) = i_+(T(0; t_1, s_1, t_2, s_2))$ where $T(0)$ is a $4 \times 4$ symmetric tridiagonal matrix whose quadratic form is
   $$x^\top T(0) x = x_1^2 - x_2^2 + x_3^2 + x_4^2 - \frac{2}{t_1}x_1^2 - \frac{1}{s_1}(x_2 - x_1)^2 - \frac{2}{t_2}(x_3 - x_2)^2 - \frac{1}{s_2}(x_4 - x_3)^2.$$
   This matrix is positive-semidefinite monotone increasing on the compactified poset $(\mathbb{Z}_{\ge 1} \cup \{\infty\})^4$ (with $1/\infty := 0$). By Courant–Fischer, $i_+(T(0; u)) \le i_+(T(0; v))$ whenever $u \le v$ entrywise, even when $v$ has infinite coordinates.
2. **Alexander dual (10-line case split).** Every signature in $\mathbb{Z}_{\ge 1}^4$ avoiding all 15 minimal tuples is dominated entrywise by one of 11 maximal boxes in $(\mathbb{Z}_{\ge 1} \cup \{\infty\})^4$, which reduce to 6 boxes up to reversal symmetry $(t_1, s_1, t_2, s_2) \leftrightarrow (s_2, t_2, s_1, t_1)$:
   $$(1,1,1,8),\quad (1,2,1,6),\quad (1,4,1,5),\quad (2,\infty,1,4),\quad (2,\infty,2,3),\quad (2,\infty,\infty,2).$$
3. **Exact $4 \times 4$ inertia at the 6 limiting points.** Exact congruence diagonalization of $T(0)$ gives $\mathrm{In}(T(0)) = (1, 1, 2)$ at the three finite points and $\mathrm{In}(T(0)) = (1, 2, 1)$ at the three infinite limiting points. Hence $i_+(T(0)) = 1$ at all 6 maximal points, forcing $i_+(D(G)) = 1$ for every avoiding signature.

## Files

- `proof.tex`: Complete self-contained LaTeX proof.
- `verify.py`: Independent exact rational verifier (checks all 15 minimal signatures, their immediate predecessors, the Alexander dual decomposition, exact $4 \times 4$ inertia at all 11 maximal limiting points, and cross-checks directly against full distance matrices $D(G)$ for small orders).
- `test_verify.py`: Unit tests.

## Verification

```bash
python3 -W error verify.py
python3 -W error -m unittest
```
