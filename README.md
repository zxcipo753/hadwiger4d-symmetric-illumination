# Illumination near the half-cube and beyond in dimension four

**Preprint (v1.0.0):** Qian Peng and Peiwei Wu (December 6, 2026)

## Main Results

Let $K = -K \subset \mathbb{R}^4$ be an origin-symmetric convex body (not necessarily a polytope), normalized so that a minimum-volume circumscribed parallelotope is $Q = [-1, 1]^4$, and let $L = \max_{q \in K^\circ} \|q\|_1$ be the maximum $\ell_1$-norm in the polar $P = K^\circ$.

1. **Two-sided uniform illumination bounds including non-polytopes (Theorem 1.1 & Theorem 3.1).**
   - **Low-end neighborhood of the half-cube:** There exists a universal $\delta > 0$ such that every optimal frame with $L \le 2 + \delta$ satisfies $I(K) \le 28$. The underlying compactness proof establishes a closed $L = 2$ theorem allowing one-sided coordinate contacts on relative boundaries of polar contact faces (531,441 signed contact relations across 3,519 orbits / 25,366 cases), showing that the 16 sign directions plus at most 6 opposite pairs always illuminate $K$ (with 6 sharp for fixed sign directions).
   - **High-end adaptive merger bound:** In a centre-preprocessed frame, $L \ge 159/50 = 3.18$ implies $I(K) \le 30$, certified on 1,201 closed parameter cells (2 balanced mergers, 427 single deletions, and 772 tuned replacement lines across 190 choices of line and deleted edge pair) together with a spanning-tree corner perturbation lemma (Lemma 2.1).
   - **Smallest-axis fixed deletion (Corollary 6.1):** For $L \ge 339/100 = 3.39$, the edge pair on any smallest axis of a maximizing polar normal can be deleted while the other 15 lines cover every noncorner boundary point (120 exact leaves).

2. **Sharp subclass and golden-ratio bounds (Sections 4, 5, 8, 9).**
   - **Single-candidate and third-coordinate bounds (Theorem 4.2 & Corollary 4.3):** For $L > 2$, if three absolute coordinates of a polar point satisfy $p_3 \ge (L-1)/2$ (in particular when an $\ell_1$-maximizer has a unique exterior edge $L - 2|p_d| > 1$) or $p_3 \ge 17/20$, the remaining axis edge pair is deletable and $I(K) \le 30$.
   - **Golden-ratio 28/26 bounds (Theorem 5.1 & Proposition 5.2):** With $r_0 = (5 + \sqrt{5})/10$, $p_4 \ge r_0$ gives $I(K) \le 28$, and $p_4 \ge r_0$ with $\sum |p_i| - 2\max |p_i| \ge 2r_0$ (in particular $L \ge 3 + r_0$) gives $I(K) \le 26$; explicit two-edge-pair mergers reach $p_4 \ge 69/100$.
   - **Five-coordinate 15-line construction (Proposition 8.1):** $p_3 p_4 > 5/6$ gives $I(K) \le 30$ (sharp constant $5/6$).
   - **Saturated dark edges and fixed diagonals (Theorem 9.1 & Proposition 9.2):** At most 6 antipodal edge-midpoint pairs can be missed by all 16 sign directions (sharp), illuminated by 3 extra pairs when coordinate rows are extreme (sharp), 4 in any optimal frame (sharp), or simultaneous perturbation of all 8 diagonal lines.

3. **Exact obstructions and finite reduction of the remaining gap (Sections 3, 7, 10).**
   - **Sign-diagonal shortcut barrier (Example 3.2):** For every $2 < L \le 17/8$, all 16 unmodified sign directions miss even an axis centre.
   - **Prescribed two-edge merger obstruction (Proposition 7.2):** For every $2 < L \le 2.1$, an explicit body has two prescribed exterior edge pairs that share no replacement line (at $L = 2.1$, exactly 90 of 91 choices succeed).
   - **Single-maximal-normal deletion obstruction (Proposition 7.3):** At $L = 17/8$ and throughout $2 < L \le 101/50$, unique-frame, unique-maximizer bodies have strictly exclusive boundary points on every exterior edge indicated by the maximizing normal.
   - **Caratheodory finite reduction (Proposition 10.1):** Any failure of a common oriented replacement line for the two smallest-axis exterior edges is witnessed by at most 5 active normals and a centre-preprocessed polytope with at most 156 pairs of polar generators.

## Repository Contents

- [`paper/main.tex`](paper/main.tex) and [`paper/main.pdf`](paper/main.pdf) - AMS LaTeX source and compiled PDF manuscript (21 pages).
- [`verification/verify_all.py`](verification/verify_all.py) - standalone Python 3 standard-library verifier checking all signed contact orbits, exact rational parameter subdivisions, Bernstein sign certificates, determinant bounds, and vertex incidences (peak RSS < 30 MiB).
- [`CITATION.cff`](CITATION.cff), [`.zenodo.json`](.zenodo.json), and [`LICENSE`](LICENSE) - citation, archive metadata, and CC-BY-4.0 license.

## Reproduction

Compile the manuscript with Tectonic (or standard `pdflatex`):

```bash
tectonic -X compile paper/main.tex
```

Run the standalone verification suite (Python 3 standard library only):

```bash
cd verification && python3 -B verify_all.py
```

## Author Contributions and Use of AI

Qian Peng and Peiwei Wu conceived the research program, posed the four-dimensional centrally symmetric illumination bound problem, directed the proof strategy, and take full responsibility for the mathematical content of the paper. AI assistants (Codex and Antigravity) contributed substantially to proof exploration, verification scripting, and manuscript drafting.
