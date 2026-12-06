# Illumination near the half-cube and beyond in dimension four

**Version 2.0.0** (December 6, 2026)

**Authors:** Qian Peng (`qianpeng@student.unimelb.edu.au`, ORCID [0009-0009-2486-2485](https://orcid.org/0009-0009-2486-2485)) and Peiwei Wu (ORCID [0009-0008-3096-1669](https://orcid.org/0009-0008-3096-1669)).

## Summary of Main Results

Let $K \subset \mathbb{R}^4$ be an arbitrary origin-symmetric convex body with interior (including non-polytopes), with a minimum-volume circumscribed parallelotope normalized to $[-1,1]^4$ and polar $\ell_1$-radius $L = \max_{q \in K^\circ} \|q\|_1$:

- **Uniform upper endpoint strictly below 3 (Theorem 1.1):** $I(K) \le 30$ whenever $L \ge 299/100 = 2.99$ in a centre-preprocessed frame (or $L > 299/100$ in any optimal frame), improving from $159/50 = 3.18$. Certified across 226 leaves on $[3.10, 3.18]$ (including 186 four-to-three mergers) and **302 exact parameter cells** on $[2.99, 3.10]$ (81 single deletions, 16 two-to-one mergers, 179 three-to-two mergers, 8 four-to-three mergers, and 18 scalar deletions; 5,492 single-section, 10,313 two-row minor, and 1,167 three-row minor tests).
- **Explicit quantitative lower endpoint (Theorem 1.1):** $I(K) \le 28$ whenever $L \le 2 + \delta_0$ in every optimal frame, with explicit positive dyadic increment $\delta_0 = 2^{-8^{N+1}}$, $N = 105(20^{13}+1)$ (uniform inward margin on at most 216 anchors across 108 coordinate-line tubes; note $\delta_0$ is extremely small).
- **Polar boxes down to $L = 5/2$ & balanced criteria:** Five additional exact polar-coordinate boxes reaching $L = 5/2$ (line $\mathbb{R}(2,2,1,1)$ merging the two smallest-axis pairs), plus $I(K) \le 28$ for $p_4 \ge (5+\sqrt{5})/10$ and $I(K) \le 26$ under the balanced-sum condition.
- **Analytic exclusions & examples:** Eliminates multi-blocker adversarial candidates via exact reconstruction (forced minor $\ge 39/25$) and establishes an analytic orientation lemma for swapped owners. Unconditional $H_4^s \le 30$ remains open on $2 + \delta_0 < L < 2.99$.

## Repository Contents

- `paper/main.tex` — AMS-LaTeX source (27 pages).
- `paper/main.pdf` — Compiled preprint (`SHA-256: e10e372c20fcc6b28855af5f12425154bbbf152f8cf86557d8039ff0f51be21b`).
- `verification.zip` — Self-contained Python 3 standard-library exact rational verification bundle (`unzip verification.zip && python3 -B verification/verify_all.py`; 32 files, peak RSS ~36.4 MiB).

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, posed the four-dimensional centrally symmetric illumination bound problem, directed the proof strategy, and take full responsibility for the mathematical content of the paper. AI assistants (Codex and Antigravity) contributed substantially to proof exploration, verification scripting, and manuscript drafting.
