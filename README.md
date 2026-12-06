# Illumination near the half-cube and beyond in dimension four

**Authors:** Qian Peng (corresponding author, `qianpeng@student.unimelb.edu.au`, ORCID [0009-0009-2486-2485](https://orcid.org/0009-0009-2486-2485)) and Peiwei Wu (ORCID [0009-0008-3096-1669](https://orcid.org/0009-0008-3096-1669))

**Current release:** `v3.0.0` (37 pages, dated 6 December 2026)  
**PDF:** `paper/main.pdf` (SHA-256 `7f83cc5dd4c209c21b52cad916ab33aab2242067688088e475feddfd7424cb2a`)  
**Verification archive:** `verification.zip` (57 ASCII files, synchronized with `verification/`, SHA-256 `d1a6280190deed964eae15c7b875d6dc160fc0b4ce45de732eeee6f32bbe6b7c`)

## Main results

Let $K = -K \subset \mathbb{R}^4$ be a centrally symmetric convex body with interior (including non-polytopes), placed so that the coordinate cube $[-1,1]^4$ is a minimum-volume circumscribed parallelotope, and let $L = \max_{q \in K^\circ} \|q\|_1$.

| Illumination bound | Any optimal frame (lower regime) | Centre-preprocessed optimal frame (upper regime) |
| --- | --- | --- |
| **$I(K) \le 30$** | **$L \le 2 + 10^{-26}$** | **$L \ge 14/5 = 2.80$** |
| **$I(K) \le 28$** | **$L \le 2 + 10^{-47}$** | **$L \ge 13/4 = 3.25$** |
| **$I(K) \le 26$** | — | **$L \ge 33/10 = 3.30$** |

- All endpoints above include equality (in any optimal frame, strict inequality $L > 14/5$, $L > 13/4$, $L > 33/10$ gives the corresponding upper-regime bound).
- **Major improvements over `v2.0.0`:** The uniform 30-direction upper endpoint drops from `299/100 = 2.99` to **`14/5 = 2.80`** (849 closed rational parameter cells sharing convex-combination weights across polar minors); the uniform lower increment rises from the nested exponential $2^{-8^{N+1}}$ to **`10^{-26}`** (30 directions) and **`10^{-47}`** (28 directions) via coordinate-tube tracking across all 3,519 signed contact orbits; 28- and 26-direction upper endpoints drop to **`13/4 = 3.25`** and **`33/10 = 3.30`** (down from $3+(5+\sqrt{5})/10 \approx 3.724$).
- **Larger-increment subfamilies & regional volume:**
  - For $L \le 2 + 1/64$, if the truncated polar $K^\circ \cap 2B_1^4$ contains a row with two absolute entries $\ge 511/512$, then $I(K) \le 30$ (with further graph-based reductions down to 12 directions).
  - For $L \le 2 + 1/24$, if every row of norm $> 7/4$ has all absolute coordinates $\le 3/4$, then $I(K) \le 24$ (and with one exempt coordinate, $I(K) \le 28$ for $L \le 2 + 1/320$).
  - A polar row with all four absolute entries $\ge 7/10$ suffices for $I(K) \le 28$ (improving $(5+\sqrt{5})/10$).
  - On the lower test slice $L = 27/10 = 2.70$, certified cells cover `1765/8356` (**21.12%**) of the ordered nonnegative normal parameter volume; seven closed boxes extend regional 30-direction coverage down to $L = 43/20 = 2.15$.
- **Open scope:** The unrestricted four-dimensional centrally symmetric bound $H_4^s \le 30$ remains open; the unresolved general interval is $2 + 10^{-26} < L < 14/5$ outside the certified subfamilies and regions.

## Standalone exact verification

`verification.zip` (identical to the extracted `verification/` directory) contains 57 standard-library Python and JSON certificate files using exact integer and rational arithmetic. Run:

```bash
python3 -B verification/verify_all.py
```

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, formulated the optimal-frame four-dimensional illumination questions studied here, directed the proof strategy, and take responsibility for the content of the paper. AI assistants (Codex and Antigravity) contributed to proof exploration, verification scripting, and manuscript drafting.
