# Complete 2,791-Cap in $\mathrm{PG}(10, 3)$ and Complete 390-Cap in $\mathrm{PG}(4, 13)$: New Lower Bounds for $m_2(10, 3)$, $m_2(4, 13)$, and $C_4(13)$

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25149488.svg)](https://doi.org/10.5281/zenodo.25149488)

This repository presents two explicit, independently verifiable complete caps establishing new lower bounds in Yves Edel's benchmark table of maximum cap sizes $m_2(N, q)$ (last updated November 26, 2026):

1. A **complete 2,791-cap** in $\mathrm{PG}(10, 3)$ ($m_2(10, 3) \ge 2,791$), improving by **+32** on the 2,759-cap of Canli (November 2026) and by **+47** on the 2,744-cap of Edel & Bierbrauer (2001/2012), together with its $[2791, 2780, 4]_3$ linear code.
2. A **complete 390-cap** in $\mathrm{PG}(4, 13)$ ($m_2(4, 13) \ge 390$), improving by **+2** on the 388-cap of Edel & Bierbrauer (2001), together with an explicit affine **388-cap** in $\mathrm{AG}(4, 13)$ and its $[390, 385, 4]_{13}$ linear code.

## Summary of New Lower Bounds

All numerical values below are computed programmatically from [`caps/index.json`](caps/index.json) and verified by [`verify_caps.py`](verify_caps.py).

| Geometry / Object | New Lower Bound | Previous Best Published | Gain | Source of Previous Best |
|---|---:|---:|---:|---|
| $m_2(10, 3)$ in $\mathrm{PG}(10, 3)$ | **2,791** | 2,759 | **+32** | A. Canli, Quantavane (Nov. 2026); Edel live table (Nov. 26, 2026) |
| $m_2(4, 13)$ in $\mathrm{PG}(4, 13)$ | **390** | 388 | **+2** | Edel & Bierbrauer (2001); Edel live table (Nov. 26, 2026) |
| $C_4(13)$ in $\mathrm{AG}(4, 13)$ (slice $x_4 \ne 0$) | **388** | 387 | **+1** | Maximal affine slice ($w_{\max} = 387$) of the Edel–Bierbrauer 388-cap |

## 1. Complete 2,791-Cap in $\mathrm{PG}(10, 3)$

- **Matrix file ([`caps/pg10_3_2791.txt`](caps/pg10_3_2791.txt)):** An $11 \times 2,791$ matrix $H_1$ over $\mathbb{F}_3 = \{0, 1, 2\}$ whose columns are 2,791 distinct projective points of $\mathrm{PG}(10, 3)$ ($|\mathrm{PG}(10, 3)| = 88,573$), scaled so each column's last nonzero entry equals $1$.
- **Cap property & completeness:** Across all $\binom{2791}{2} = 3{,}893{,}445$ pairs of points in $K_1$, no third point of $K_1$ lies on any secant line. Every one of the $85,782$ outside points in $\mathrm{PG}(10, 3) \setminus K_1$ lies on at least **2** secants of $K_1$ (and at most 534), so $K_1$ is a **complete cap**.
- **Linear code & orthogonal array:** $\operatorname{rank}(H_1) = 11$, so $H_1$ is the parity-check matrix of a linear code $[2791, 2780, 4]_3$ and a linear orthogonal array $\mathrm{OA}(3^{2780}, 2791, 3, 3)$. The minimum distance is $d = 4$ exactly ($d \ge 4$ from the cap property; $d \le 4$ by the sphere-packing bound $1 + 2791 \cdot 2 + \binom{2791}{2} \cdot 4 = 15,579,363 > 3^{11} = 177,147$).
- **Hyperplane intersection spectrum (dual code $[2791, 11, 1729]_3$):**
  The row space of $H_1$ has **171** distinct nonzero weights spanning $w \in [1729, 2257]$ (hyperplane intersections $s \in [534, 1062]$):
  - Lowest nonzero weights: $A'_{1729} = 80$, $A'_{1738} = 20$, $A'_{1745} = 64$
  - Highest weights: $A'_{2247} = 2$, $A'_{2252} = 4$, $A'_{2257} = 10$
  - Exactly $10 / 2 = 5$ projective hyperplanes meet $K_1$ in the minimum size $s_{\min} = 534$, including $x_{10} = 0$ (yielding the explicit affine 2,257-cap in [`caps/ag10_3_2257.txt`](caps/ag10_3_2257.txt)).
- **Recursive Theorem 8 corollaries (Edel & Bierbrauer 1999):**
  Combining an $n_A$-cap in $\mathrm{PG}(k, 3)$ having a hyperplane of intersection $s_A$ ($w_A = n_A - s_A$) with $K_1$ in $\mathrm{PG}(10, 3)$ produces a $(w_A \cdot 2791 + s_A)$-cap in $\mathrm{PG}(k + 10, 3)$:
  - With the $10$-cap ovoid in $\mathrm{PG}(3, 3)$ ($w_A = 9, s_A = 1$): $m_2(13, 3) \ge 9 \cdot 2791 + 1 = \mathbf{25,120}$ (+288 over the corresponding $2{,}759$-cap tower).
  - With the Pellegrino $20$-cap in $\mathrm{AG}(4, 3)$ ($w_A = 20, s_A = 0$): $m_2(14, 3) \ge 20 \cdot 2791 = \mathbf{55,820}$ (+640 over the $2{,}759$-cap tower).
  - With the Hill $56$-cap in $\mathrm{PG}(5, 3)$ ($w_A = 45, s_A = 11$): $m_2(15, 3) \ge 45 \cdot 2791 + 11 = \mathbf{125,606}$ (+1,440 over the $2{,}759$-cap tower).
  - With the $112$-cap in $\mathrm{AG}(6, 3)$ ($w_A = 112, s_A = 0$): $m_2(16, 3) \ge 112 \cdot 2791 = \mathbf{312,592}$ (+3,584 over the $2{,}759$-cap tower).

## 2. Complete 390-Cap in $\mathrm{PG}(4, 13)$ and Affine 388-Cap in $\mathrm{AG}(4, 13)$

- **Matrix file ([`caps/pg4_13_390.txt`](caps/pg4_13_390.txt)):** A $5 \times 390$ matrix $H_2$ over $\mathbb{F}_{13}$ (hexadecimal digits `0`–`9`, `A`=10, `B`=11, `C`=12) whose columns are 390 distinct projective points of $\mathrm{PG}(4, 13)$ ($|\mathrm{PG}(4, 13)| = 30,941$), scaled so each column's last nonzero entry equals $1$.
- **Cap property & completeness:** Across all $\binom{390}{2} = 75{,}855$ pairs of points in $K_2$, no third point of $K_2$ lies on any secant line. Every one of the $30,551$ outside points in $\mathrm{PG}(4, 13) \setminus K_2$ lies on at least **1** secant of $K_2$ (and at most 178), so $K_2$ is a **complete cap**.
- **Linear code & orthogonal array:** $\operatorname{rank}(H_2) = 5$, so $H_2$ is the parity-check matrix of a linear code $[390, 385, 4]_{13}$ and a linear orthogonal array $\mathrm{OA}(13^{385}, 390, 13, 3)$. The minimum distance is $d = 4$ exactly ($d \ge 4$ from the cap property; $d \le 4$ by the sphere-packing bound $1 + 390 \cdot 12 + \binom{390}{2} \cdot 144 = 10,927,801 > 13^5 = 371,293$).
- **Hyperplane intersection spectrum (dual code $[390, 5, 250]_{13}$):**
  The row space of $H_2$ has **48** distinct nonzero weights spanning $w \in [250, 388]$ (hyperplane intersections $s \in [2, 140]$):
  - Lowest nonzero weights: $A'_{250} = 24$, $A'_{334} = 12$, $A'_{340} = 24$
  - Highest weights: $A'_{386} = 504$, $A'_{387} = 312$, $A'_{388} = 48$
  - Exactly $48 / 12 = 4$ projective hyperplanes meet $K_2$ in the minimum size $s_{\min} = 2$, including $x_4 = 0$. Deleting $x_4 = 0$ yields the explicit affine **388-cap** in $\mathrm{AG}(4, 13)$ ([`caps/ag4_13_388.txt`](caps/ag4_13_388.txt)), strictly larger than the maximal $387$-point affine slice of Edel & Bierbrauer's $388$-cap.
- **Recursive Theorem 8 corollaries (Edel & Bierbrauer 1999):**
  Taking $K_2$ with $w = 388$ and $s = 2$:
  - With the elliptic quadric ovoid ($170$-cap in $\mathrm{PG}(3, 13)$): $m_2(7, 13) \ge 388 \cdot 170 + 2 = \mathbf{65,962}$ (exceeding both Theorem 8 ($65{,}791$, +171) and Theorem 10 ($65{,}959$, +3) applied to the $388$-cap).
  - With $K_2$ itself: $m_2(8, 13) \ge 388 \cdot 390 + 2 = \mathbf{151,322}$ (exceeding both Theorem 8 ($150{,}157$, +1,165) and Theorem 10 ($150{,}543$, +779) applied to the $388$-cap).

## Independent Verification

Run the standalone zero-dependency Python 3 verifier (standard library only):

```bash
python3 verify_caps.py
```

The verifier independently checks both caps for canonical scaling, distinctness, full matrix rank, exhaustive pairwise non-collinearity across all $3{,}893{,}445$ pairs in $\mathrm{PG}(10, 3)$ and $75{,}855$ pairs in $\mathrm{PG}(4, 13)$, exhaustive completeness over all $88{,}573$ and $30{,}941$ ambient points, affine slice validity, sphere-packing bounds, exact Theorem 8 arithmetic, and dual fail-closed mutation controls (verifying that collinear perturbations are rejected for both caps).

An independent Magma verification script [`verify_magma.m`](verify_magma.m) is also provided:

```bash
magma verify_magma.m
```

## References

1. Y. Edel and J. Bierbrauer, *Recursive constructions for large caps*, Bulletin of the Belgian Mathematical Society – Simon Stevin **6** (1999), 249–258.
2. Y. Edel and J. Bierbrauer, *Large caps in small spaces*, Designs, Codes and Cryptography **23** (2001), 197–212.
3. J. Bierbrauer and Y. Edel, *Large caps in projective Galois spaces*, in *Current Research Topics in Galois Geometry* (L. Storme and J. De Beule, eds.), Nova Science Publishers (2012), 81–94.
4. A. Canli, *Caps in PG(8,3), PG(10,3), PG(12,3), PG(9,5), PG(5,7), PG(8,7) and PG(4,16)*, Quantavane (2026), `https://github.com/arhancanli/quantavane-caps`.
5. Y. Edel, *Tables of lower bounds on $m_2(k, q)$*, `https://www.yvesedel.de/Matritzen/CAPs/CAPMatIndex.html` (last changed November 26, 2026).

## License

MIT License (see [`LICENSE`](LICENSE)).
