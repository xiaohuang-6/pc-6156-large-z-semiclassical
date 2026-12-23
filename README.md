# PC-6156 · Large-$Z$ Semiclassical Exchange Energy — Rigorous Partial Result & Bohr-Benchmark Audit

Self-contained **partial result** for Physics Commons problem [`PC-6156`](https://openrsi.foundation/openrsi-physics/#commons/p/PC-006156) (`PC-006156`, *Sub-leading coefficients in the large-$Z$ semiclassical expansion of neutral-atom exchange energy*).

> **Honest scope:** The interacting neutral-atom sub-leading coefficients $A_X, B_X, C_X$ and beyond-LDA coefficients $B_X' \stackrel{?}{=} 1/(4\pi^2)$, $C_X'$ remain **open**. This repository delivers rigorous theorems directly bearing on `PC-006156` (bump-weighted asymptotics, finite-difference extraction stencils, variational self-interaction bounds, exact $\mathrm{GEA}_2$ and `HL95` inner-core $Z\ln Z$ coefficients), a complete self-contained `SO(4)`–Schur-lemma + Laguerre–Wronskian theory of the unscreened hydrogenic intra-shell exchange energy $c_2(N)$ and Dirac-LDA concavity bump, and a full reproducible audit of all 8 bundled production shards (`3,832` atom records, `191,691 B` lossless `gzip -9 -n`).

## Key Results (`proof.md`)

- **Theorem 1 (Exact Bump Asymptotics & Stencils):** Certified 80-digit `python-flint` (`arb`) moments of $w(t) = \exp[-1/((t-1)(2-t))]\mathbf{1}_{(1,2)}(t)$ (exact symmetry $I_1/I_0 = 3/2$), super-polynomial Poisson-summation equivalence, exact finite-difference annihilator $\mathcal{L}\tilde{g}(M) = \tilde{g}(4M) - (1+2^{1/3})\tilde{g}(2M) + 2^{1/3}\tilde{g}(M)$ isolating $B_X$ from both $Z^{4/3}$ and $Z$, and shell-averaging bound $\langle f(1-f)\rangle_w = 1/6 + O(M^{-2/3})$.
- **Theorem 2 (Exact Single-Shell Hydrogenic Density Matrix & $c_2(N)$):** Self-contained `sympy`-verified `SO(4)`–Schur-lemma proof that $\rho_N(\mathbf{r}_1,\mathbf{r}_2) = \frac{1}{\pi N^5}\frac{g_N(u)g_N'(v)-g_N'(u)g_N(v)}{u-v}$ with $g_N(z) = z e^{-z/2} L_{N-1}^{(1)}(z)$, exact 2D Laguerre–Wronskian integral for $c_2(N) = E_X^{\mathrm{vv}}(N)/Z$, and exact rationals $c_2(1) = -5/8$, $c_2(2) = -125/128$, $c_2(3) = -305/256$.
- **Theorem 3 (Closed-Form Asymptotic of $c_2(N)$ & Ghost-Interaction Breakdown):** Exact closed-form evaluation of the WKB regularized 2D Laguerre–Wronskian integral gives
  $$c_2^{\mathrm{WKB}}(N) = -\frac{16}{3\pi^2}\ln N + \frac{4(9 - 4\gamma - 16\ln 2)}{3\pi^2} \approx -0.54037965\ln N - 0.59431191,$$
  so $c_2(N) = c_2^{\mathrm{WKB}}(N) + o(1)$ (uniform Olver–Szegő 2D remainder bound left explicitly open), matching all exact and shard-extracted $c_2(N)$ ($N=1\text{--}14$) with empirical residual $\approx -0.03096/N^2$ (`1.58e-4` at $N=14$). **Corollary 3.1:** `solve.py`'s quadratic fractional-HF occupation injects a spurious $+\frac{8}{27\pi^2} Z\ln Z \approx +0.030021\,Z\ln Z$ ghost term, canceling $8/9$ of the closed-shell Bohr atom's conjectured $-\frac{1}{3\pi^2} Z\ln Z$ beyond-LDA slope.
- **Theorem 4 (Exact Dirac-LDA Concavity Bump):** Universal pointwise two-sided bound via Peano-kernel interpolation of $x^{4/3}$, and exact Bohr-atom bulk second-order coefficient $\frac{16}{3\pi^2}$ (average shift $-\frac{8}{9\pi^2} \approx -0.090063$ in $(E_X^{\mathrm{ens,lin}} - E_X^{\mathrm{LDA}})/Z$).
- **Theorem 5 (Direct `PC-006156` Bounds & $\mathrm{GEA}_2$/`HL95` Core Theorems):** Ensemble variational upper bound (with explicit $Z=1$ self-interaction gap $-\frac{5}{32}$ and exact $1s$ unpolarized/polarized Dirac LDA values), exact `sympy` derivation of $q_{\mathrm{TF}} = s_{\mathrm{TF}}^2/3$ (IBP invariance), $B^{\mathrm{GEA}} = \frac{5}{54\pi^2}$, $B_o^{\mathrm{GEA}} = \frac{10}{81\pi^2}$, Sham's $\frac{7}{108\pi^2}$ (noting the Oct 2026 Perdew et al. / Benites–Rosado–Manousakis debate), and `HL95` inner-core $B_o^{\mathrm{LDA,in}} = -\frac{1}{18\pi^2}$.
- **Theorem 6 (Full Shard Audit):** All 8 shards verified (SHA-256, `3,832` records, `0` NaN/Inf). Closed shells show exact $O(s^{-2})$ midpoint convergence (`err(1024)/err(4096) = 16.000 ± 0.001`); Richardson extrapolation matches ARCB22 (`arXiv:2204.01030v2`) Supp. Table III to `3.3e-10`–`4.1e-8` and `R_lda` matches Table IV to `≤ 4.2e-9`.

## Repository Contents

| Path | Description |
|---|---|
| `proof.md` | Full self-contained mathematical proofs, honest caveats, tables, and verified references |
| `verify.py` | Standalone verifier (`sympy`, 80-dps `python-flint` `arb`, shard audit, 12 fail-closed tamper tests, hygiene/privacy scan) |
| `verify.sh` | Deterministic POSIX shell wrapper (`PYTHONDONTWRITEBYTECODE=1 python3 verify.py`) |
| `check_output.txt` | Exact byte-identical stdout of `sh verify.sh` |
| `candidate.json` | Structured metadata and certified intervals |
| `solve.py` | Scrubbed production solver (note: the `pc == 7045` branch is inactive dead code from a shared solver script) |
| `data/results_0..7.json.gz` | Lossless deterministic `gzip -9 -n` (`mtime=0`) production shards (`822,224 B` raw → `191,691 B` gz) |
| `data/manifest.json` | Byte counts, SHA-256 digests (raw & gz), parameter grids, and record counts |
| `log.md` | Concise chronological research and verification log |

## Reproduce Verification

```sh
sh verify.sh
```

Requires Python 3 with `numpy`, `scipy`, `sympy`, and `python-flint`. Exits `0` deterministically and matches `check_output.txt` byte-for-byte.
