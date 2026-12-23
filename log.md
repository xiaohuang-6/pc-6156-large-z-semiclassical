# Work Log — PC-6156 (`PC-006156`)

1. **Literature & Problem-Statement Audit:**
   - Verified `PC-006156` statement and opened primary arXiv sources `arXiv:2207.05794` (*Lett. Math. Phys.* **113**, 42 (2023), `doi:10.1007/s11005-023-01665-z` — note `problem.json` lists venue as *J. Chem. Phys.*), `arXiv:2310.03982` (*J. Chem. Phys.* **160**, 044101 (2024), `doi:10.1063/5.0179278`), and `arXiv:2204.01030v2` (`ARCB22`, *Phys. Rev. Lett.* **129**, 153001 (2022), `doi:10.1103/PhysRevLett.129.153001`, incl. Supp. Tables III & IV).
   - Cross-checked 14 cited DOIs + 2 benchmark checks (PBE96/B88) via Crossref API (16/16 resolved `OK`) and checked 2024–2026 citing literature via OpenAlex / arXiv API, capturing Perdew et al. (*J. Chem. Phys.* **165**, 204105 (2026), `arXiv:2610.07201`) and Benites–Rosado–Manousakis (`arXiv:2610.38943`).
   - Confirmed exact Sham (1971) coefficient $\mu_2^{\mathrm{Sham}} = 7/81$ vs $\mu_2 = 10/81 = (10/7)\mu_2^{\mathrm{Sham}}$.

2. **Bundling & Initial Audit of `solve.py` and 8 Shards:**
   - Inspected `solve.py` and all 8 shards (`results_0.json`–`results_7.json`, `3,832` atom records, `822,224 B` raw).
   - Verified zero privacy matches in `solve.py` and all 8 shards (allowing decimal mantissa digits in IEEE floats).
   - Compressed shards losslessly and deterministically (`gzip` level 9, `mtime=0`, empty filename) to `data/results_0..7.json.gz` (`191,691 B`, 23.3%), verified byte-exact decompression, and recorded SHA-256 digests in `data/manifest.json`.
   - Discovered `solve.py` matches `ARCB22` Supp. Table IV (`R_lda`) to $\le 4.2 \times 10^{-9}$ and exhibits exact $O(s^{-2})$ midpoint convergence on `R_ex` (`err(1024)/err(4096) = 16.000 ± 0.001`), with Richardson extrapolation matching `ARCB22` Supp. Table III to `3.3e-10`–`4.1e-8`.
   - Discovered why raw weighted sums of `(ex - lda)/Z` deviate drastically from closed-shell Bohr values: open-shell atoms exhibit a massive positive bump (`+0.061` at $Z=1500$ vs `-0.308` at $Z=1638$) driven by quadratic fractional-HF ghost interaction $Z|c_2(N)|f(1-f)$.

3. **Analytical Derivations & Symbolic/Certified Checks:**
   - **Theorem 1:** Computed certified 80-digit `python-flint` (`arb`) moments of the `PC-006156` bump $w(t)$ with rigorous uniform tail bound at $\varepsilon = 1/300$, exact symmetry $I_1/I_0 = 3/2$, Poisson-summation equivalence, exact second-order annihilator $\mathcal{L}$, and shell-averaging bound $\langle f(1-f)\rangle_w = 1/6 + O(M^{-2/3})$.
   - **Theorem 2:** Proved the single-shell hydrogenic density-matrix Laguerre–Wronskian formula via a completely self-contained `SO(4)`–Schur-lemma argument: verified both $(-1/2\Delta_1 - 1/r_1 + 1/(2N^2))K_N = 0$ and $(A_{1z} - A_{2z})K_N = 0$ symbolically to `0` in `sympy`, derived the exact 2D bipolar-coordinate integral for $c_2(N)$, and computed exact rationals $c_2(1) = -5/8$, $c_2(2) = -125/128$, $c_2(3) = -305/256$.
   - **Theorem 3:** Evaluated the WKB regularized 2D Laguerre–Wronskian integral in exact closed form via rational substitution $s = \sqrt{\xi^{-1}-1}$, $t = su$, $w = s^2$, Laurent residues, and exact `u`-integration: $C_{\mathrm{diag}} = \frac{8(11 - 6\gamma - 12\ln 2)}{9\pi^2}$, $I_{\mathrm{out}} = 4\ln 2 - \frac{5}{6}$, yielding $c_2^{\mathrm{WKB}}(N) = -\frac{16}{3\pi^2}\ln N + \frac{4(9 - 4\gamma - 16\ln 2)}{3\pi^2}$ (`-0.54037965 ln N - 0.59431191`), agreeing with shard-extracted `c_2(N)` to `1.58e-4` at $N=14$ (empirical $-0.03096/N^2$ residual). Derived Corollary 3.1 quantifying the spurious $+\frac{8}{27\pi^2}Z\ln Z$ HF ghost term.
   - **Theorem 4:** Proved the universal pointwise Peano-kernel two-sided bound on Dirac-LDA concavity bump $\Delta_{\mathrm{LDA}}[n_c, n_v; f] > 0$ and exact Bohr-atom bulk constant $\frac{16}{3\pi^2}$ (average shift $-\frac{8}{9\pi^2}$). Fixed earlier quick draft error in hydrogen $1s$ exact LDA (distinguishing analytic $1s$ density `-0.26804` polarized / `-0.21274` unpolarized from ARCB22's self-consistent PW92 LSDA `-0.25643`).
   - **Theorem 5:** Verified exact `sympy` inner-core $\mathrm{GEA}_2$ formulas ($q_{\mathrm{TF}} = s_{\mathrm{TF}}^2/3$, $B^{\mathrm{GEA}} = 5/(54\pi^2)$, $B_o^{\mathrm{GEA}} = 10/(81\pi^2)$, Sham's $7/(108\pi^2)$) and `HL95` inner-core LDA $B_o^{\mathrm{LDA,in}} = -1/(18\pi^2)$.

4. **Deterministic Verifier & Double-Run Check:**
   - Implemented `verify.py` and `verify.sh` covering all symbolic identities, 80-dps `arb` intervals, SHA-256 shard verification, `3,832`-record audit, ARCB22 Table III/IV cross-check, Theorem 2/3/4/5/6 numerical checks, 12 non-tautological fail-closed tamper tests, and hygiene/privacy scanning.
   - Ran `PYTHONDONTWRITEBYTECODE=1 sh verify.sh` twice, confirming exit `0` and byte-identical output matching `check_output.txt`.
