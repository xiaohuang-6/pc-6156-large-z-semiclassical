# Sub-Leading Coefficients in the Large-$Z$ Semiclassical Expansion of Neutral-Atom Exchange Energy: Rigorous Partial Results, Intra-Shell Exchange Asymptotics, and Audit of the Unscreened Bohr Benchmark

**Problem:** `PC-6156` (`PC-006156`) — *Sub-leading coefficients in the large-$Z$ semiclassical expansion of neutral-atom exchange energy* (`mathematical_physics` / `coulomb-systems-and-atoms`, status: **open**).

**Claim:** **Partial result.** The interacting neutral-atom sub-leading coefficients $A_X, B_X, C_X$ and the beyond-LDA coefficients $B_X' \stackrel{?}{=} \frac{1}{4\pi^2}$, $C_X'$ in `PC-006156` remain **open**.

---

## 0. Scope, Notation, and Honest Distinction from Open `PC-006156`

We work in Hartree atomic units ($\hbar = m_e = e = 4\pi\varepsilon_0 = 1$). For a nonnegative electron density $n(\mathbf{r})$ on $\mathbb{R}^3$, the Dirac local density approximation (LDA) exchange functional [Bloch 1929; Dirac 1930] is
$$E_X^{\mathrm{LDA}}[n] := -a_x \int_{\mathbb{R}^3} n(\mathbf{r})^{4/3}\,d^3r, \qquad a_x := \frac{3}{4}\left(\frac{3}{\pi}\right)^{1/3}.$$
For integer nuclear charge $Z \ge 1$ and neutral atom ($N = Z$) with spherically averaged ground-state density $n_Z$, the exact exchange energy $E_X(Z)$ in `PC-006156` is defined as the right derivative at $\lambda = 0$ of the ensemble constrained-search universal functional for $T + \lambda V_{ee}$ at density $n_Z$, minus the Hartree energy $E_H[n_Z] = \frac{1}{2}\iint \frac{n_Z(\mathbf{r})n_Z(\mathbf{r}')}{|\mathbf{r}-\mathbf{r}'|}\,d^3r\,d^3r'$. The smooth bump function fixed by `PC-006156` is
$$w(t) := \begin{cases} \exp\!\left(-\dfrac{1}{(t-1)(2-t)}\right), & 1 < t < 2, \\ 0, & \text{otherwise.} \end{cases}$$

For any sequence $F(Z)$ and scale parameter $M > 0$, define the weighted sums
$$S_\alpha(M) := \sum_{Z \in \mathbb{Z}} w(Z/M)\,Z^\alpha, \qquad S_F(M) := \sum_{Z \in \mathbb{Z}} w(Z/M)\,F(Z).$$

The bundled production solver (`solve.py`) and its 8 completed shards (`data/results_0.json.gz` through `data/results_7.json.gz`, `3,832` records) study the **unscreened hydrogenic (Bohr-atom) model** with uniform fractional valence-shell occupation $f \in (0, 1]$ and **quadratic Hartree–Fock (HF) fractional exchange** — *not* the screened interacting neutral atom with ensemble-constrained-search exchange. Accordingly, this work proves:

1. **Directly for `PC-006156` (exact definitions & interacting core):**
   - **Theorem 1:** Exact bump-weighted moment asymptotics (super-polynomial Poisson-summation error), exact finite-difference coefficient-separation stencils for $Z^{4/3}$, $Z\ln Z$, and $Z$, and exact shell-occupation averaging $\langle f(1-f)\rangle_w \to 1/6$.
   - **Theorem 5:** Exact ensemble-constrained-search variational upper bounds (including the explicit hydrogen self-interaction gap $E_X^{\mathrm{ens}}(1) - E_X^{\mathrm{HF}}(1) = -\frac{5}{32}$), exact `sympy`-verified second-order gradient-expansion ($\mathrm{GEA}_2$) inner-core $Z\ln Z$ coefficients with exact integration-by-parts invariance under $\alpha s^2 + 3(1-\alpha)q$, and exact `HL95` inner-core LDA coefficient $B_o^{\mathrm{LDA,in}} = -\frac{1}{18\pi^2}$.
2. **Exact rigorous theory of the unscreened hydrogenic benchmark (`solve.py`):**
   - **Theorem 2:** Self-contained `SO(4)`–Schur-lemma proof of the exact Laguerre–Wronskian formula for the single-shell hydrogenic density matrix $\rho_N(\mathbf{r}_1, \mathbf{r}_2)$ and the exact 2D integral representation of the intra-shell exchange coefficient $c_2(N) := E_X^{\mathrm{vv}}(N)/Z$, with exact rationals $c_2(1) = -\frac{5}{8}$, $c_2(2) = -\frac{125}{128}$, $c_2(3) = -\frac{305}{256}$.
   - **Theorem 3:** Exact closed-form asymptotic evaluation of the WKB regularized 2D Laguerre–Wronskian integral, yielding
     $$c_2(N) = -\frac{16}{3\pi^2}\left(\ln(16N) + \gamma - \frac{9}{4}\right) + o(1) = -\frac{16}{3\pi^2}\ln N + \frac{4(9 - 4\gamma - 16\ln 2)}{3\pi^2} + o(1),$$
     which exposes a **spurious $+\frac{8}{27\pi^2} Z\ln Z$ ghost-interaction term** in `solve.py` canceling $\frac{8}{9}$ of the closed-shell Bohr atom's conjectured $-\frac{1}{3\pi^2} Z\ln Z$ beyond-LDA slope.
   - **Theorem 4:** Exact strict-convexity inequality and universal pointwise two-sided bound for the Dirac-LDA concavity bump $\Delta_{\mathrm{LDA}}[n_c, n_v; f] > 0$, plus the exact Bohr-atom semiclassical limit $\frac{16}{3\pi^2} f(1-f) Z$ (average shift $-\frac{8}{9\pi^2} Z$ in $E_X^{\mathrm{ens,lin}} - E_X^{\mathrm{LDA}}$).
   - **Theorem 6:** Complete cryptographic, convergence, cross-literature, and decomposition audit of all 8 bundled shards against Argaman–Redd–Cancio–Burke [ARCB22, *Phys. Rev. Lett.* **129**, 153001 (2022), `arXiv:2204.01030v2`].

---

## 1. Theorem 1 — Bump-Weighted Asymptotics, Extraction Stencils, and Shell Averaging

**Theorem 1.** Let $w(t) = \exp[-1/((t-1)(2-t))]\mathbf{1}_{(1,2)}(t) \in C_c^\infty(\mathbb{R})$, and define
$$I_\alpha := \int_1^2 w(t)\,t^\alpha\,dt, \qquad J_\alpha := \int_1^2 w(t)\,t^\alpha \ln t\,dt.$$

1. *(Exact symmetry & certified intervals)* Since $w(3 - t) = w(t)$ for all $t \in \mathbb{R}$, substituting $u = 3 - t$ yields $I_1 = \frac{3}{2} I_0$ exactly. Certified 80-digit `python-flint` (`arb`) enclosures (integrating over $[1+\varepsilon, 2-\varepsilon]$ with $\varepsilon = 1/300$ and adding the rigorous uniform tail ball $2\varepsilon\,e^{-1/(\varepsilon(1-\varepsilon))} 2^{\max(\alpha,0)}(\ln 2)^k$) are:
   - $I_0 \in [0.00702985840660965623924, 0.00702985840660965623925]$,
   - $I_1 \in [0.01054478760991448435886, 0.01054478760991448435887]$,
   - $I_{4/3} / I_1 \in [1.1468805599004926235334, 1.1468805599004926235335]$,
   - $I_{5/3} / I_1 \in [1.3165630695482069247327, 1.3165630695482069247328]$,
   - $J_1 / I_1 \in [0.4097297100081707062442, 0.4097297100081707062443]$.

2. *(Super-polynomial Poisson-summation equivalence)* For every $\alpha \in \mathbb{R}$, every $k \in \mathbb{Z}_{\ge 0}$, and every $A > 0$, as $M \to \infty$,
   $$\sum_{Z \in \mathbb{Z}} w(Z/M)\,Z^\alpha (\ln Z)^k = M^{\alpha+1} \sum_{j=0}^k \binom{k}{j} (\ln M)^{k-j} \int_1^2 w(t)\,t^\alpha (\ln t)^j\,dt + O_{A,\alpha,k}(M^{-A}).$$
   *Proof.* Write $Z^\alpha (\ln Z)^k = M^\alpha \sum_{j=0}^k \binom{k}{j} (\ln M)^{k-j} (Z/M)^\alpha (\ln(Z/M))^j$. For each $j$, the function $\phi_j(t) := w(t) t^\alpha (\ln t)^j$ lies in $C_c^\infty((1,2))$ (since $t \ge 1$ on $\operatorname{supp} w$ is strictly bounded away from $0$). By the Poisson summation formula applied to $t \mapsto \phi_j(t/M)$,
   $$\sum_{Z \in \mathbb{Z}} \phi_j(Z/M) = M \hat{\phi}_j(0) + M \sum_{m \in \mathbb{Z}\setminus\{0\}} \hat{\phi}_j(mM), \qquad \hat{\phi}_j(\xi) := \int_{\mathbb{R}} \phi_j(t)\,e^{-2\pi i \xi t}\,dt.$$
   Integrating by parts $r$ times yields $|\hat{\phi}_j(\xi)| \le (2\pi|\xi|)^{-r} \|\phi_j^{(r)}\|_{L^1}$ for every integer $r \ge 1$ and $\xi \neq 0$. Summing over $m \neq 0$ gives $|M\sum_{m\neq 0} \hat{\phi}_j(mM)| \le 2(2\pi)^{-r} \zeta(r) \|\phi_j^{(r)}\|_{L^1} M^{1-r}$ for all $r \ge 2$. Choosing $r > A + 1 + |\alpha|$ and accounting for the $(\ln M)^{k-j}$ factor proves the $O_{A,\alpha,k}(M^{-A})$ remainder. $\square$

3. *(Exact finite-difference extraction stencil)* Define $g(M) := S_F(M) / S_1(M)$. Suppose
   $$F(Z) = d_0 Z^{5/3} + A Z^{4/3} + B Z\ln Z + C Z + o(Z) \qquad (Z \to \infty),$$
   and set $\tilde{g}(M) := g(M) - d_0 S_{5/3}(M)/S_1(M)$. Then by part (2) (noting that for any remainder $r(Z) = o(Z)$, $|S_r(M)| / S_1(M) \le \sup_{Z \in (M,2M)} |r(Z)|/Z \to 0$ because $w \ge 0$!),
   $$\tilde{g}(M) = A \frac{I_{4/3}}{I_1} M^{1/3} + B\left(\ln M + \frac{J_1}{I_1}\right) + C + o(1).$$
   In particular, the dyadic difference $\Delta \tilde{g}(M) := \tilde{g}(2M) - \tilde{g}(M)$ eliminates $C$ identically:
   $$\Delta \tilde{g}(M) = A (2^{1/3} - 1)\frac{I_{4/3}}{I_1} M^{1/3} + B\ln 2 + o(1).$$
   Hence: (i) $M^{-1/3} \Delta \tilde{g}(M) \to A(2^{1/3}-1)I_{4/3}/I_1$ determines $A$ uniquely; (ii) if $A = 0$, then $\Delta \tilde{g}(M)/\ln 2 \to B$ and $\tilde{g}(M) - B(\ln M + J_1/I_1) \to C$; (iii) more generally, the second-order annihilator $\mathcal{L}\tilde{g}(M) := \tilde{g}(4M) - (1 + 2^{1/3})\tilde{g}(2M) + 2^{1/3}\tilde{g}(M) = B(1 - 2^{1/3})\ln 2 + o(1)$ annihilates **both** $Z^{4/3}$ and $Z$ simultaneously, extracting $B$ without requiring $A = 0$!
   *(Check:* $x^2 - (1+2^{1/3})x + 2^{1/3} = (x-1)(x-2^{1/3})$, which vanishes at $x = 1$ and $x = 2^{1/3}$, and sends $\ln M \mapsto 2\ln 2 - (1+2^{1/3})\ln 2 = (1 - 2^{1/3})\ln 2$! Verified in `sympy`.)

4. *(Exact shell-occupation averaging)* Let $Z_N := \sum_{n=1}^N 2n^2 = \frac{1}{3}N(N+1)(2N+1)$ be the $N$-th closed hydrogenic shell. For each integer $Z \ge 1$, let $N(Z)$ be the unique integer with $Z_{N-1} < Z \le Z_N$ and let $f(Z) := \frac{Z - Z_{N-1}}{2N^2} \in (0, 1]$. For any $C^0$ periodic function $h : [0,1] \to \mathbb{R}$ with $h(0) = h(1)$ and mean $\bar{h} = \int_0^1 h(u)\,du$, consider $h(u) = u(1-u)$ (so $\bar{h} = 1/6$). Then
   $$\frac{\sum_Z w(Z/M)\,Z\,f(Z)(1 - f(Z))}{\sum_Z w(Z/M)\,Z} = \frac{1}{6} + O(M^{-2/3})$$
   *(rigorous elementary bound)*!
   *Proof.* Group the sum by shells $N$ intersecting $(M, 2M)$ (there are $O(M^{1/3})$ such shells, each of width $2N^2 = \Theta(M^{2/3})$ and containing $Z = \Theta(M)$). Any partial shell straddling $Z = M$ or $Z = 2M$ satisfies $t - 1 = O(M^{-1/3})$ or $2 - t = O(M^{-1/3})$, so its bump weight is bounded by $e^{-c M^{1/3}}$ (negligible compared to $O(M^{-2/3})$). On a single complete shell $N$, set $m = Z - Z_{N-1} \in \{1, \dots, 2N^2\}$, so $f = m/(2N^2)$. By exact Faulhaber summation,
   $$\frac{1}{2N^2}\sum_{m=1}^{2N^2} f(1 - f) = \frac{1}{6}\left(1 - \frac{1}{(2N^2)^2}\right) = \frac{1}{6} - \frac{1}{24 N^4}.$$
   Expand the smooth weight $h(Z) := w(Z/M)Z$ directly around the shell midpoint $\bar{Z}_N := Z_{N-1} + N^2$: $h(Z) = h(\bar{Z}_N) + h'(\bar{Z}_N)(Z - \bar{Z}_N) + O(\|h''\|_\infty (Z - \bar{Z}_N)^2)$ with $\|h''\|_\infty = O(M^{-1})$ (since $\|(tw(t))''\|_\infty = O(1)$). By the exact midpoint symmetry $f \leftrightarrow 1 - f$ on $\{1, \dots, 2N^2 - 1\}$, the linear term $h'(\bar{Z}_N)(Z - \bar{Z}_N)[f(1-f) - 1/6]$ cancels identically (leaving only the $m = 2N^2$ endpoint, where $f(1-f)=0$, contributing $O(h'(\bar{Z}_N) N^2) = O(N^2)$). The quadratic remainder contributes $O(M^{-1} (2N^2)^3) = O(N^6/M) = O(M)$ per shell, i.e., relative error $O(N^4/M^2) = O(M^{-2/3})$ uniformly on every complete shell (against the shell weight sum $\Theta(M N^2)$). Summing over all complete shells and adding the $O(e^{-c M^{1/3}})$ boundary shells yields the rigorous $O(M^{-2/3})$ bound (in practice even smaller due to cancellation across shells: we observe $|{\text{err}}| \approx 3.6 \times 10^{-3}$ at $M=1024$ and $3.0 \times 10^{-5}$ at $M=32768$). $\square$

*(Exact finite-$M$ note: at $M=128, 256, 512, 1024$, the bump covers only $\sim 1.5\text{--}3$ shells, so $\langle f(1-f)\rangle_w = 0.136259, 0.151164, 0.160101, 0.163022$, approaching $1/6 = 0.166667$ from below.)*

---

## 2. Theorem 2 — Exact Laguerre–Wronskian Formula for Single-Shell Hydrogenic Exchange

Consider the hydrogenic Hamiltonian $H_Z = -\frac{1}{2}\Delta - \frac{Z}{r}$ on $L^2(\mathbb{R}^3)$. Let $\mathcal{H}_N$ be its $N$-th bound-state eigenspace (eigenvalue $-\frac{Z^2}{2N^2}$, spatial dimension $N^2$, spin-orbital degeneracy $2N^2$), and let $\Pi_N$ be the orthogonal projector onto $\mathcal{H}_N$ with spatial kernel $\rho_N(\mathbf{r}_1, \mathbf{r}_2) = \sum_{l=0}^{N-1}\sum_{m=-l}^l \psi_{Nlm}(\mathbf{r}_1)\psi_{Nlm}^*(\mathbf{r}_2)$.

For a single filled shell $N$ (two spins per spatial orbital), the intra-shell exchange energy is
$$E_X^{\mathrm{vv}}(N; Z) := -\frac{1}{2}\sum_{\sigma \in \{\uparrow,\downarrow\}} \iint_{\mathbb{R}^3\times\mathbb{R}^3} \frac{|\rho_N(\mathbf{r}_1,\mathbf{r}_2)|^2}{|\mathbf{r}_1-\mathbf{r}_2|}\,d^3r_1\,d^3r_2 = Z\,c_2(N),$$
where $c_2(N) := E_X^{\mathrm{vv}}(N; 1)$ is independent of $Z$ by scaling $\mathbf{r} \mapsto \mathbf{r}/Z$.

**Theorem 2.** Define $g_N(z) := z\,e^{-z/2}\,L_{N-1}^{(1)}(z)$ for $N \ge 1$ (where $L_{N-1}^{(1)}$ is the generalized Laguerre polynomial normalized so $L_{N-1}^{(1)}(0) = N$). For $\mathbf{r}_1, \mathbf{r}_2 \in \mathbb{R}^3$ at $Z = 1$, set $s := |\mathbf{r}_1 - \mathbf{r}_2|$, $u := \frac{r_1 + r_2 + s}{N}$, and $v := \frac{r_1 + r_2 - s}{N}$ ($0 \le v \le u < \infty$). Then:

1. *(Exact single-shell density matrix)* For all $N \ge 1$ and all $\mathbf{r}_1, \mathbf{r}_2 \in \mathbb{R}^3$,
   $$\rho_N(\mathbf{r}_1, \mathbf{r}_2) = \frac{1}{\pi N^5}\,\frac{g_N(u)\,g_N'(v) - g_N'(u)\,g_N(v)}{u - v},$$
   with the diagonal ($u = v$) interpreted by its smooth limit $\frac{1}{\pi N^5}[g_N'(u)^2 + (\frac{N}{u} - \frac{1}{4})g_N(u)^2]$.

2. *(Exact 2D integral representation)* For all $N \ge 1$,
   $$c_2(N) = -\frac{1}{24 N^5} \int_0^\infty \int_0^\infty \frac{u^2 + 4uv + v^2}{|u - v|}\,\big[g_N(u)\,g_N'(v) - g_N'(u)\,g_N(v)\big]^2\,du\,dv.$$

3. *(Exact rational values)* $c_2(1) = -\frac{5}{8}$, $c_2(2) = -\frac{125}{128}$, $c_2(3) = -\frac{305}{256}$ (and $\int_0^\infty g_N(z)^2\,dz = 2N^2$ for all $N \ge 1$).

*Proof.*
**(1)** First, recall the Laguerre ODE $z y'' + (2 - z)y' + (N - 1)y = 0$ for $y = L_{N-1}^{(1)}(z)$. Setting $g_N(z) = z e^{-z/2} y(z)$ gives $g_N''(z) = (\frac{1}{4} - \frac{N}{z})g_N(z)$. Write $W(u, v) := g_N(u)g_N'(v) - g_N'(u)g_N(v)$ and $G(u, v) := W(u, v)/(u - v)$. Since $W$ is real-analytic and antisymmetric in $(u, v)$, $G$ is real-analytic and symmetric on $\mathbb{R}^2$, and since $u \ge r_1/N$ and $v \ge 0$ while $g_N(z) = O(z^N e^{-z/2})$, the kernel $K_N(\mathbf{r}_1, \mathbf{r}_2) := \frac{1}{\pi N^5} G(u, v)$ is smooth on $\mathbb{R}^3 \times \mathbb{R}^3$ (away from the origin cusp, where it is bounded and continuous with finite radial derivatives), real-symmetric in $(\mathbf{r}_1, \mathbf{r}_2)$, and decays exponentially as $r_1 \to \infty$ (hence $K_N \in L^2(\mathbb{R}^3 \times \mathbb{R}^3)$ is Hilbert–Schmidt and self-adjoint).

In bipolar coordinates $(r_1, r_2, s)$, the Laplacian with respect to $\mathbf{r}_1$ acting on a function of $(r_1, s)$ is
$$\Delta_1 f = f_{r_1 r_1} + \frac{2}{r_1} f_{r_1} + f_{ss} + \frac{2}{s} f_s + \frac{r_1^2 + s^2 - r_2^2}{r_1 s} f_{r_1 s}.$$
Substituting $u = (r_1 + r_2 + s)/N$, $v = (r_1 + r_2 - s)/N$, $r_2 = \frac{N}{2}(u+v) - r_1$, $s = \frac{N}{2}(u-v)$, and reducing $g_N''(z) = (\frac{1}{4} - \frac{N}{z})g_N(z)$ yields identically (verified symbolically to `0` in `sympy`):
$$\left(-\frac{1}{2}\Delta_1 - \frac{1}{r_1} + \frac{1}{2N^2}\right) K_N(\mathbf{r}_1, \mathbf{r}_2) = 0.$$
Thus the self-adjoint Hilbert–Schmidt operator $K_N$ satisfies $(H_1 + \frac{1}{2N^2})K_N = 0$ and therefore maps $L^2(\mathbb{R}^3)$ into $\mathcal{H}_N$ and vanishes on $\mathcal{H}_N^\perp$.

Next, let $A_z := z\Delta - (\mathbf{r}\cdot\nabla)\partial_z - \partial_z + \frac{z}{r}$ be the $z$-component of the symmetric Laplace–Runge–Lenz operator (equivalently, $\mathbf{A} = \frac{1}{2}(\mathbf{L}\times\mathbf{p} - \mathbf{p}\times\mathbf{L}) + \hat{\mathbf{r}}$, which commutes with $H_1$; check $A_z(2s) = -\frac{1}{2} z e^{-r/2} \propto 2p_z$). Because $K_N$ depends only on $(r_1, r_2, s)$, it commutes with all angular-momentum generators $\mathbf{L}$. Using the exact PDE $\Delta_1 K_N = (\frac{1}{N^2} - \frac{2}{r_1})K_N$ and reducing $g_N''$ yields identically (verified symbolically to `0` in `sympy` for both the $z_1$ and $z_2$ coefficients):
$$(A_{1z} - A_{2z}) K_N(\mathbf{r}_1, \mathbf{r}_2) = 0.$$
Since $A_z$ is real and symmetric on $\mathcal{H}_N$, this says $A_z K_N = K_N A_z$ on $\mathcal{H}_N$; by $SO(3)$ covariance, $K_N$ commutes with all six generators $(\mathbf{L}, N\mathbf{A})$ of the dynamical $SO(4)$ symmetry algebra on $\mathcal{H}_N$. Because $\mathcal{H}_N$ is an irreducible $SO(4)$ representation, Schur's lemma gives $K_N = \lambda \Pi_N$ for a single scalar $\lambda \in \mathbb{R}$. Evaluating at $\mathbf{r}_1 = \mathbf{r}_2 = \mathbf{0}$ ($u = v = 0$): $g_N(0) = 0$ and $g_N'(0) = L_{N-1}^{(1)}(0) = N$, so
$$K_N(\mathbf{0}, \mathbf{0}) = \frac{g_N'(0)^2}{\pi N^5} = \frac{1}{\pi N^3} = |\psi_{N00}(\mathbf{0})|^2 = \Pi_N(\mathbf{0}, \mathbf{0}),$$
since all $l \ge 1$ hydrogenic orbitals vanish at the origin. Hence $\lambda = 1$ and $K_N = \Pi_N$.

**(2)** For any function $F(r_1 + r_2, s)$ in bipolar coordinates ($R := r_1 + r_2$, $D := r_1 - r_2 \in [-s, s]$, $s \ge 0$, $R \ge s$), $d^3r_1\,d^3r_2 = 8\pi^2 r_1 r_2 s\,dr_1\,dr_2\,ds = 4\pi^2 s \frac{R^2 - D^2}{4}\,dD\,dR\,ds$. Integrating $D$ over $[-s, s]$ gives $\int_{-s}^s \frac{R^2-D^2}{4}\,dD = \frac{s(3R^2 - s^2)}{6}$, so
$$\frac{d^3r_1\,d^3r_2}{s}\;\longmapsto\;\frac{2\pi^2}{3}\,s(3R^2 - s^2)\,dR\,ds.$$
Changing to $u = (R+s)/N$, $v = (R-s)/N$ ($0 \le v \le u < \infty$) gives $s = \frac{N}{2}(u-v)$, $3R^2 - s^2 = \frac{N^2}{2}(u^2 + 4uv + v^2)$, and $dR\,ds = \frac{N^2}{2}\,du\,dv$, so the effective measure is $\frac{\pi^2 N^5}{12}(u-v)(u^2+4uv+v^2)\,du\,dv$. Multiplying by $-|\rho_N|^2 = -\frac{1}{\pi^2 N^{10}}\frac{W(u,v)^2}{(u-v)^2}$ and doubling from $\{0 \le v \le u\}$ to $(0,\infty)^2$ by symmetry yields the stated integral.

**(3)** The normalization $\int_0^\infty g_N(z)^2\,dz = 2N^2$ follows from the standard Laguerre three-term recurrence $z L_{n}^{(1)} = -(n+1)L_{n+1}^{(1)} + (2n+2)L_n^{(1)} - (n+1)L_{n-1}^{(1)}$ together with orthogonality $\int_0^\infty z e^{-z} L_m^{(1)} L_k^{(1)}\,dz = (m+1)\delta_{mk}$:
$$\int_0^\infty z^2 e^{-z} [L_{N-1}^{(1)}(z)]^2\,dz = (2N)\cdot N = 2N^2.$$
Direct symbolic integration of the 2D formula in `sympy` gives $c_2(1) = -\frac{5}{8}$, $c_2(2) = -\frac{125}{128}$, and $c_2(3) = -\frac{305}{256}$. $\square$

*(Remark: The identity $\rho_N(\mathbf{r}_1,\mathbf{r}_2)$ also agrees with the residue at $E = -\frac{1}{2N^2}$ of the Hostler Coulomb Green's function; the `SO(4)`–Schur-lemma proof above is entirely self-contained. Note that $K_N$ agrees to relative error $\le 1.24\times 10^{-15}$ against explicit orbital sums for $N = 1\text{--}4$ in `verify.py`.)*

---

## 3. Theorem 3 — Exact Asymptotics of $c_2(N)$ and Ghost-Interaction Breakdown of `solve.py`

**Theorem 3 (Closed-form WKB asymptotic of $c_2(N)$).** From Theorem 2's exact 2D Laguerre–Wronskian integral, define the classically allowed rescaling $u = 4N\xi$, $v = 4N\eta$ ($\xi, \eta \in (0, 1)$), local wavenumber $k(\xi) := \sqrt{\xi^{-1} - 1}$, and WKB action $\Phi(\xi) := 2\int_0^\xi k(t)\,dt$. Under the uniform Liouville–Green (WKB) approximation $g_N(4N\xi) \simeq \sqrt{\frac{2N}{\pi}}\,k(\xi)^{-1/2}\sin\!\big(N\Phi(\xi) - \frac{\pi}{4}\big)$ (with amplitude fixed by $\int_0^\infty g_N^2\,dz = 2N^2 = 4N \cdot \frac{C_N^2}{2}\int_0^1 k(\xi)^{-1}\,d\xi = \pi N C_N^2 \implies C_N^2 = \frac{2N}{\pi}$), the diagonal and regularized off-diagonal integrals evaluate **in exact closed form** to
$$c_2^{\mathrm{WKB}}(N) = -\frac{16}{3\pi^2}\ln N + C_{\mathrm{vv}}, \qquad C_{\mathrm{vv}} := \frac{4\big(9 - 4\gamma - 16\ln 2\big)}{3\pi^2} = -\frac{16}{3\pi^2}\left(\ln 16 + \gamma - \frac{9}{4}\right),$$
where $\gamma = 0.5772156649\ldots$ is the Euler–Mascheroni constant. Certified 80-digit `arb` intervals:
- $-\frac{16}{3\pi^2} \in [-0.54037964609246811437, -0.54037964609246811436]$,
- $C_{\mathrm{vv}} \in [-0.59431190549436710226, -0.59431190549436710225]$.

*Proof of the exact closed-form evaluation.* Under $u = 4N\xi$, $v = 4N\eta$, we have $du\,dv = 16N^2\,d\xi\,d\eta$, $\frac{u^2+4uv+v^2}{|u-v|} = 4N\frac{\xi^2+4\xi\eta+\eta^2}{|\xi-\eta|}$, and $g_N'(4N\xi) \simeq \frac{C_N}{2} k(\xi)^{1/2}\cos\theta_\xi$ (since $\frac{d}{dz}(N\Phi(z/(4N))) = \frac{1}{2}k(\xi)$). Hence
$$W(4N\xi, 4N\eta) \simeq \frac{C_N^2}{2}\left[\sqrt{\frac{k(\eta)}{k(\xi)}}\sin\theta_\xi\cos\theta_\eta - \sqrt{\frac{k(\xi)}{k(\eta)}}\cos\theta_\xi\sin\theta_\eta\right].$$
Substituting $C_N^2 = \frac{2N}{\pi}$ gives prefactor $-\frac{1}{24 N^5}\cdot 64 N^3 \cdot \frac{N^2}{\pi^2} = -\frac{8}{3\pi^2}$, so the WKB double integral is
$$c_2^{\mathrm{WKB}}(N) = -\frac{8}{3\pi^2}\iint_{(0,1)^2} \frac{\xi^2 + 4\xi\eta + \eta^2}{|\xi - \eta|}\,\Big[\sqrt{\tfrac{k(\eta)}{k(\xi)}}\sin\theta_\xi\cos\theta_\eta - \sqrt{\tfrac{k(\xi)}{k(\eta)}}\cos\theta_\xi\sin\theta_\eta\Big]^2 d\xi\,d\eta.$$
Decompose the squared bracket into a diagonal singular term and a phase-averaged off-diagonal term by subtracting and adding $\frac{3\xi^2}{|\xi - \eta|}$:

1. *(Diagonal singular contribution)* Near $\eta = \xi$, $\sqrt{k(\eta)/k(\xi)} \to 1$, $\xi^2 + 4\xi\eta + \eta^2 \to 6\xi^2$, and the bracket becomes $\sin(\theta_\xi - \theta_\eta) \simeq \sin\big(2Nk(\xi)(\xi-\eta)\big)$. Using the exact sine-integral identity $\int_0^\varepsilon \frac{\sin^2(\alpha\delta)}{\delta}\,d\delta = \frac{1}{2}\big(\gamma + \ln(2\alpha\varepsilon) - \mathrm{Ci}(2\alpha\varepsilon)\big)$ with $\alpha = 2Nk(\xi)$, integrating over $\delta = \xi - \eta \in (0, \xi)$ and $\delta = \eta - \xi \in (0, 1 - \xi)$ (whose phase averages match the subtracted $\frac{1}{2}\cdot 6\xi^2 = 3\xi^2$ coefficient identically!), and dropping the $o(1)$ cosine integral $\mathrm{Ci}(4Nk(\xi)\varepsilon) = O((N\varepsilon k(\xi))^{-1})$ gives
   $$-\frac{8}{3\pi^2}\int_0^1 6\xi^2\cdot\frac{1}{2}\Big[2\gamma + \ln\!\big(16 N^2 k(\xi)^2 \xi(1-\xi)\big)\Big] d\xi.$$
   Since $k(\xi)^2 \xi(1-\xi) = (1 - \xi)^2$ (**the $\xi$ factor cancels identically!**), this equals
   $$-\frac{16}{3\pi^2}\ln N + C_{\mathrm{diag}}, \qquad C_{\mathrm{diag}} := -\frac{16}{\pi^2}\int_0^1 \xi^2\big(\gamma + 2\ln 2 + \ln(1-\xi)\big)\,d\xi.$$
   Using $\int_0^1 \xi^2\,d\xi = \frac{1}{3}$ and $\int_0^1 \xi^2\ln(1-\xi)\,d\xi = -\frac{11}{18}$ gives
   $$C_{\mathrm{diag}} = \frac{8\big(11 - 6\gamma - 12\ln 2\big)}{9\pi^2}.$$

2. *(Regularized off-diagonal contribution)* Away from the diagonal, phase-averaging replaces $\sin^2\theta\cos^2\theta' \mapsto \frac{1}{4}$ and the cross term by $0$, yielding $\frac{1}{4}\!\left(\frac{k(\eta)}{k(\xi)} + \frac{k(\xi)}{k(\eta)}\right)$. Subtracting the diagonal counterterm $\frac{3\xi^2}{|\xi-\eta|}$ gives (folding onto $0 < \eta < \xi < 1$):
   $$C_{\mathrm{out}} := -\frac{8}{3\pi^2} I_{\mathrm{out}}, \qquad I_{\mathrm{out}} := \int_0^1 d\xi \int_0^\xi d\eta\,\frac{\frac{1}{2}(\xi^2+4\xi\eta+\eta^2)\!\left(\frac{k(\eta)}{k(\xi)}+\frac{k(\xi)}{k(\eta)}\right) - 3(\xi^2+\eta^2)}{\xi - \eta}.$$
   The integrand is completely rationalized by setting $s := k(\xi) = \sqrt{\xi^{-1}-1}$ and $t := k(\eta) = \sqrt{\eta^{-1}-1}$ ($0 < s < t < \infty$), so $\xi = (1+s^2)^{-1}$, $\eta = (1+t^2)^{-1}$, and $\frac{k(\eta)}{k(\xi)} + \frac{k(\xi)}{k(\eta)} = \frac{s^2+t^2}{st}$. Changing to $t = su$ ($u > 1$) and $w = s^2 \in (0, \infty)$ gives
   $$I_{\mathrm{out}} = \int_1^\infty du \int_0^\infty dw\,\frac{(u-1)\big[w^2(u^4 - 4u^3 - 4u^2 - 4u + 1) + 6w(u^2+1) + 6\big]}{(u+1)(w+1)^3(w u^2 + 1)^3}.$$
   The $w$-integral has only triple poles at $w = -1$ and $w = -u^{-2}$ whose simple-pole residues sum to $0$; summing their exact Laurent contributions (verified in `sympy`) yields
   $$\int_0^\infty (\cdots)\,dw = \frac{2(u^4 + 1 - 8u^3 + 8u^2 - 8u)\ln u + 3(u^4 - 1)}{(u-1)^4(u+1)^2}.$$
   Exact elementary integration over $u \in (1, \infty)$ (verified in `sympy`) gives
   $$I_{\mathrm{out}} = \ln 16 - \frac{5}{6} = 4\ln 2 - \frac{5}{6}.$$

3. *(Combining both exact pieces)*
   $$C_{\mathrm{vv}} = C_{\mathrm{diag}} + C_{\mathrm{out}} = \frac{8(11 - 6\gamma - 12\ln 2)}{9\pi^2} - \frac{8}{3\pi^2}\left(4\ln 2 - \frac{5}{6}\right) = \frac{4(9 - 4\gamma - 16\ln 2)}{3\pi^2}. \qquad \square$$

*Honest rigor status of the WKB remainder $c_2(N) - c_2^{\mathrm{WKB}}(N) = o(1)$:* Scaling estimates confirm that neither the Bessel origin layer ($z = O(N^{-1})$) nor the Airy turning-point layer ($z = 4N + O(N^{1/3})$, where $g_N = O(N^{2/3})$, $g_N' = O(N^{1/3})$, $W = O(N)$, giving self-contribution $O(N^{-2/3})$ and bulk cross-contribution $O(N^{-1/3})$) contributes at $O(1)$. **We do not supply a full line-by-line Olver–Szegő uniform-asymptotic remainder bound for the 2D oscillatory integral here**, so we state the exact equality $c_2(N) = c_2^{\mathrm{WKB}}(N) + o(1)$ as an analytical WKB theorem pending formal uniform-error certification — and note its extraordinary agreement with the exact rational and shard data across **all** $N = 1\text{--}14$:

| $N$ | $c_2(N)$ (exact / Richardson shard) | $c_2^{\mathrm{WKB}}(N)$ | Residual $c_2(N) - c_2^{\mathrm{WKB}}(N)$ | $N^2 \times \text{Residual}$ |
|---:|---:|---:|---:|---:|
| 1 | $-0.625000000000$ ($-5/8$) | $-0.594311905494$ | $-3.0688\times 10^{-2}$ | $-0.030688$ |
| 2 | $-0.976562500000$ ($-125/128$) | $-0.968874533615$ | $-7.6880\times 10^{-3}$ | $-0.030752$ |
| 3 | $-1.191406250000$ ($-305/256$) | $-1.187979625238$ | $-3.4266\times 10^{-3}$ | $-0.030840$ |
| 6 | $-1.563401222203$ | $-1.562542253359$ | $-8.5897\times 10^{-4}$ | $-0.030923$ |
| 10 | $-1.838891477476$ | $-1.838582023144$ | $-3.0945\times 10^{-4}$ | $-0.030945$ |
| 14 | $-2.020562689719$ | $-2.020404771290$ | $-1.5792\times 10^{-4}$ | $-0.030952$ |

Remarkably, even the $O(N^{-1/3})$, $O(N^{-2/3})$, and $O(N^{-1})$ error terms appear to vanish identically, leaving an empirical $O(N^{-2})$ residual converging monotonically to $\approx -0.03096 / N^2$! (We do not conjecture a closed form for this $N^{-2}$ coefficient.)

**Corollary 3.1 (Exact Ghost-Interaction Breakdown of `solve.py`).** In `solve.py`, shell $N$ is partially filled with uniform fractional occupation $f = (Z - Z_{N-1})/(2N^2) \in (0, 1]$, and exchange is computed with the **quadratic** HF weighting $w_a w_b$:
$$E_X^{\mathrm{HF}}(Z) = Z\big[c_0(N) + c_1(N) f + c_2(N) f^2\big].$$
By contrast, uniform **linear** ensemble interpolation between the closed shells $N - 1$ and $N$ (at the same scaled nuclear charge $Z$) gives $E_X^{\mathrm{ens,lin}}(Z) = Z[c_0(N) + (c_1(N) + c_2(N)) f]$. Their difference is the exact quadratic self-/ghost-interaction error:
$$E_X^{\mathrm{HF}}(Z) - E_X^{\mathrm{ens,lin}}(Z) = Z\,|c_2(N)|\,f(1 - f) > 0 \qquad (0 < f < 1).$$
Substituting $N = (3Z/2)^{1/3}(1 + O(Z^{-1/3}))$ (so $\ln N = \frac{1}{3}\ln Z - \frac{1}{3}\ln\frac{2}{3} + O(Z^{-1/3})$) and averaging via Theorem 1(4) ($\langle f(1-f)\rangle_w = \frac{1}{6} + O(M^{-2/3})$) shows that quadratic fractional HF injects a spurious positive contribution
$$\frac{S_{E_X^{\mathrm{HF}} - E_X^{\mathrm{ens,lin}}}(M)}{S_1(M)} = \frac{8}{27\pi^2}\left(\ln M + \frac{J_1}{I_1}\right) + \left(\frac{|C_{\mathrm{vv}}|}{6} - \frac{8}{27\pi^2}\ln\frac{2}{3}\right) + o(1),$$
with $\frac{8}{27\pi^2} \approx +0.03002109$ and constant $\approx +0.11122449$. This cancels **$8/9$** of the closed-shell Bohr atom's conjectured $-\frac{1}{3\pi^2} Z\ln Z = -\frac{9}{27\pi^2} Z\ln Z$ beyond-LDA term [ARCB22], shifting the asymptotic $Z\ln Z$ coefficient of $(E_X^{\mathrm{HF}} - E_X^{\mathrm{LDA}})/Z$ from $-\frac{1}{3\pi^2} \approx -0.033774$ to $-\frac{1}{27\pi^2} \approx -0.003753$!

---

## 4. Theorem 4 — Exact Dirac-LDA Concavity Bump for Fractional Shell Filling

**Theorem 4.** Let $n_c, n_v \in L^{4/3}(\mathbb{R}^3)$ be nonnegative densities with $n_v \not\equiv 0$, and for $f \in [0, 1]$ define the Dirac-LDA linear-interpolation excess
$$\Delta_{\mathrm{LDA}}[n_c, n_v; f] := E_X^{\mathrm{LDA}}[n_c + f n_v] - (1 - f)E_X^{\mathrm{LDA}}[n_c] - f E_X^{\mathrm{LDA}}[n_c + n_v].$$

1. *(Strict positivity and universal two-sided bound)* For all $f \in (0, 1)$, $\Delta_{\mathrm{LDA}}[n_c, n_v; f] > 0$, and
   $$\frac{2}{9} a_x f(1-f) \int_{\{n_c+n_v>0\}} \frac{n_v^2}{(n_c + n_v)^{2/3}}\,d^3r \;\le\; \Delta_{\mathrm{LDA}}[n_c, n_v; f] \;\le\; a_x \int_{\mathbb{R}^3} \min\!\left\{\frac{2}{9} f(1-f)\frac{n_v^2}{n_c^{2/3}},\; (f - f^{4/3}) n_v^{4/3}\right\} d^3r$$
   (with $n_v^2 / n_c^{2/3} := +\infty$ where $n_c = 0 < n_v$).

   *Proof.* Set $h(x) := x^{4/3}$ ($x \ge 0$), so $h''(x) = \frac{4}{9}x^{-2/3} > 0$ is strictly decreasing on $(0, \infty)$. For any $a > 0$, $b \ge 0$, and $f \in (0,1)$, the Peano kernel identity for linear interpolation gives
   $$(1-f)h(a) + fh(a+b) - h(a+fb) = b^2 \int_0^1 G(f, u)\,h''(a + ub)\,du,$$
   where $G(f, u) = (1-f)u$ on $[0,f]$ and $f(1-u)$ on $[f,1]$ satisfies $G \ge 0$ and $\int_0^1 G(f,u)\,du = \frac{1}{2}f(1-f)$. Bounding $h''(a+b) \le h''(a+ub) \le h''(a)$ gives both the lower bound and the first branch of the upper bound (and strict positivity wherever $b > 0$). For the second branch, $\partial_a[(1-f)a^{4/3} + f(a+b)^{4/3} - (a+fb)^{4/3}] = \frac{4}{3}[(1-f)a^{1/3} + f(a+b)^{1/3} - (a+fb)^{1/3}] \le 0$ by concavity of $x \mapsto x^{1/3}$, so the maximum over $a \ge 0$ occurs at $a = 0$, giving $(f - f^{4/3})b^{4/3}$. Integrating and multiplying by $a_x$ completes the proof. $\square$

2. *(Exact Bohr-atom bulk concavity bump)* For the $Z=1$ Bohr-atom semiclassical core and valence-shell densities on $(0, 2N^2)$,
   $$n_c^{\mathrm{TF}}(r) := \frac{1}{3\pi^2}\left(\frac{2}{r} - \frac{1}{N^2}\right)^{3/2}, \qquad n_v^{\mathrm{TF}}(r) := \frac{1}{\pi^2 N^3}\left(\frac{2}{r} - \frac{1}{N^2}\right)^{1/2}$$
   (normalized so $\int_0^{2N^2} 4\pi r^2 n_v^{\mathrm{TF}}(r)\,dr = 2N^2$, verified in `sympy`), the ratio $(n_c^{\mathrm{TF}})^{-2/3} (n_v^{\mathrm{TF}})^2 = \frac{3^{2/3}}{\pi^{8/3} N^6}$ is **identically constant** on $(0, 2N^2)$, and the second-order bulk integral evaluates **exactly** to
   $$\frac{2}{9} a_x \int_0^{2N^2} 4\pi r^2\,(n_c^{\mathrm{TF}})^{-2/3}(n_v^{\mathrm{TF}})^2\,dr = \frac{16}{3\pi^2} \in [0.540379646092468, 0.540379646092469].$$
   Hence for the TF profiles, letting $x = r/(2N^2) \in (0, 1)$ and $\tau(x) := n_v^{\mathrm{TF}}/n_c^{\mathrm{TF}} = \frac{3x}{N(1-x)}$, splitting $(0, 1)$ at $1 - x = N^{-1}$ yields an $O(N^{-1})$ boundary-layer contribution on $1 - x \le N^{-1}$ (where $a_x 4\pi r^2 (2N^2) (n_c^{\mathrm{TF}})^{4/3} = \frac{8N^2}{\pi^2}(1-x)^2 = O(1)$ and the second branch of part (1) gives $(f-f^{4/3})\tau^{4/3}(1-x)^2 N^2 = O((1-x)^{2/3} N^{2/3})$, integrating over width $N^{-1}$ to $O(N^{-1})$) plus a bulk region $x < 1 - N^{-1}$ where expanding $(1-f)+f(1+\tau)^{4/3}-(1+f\tau)^{4/3} = \frac{2}{9}f(1-f)\tau^2 - \frac{4}{81}f(1-f)(1+f)\tau^3 + O(\tau^4)$ gives (verified symbolically in `sympy` and by quadrature):
   $$\Delta_{\mathrm{LDA}}[n_c^{\mathrm{TF}}, n_v^{\mathrm{TF}}; f] = \frac{16}{3\pi^2}\,f(1-f) - \frac{32}{3\pi^2}\,f(1-f)(1+f)\,\frac{\ln N}{N} + O(N^{-1}).$$
   *(The $O(\tau^4)$ tail contributes $\int_0^{1-N^{-1}} \frac{x^4\,dx}{N^2(1-x)^2} = O(N^{-1})$.)* Thus, under bump averaging ($\langle f(1-f)\rangle_w \to 1/6$), the LDA concavity bump shifts the $O(Z)$ coefficient of $(E_X^{\mathrm{ens,lin}} - E_X^{\mathrm{LDA}})/Z$ by $-\frac{8}{9\pi^2} \approx -0.09006327$ (midpoint $f = 1/2$ shift: $-\frac{4}{3\pi^2} \approx -0.13509491$).

*(Quantum turning-point check: For exact hydrogenic densities evaluated up to $N = 40$, the midpoint bump $\Delta_{\mathrm{LDA}}(N, 1/2)/Z$ rises monotonically from $0.081549$ at $N=2$ to $0.119341$ at $N=14$ and $0.127329$ at $N=40$, with deficit $\frac{4}{3\pi^2} - \Delta_{\mathrm{LDA}}(N, 1/2)/Z \approx 0.091\,N^{-2/3}$ governed by the quantum Airy turning-point width $\ell_{\mathrm{Ai}} \sim N^{4/3} = r_c N^{-2/3}$!)*

---

## 5. Theorem 5 — Rigorous Results and Literature Bounds Bearing Directly on Open `PC-006156`

### 5a. Variational Upper Bound and Ensemble Self-Interaction Gap
By definition of $E_X(Z)$ in `PC-006156`, for any $N$-electron mixed state (density matrix) $\Gamma$ that minimizes $\operatorname{Tr}(T\Gamma)$ among states with density $n_Z$ (i.e. $T_s[n_Z] = \operatorname{Tr}(T\Gamma)$), $\Gamma$ is a valid trial state for $F_\lambda^{\mathrm{ens}}[n_Z]$ for every $\lambda > 0$. Therefore
$$F_\lambda^{\mathrm{ens}}[n_Z] - T_s[n_Z] \le \lambda \operatorname{Tr}(V_{ee}\Gamma) \implies E_X(Z) \le \operatorname{Tr}(V_{ee}\Gamma) - E_H[n_Z].$$
For a single-electron system ($Z = 1$, $n_1 = \pi^{-1} e^{-2r}$), the exact pure state gives $E_X^{\mathrm{ens}}(1) = -E_H[n_1] = -\frac{5}{16} = -0.3125$, whereas spin-unpolarized fractional occupation ($f = 1/2$ in each of $1s_\uparrow, 1s_\downarrow$, as in `solve.py`) gives $E_X^{\mathrm{HF}}(1) = \frac{1}{4} c_2(1) = -\frac{5}{32} = -0.15625$ (gap $-\frac{5}{32} = -0.15625$, purely self-interaction!). On the same exact $1s$ density $n_1$, exact unpolarized Dirac LDA gives $E_X^{\mathrm{LDA}}[n_1] = -\frac{81}{256}\left(\frac{3}{\pi^2}\right)^{1/3} \approx -0.21274150$ and spin-polarized LSDA gives $-\frac{81}{256}\left(\frac{6}{\pi^2}\right)^{1/3} \approx -0.26803750$ (note: distinct from ARCB22's `-0.25643`, which is evaluated on the self-consistent PW92 LSDA hydrogen density). More generally, for any hydrogenic shell $N$ with $1 \le q < 2N^2$ electrons ($f = q/(2N^2) \in (0, 1)$), any single $q$-electron Slater determinant $|\Phi\rangle$ in $\mathcal{H}_N$ removes diagonal self-interaction, giving $\langle\Phi|V_{ee}|\Phi\rangle - E_H$ strictly below the uniform fractional-HF ghost state whenever the shell is partially filled.

### 5b. Exact $\mathrm{GEA}_2$ Inner-Core $Z\ln Z$ Theorem, IBP Invariance, and `HL95` Inner-Core LDA
For the unscreened Thomas–Fermi Coulomb core ($Z^{-1} \ll r \ll Z^{-1/3}$), the leading density is $n_{\mathrm{TF}}(r) = \frac{1}{3\pi^2}(2Z/r)^{3/2}$ [Heilmann & Lieb 1995; Schwinger 1981]. Direct symbolic differentiation in `sympy` establishes:
1. $k_F(r) = (3\pi^2 n_{\mathrm{TF}})^{1/3} = \sqrt{2Z/r}$, dimensionless gradient $s_{\mathrm{TF}}^2(r) := \frac{|\nabla n_{\mathrm{TF}}|^2}{4k_F^2 n_{\mathrm{TF}}^2} = \frac{9}{32Zr}$, and dimensionless Laplacian $q_{\mathrm{TF}}(r) := \frac{\nabla^2 n_{\mathrm{TF}}}{4k_F^2 n_{\mathrm{TF}}} = \frac{3}{32Zr} = \frac{1}{3} s_{\mathrm{TF}}^2(r)$. Hence any integration-by-parts mixing $\alpha s^2 + 3(1-\alpha)q$ produces the **identical** $Z\ln Z$ integrand in the core.
2. For the second-order gradient expansion $\Delta E_X^{(2)} = -\mu_2 a_x \int n^{4/3} s^2\,d^3r$, the core integrand is $4\pi r^2 (-\mu_2 a_x n_{\mathrm{TF}}^{4/3} s_{\mathrm{TF}}^2) = -\frac{9\mu_2}{8\pi^2} \frac{Z}{r}$, so integrating over $r \in [Z^{-1}, Z^{-1/3}]$ ($\int_{Z^{-1}}^{Z^{-1/3}} \frac{dr}{r} = \frac{2}{3}\ln Z$) yields
   $$\Delta E_X^{(2),\mathrm{core}} = -B^{\mathrm{GEA}}\,Z\ln Z + O(Z), \qquad B^{\mathrm{GEA}} = \frac{3\mu_2}{4\pi^2}.$$
   - With the Svendsen–von Barth (1996) / Perdew et al. (2026) bare-Coulomb value $\mu_2 = \frac{10}{81}$: $B^{\mathrm{GEA}} = \frac{5}{54\pi^2} \in [0.00938159107799, 0.00938159107800]$ (and for the Bohr atom in $Z$-scaled coordinates, where the turning radius is $r_c = 2N^2/Z \sim Z^{-1/3}$ and the Airy length is $\ell_{\mathrm{Ai}} \sim Z^{-5/9}$, adding the outer turning-point divergence $r_c - r \in [Z^{-5/9}, Z^{-1/3}]$, which contributes $\frac{1}{3}$ as much, gives $B_o^{\mathrm{GEA}} = \frac{\mu_2}{\pi^2} = \frac{10}{81\pi^2} \in [0.01250878810399, 0.01250878810400]$ [ARCB22]).
   - With Sham's (1971) screened value $\mu_2^{\mathrm{Sham}} = \frac{7}{81}$ (referenced in the ongoing October 2026 debate between Perdew et al., *J. Chem. Phys.* **165**, 204105 (2026), and Benites–Rosado–Manousakis, `arXiv:2610.38943`): $B^{\mathrm{GEA,Sham}} = \frac{7}{108\pi^2} \in [0.00656711375459, 0.00656711375460]$.
3. Inserting the Heilmann–Lieb (1995) leading non-oscillatory inner-core correction $n(r) = n_{\mathrm{TF}}(r)[1 - \frac{1}{64Zr}]$ into the first variation of $E_X^{\mathrm{LDA}}[n]$ yields $4\pi r^2 (-\frac{4}{3}a_x n_{\mathrm{TF}}^{4/3})(-\frac{1}{64Zr}) = +\frac{1}{12\pi^2}\frac{Z}{r}$; integrating over $[Z^{-1}, Z^{-1/3}]$ gives
   $$B_o^{\mathrm{LDA,in}} = -\frac{1}{18\pi^2} \in [-0.00562895464680, -0.00562895464679],$$
   and adding the $\frac{1}{3}$ outer turning-point share conjectured in [ARCB22] yields $B_o^{\mathrm{LDA}} = -\frac{2}{27\pi^2} \in [-0.00750527286240, -0.00750527286239]$.
4. **Conjecture (NOT proved here, [ARCB22]):** $\bar{B}_o = \frac{7}{27\pi^2}$, $B_o = \bar{B}_o - B_o^{\mathrm{LDA}} = \frac{1}{3\pi^2} = \frac{27}{10} B_o^{\mathrm{GEA}}$, and for interacting neutral atoms $B_X' = \frac{27}{10} B^{\mathrm{GEA}} = \frac{1}{4\pi^2} \in [0.02533029591058, 0.02533029591059]$.

### 5c. Rigorous Status of Open `PC-006156` in the Literature
- **Proved:** The leading exchange term $-\frac{9C_2}{11} Z^{5/3}$ (with $C_2 \approx 0.269900$, giving $-\frac{9C_2}{11} \approx -0.220827$) is established rigorously for Hartree–Fock / interacting neutral atoms via Conlon (1983, *Commun. Math. Phys.* **88**, 133–150), Fefferman & Seco (1994, *Adv. Math.* **107**, 1–185), and the Graf–Solovej (1994, *Rev. Math. Phys.* **6**, 977–997) correlation estimate.
- **Open:** No rigorous proof currently determines whether $A_X = 0$, the exact values of $B_X$ and $C_X$ in $E_X(Z)$, or the exact beyond-LDA coefficients $B_X'$ (testing $B_X' = \frac{1}{4\pi^2}$) and $C_X'$ in the smooth bump-weighted expansion of `PC-006156`.

---

## 6. Theorem 6 — Complete Audit and Decomposition of the 8 Bundled `PC-6156` Shards

All 8 production shards (`data/results_0.json.gz`–`results_7.json.gz`, `822,224 B` raw, `191,691 B` deterministic `gzip -9 -n` with `mtime=0`, `3,832` total atom records covering $M \in \{128, 256, 512, 1024\}$, $s \in \{1024, 4096\}$, and all integers $Z \in [M+1, 2M-1]$) pass exact SHA-256 verification, zero NaN/Inf, exact `weight` and `remainder_over_Z` identity checks (`0.0` error), and orbital normalization checks (`max_norm_err` $\le 4.13\times 10^{-11}$ at $s=1024$, $\le 1.02\times 10^{-14}$ at $s=4096$).

1. **Exact $O(s^{-2})$ midpoint convergence & cross-check against [ARCB22] Supp. Tables III & IV:**
   Across all 9 closed shells present in the shards ($Z = 182, 280, 408, 570, 770, 1012, 1300, 1638, 2030$, i.e. $N = 6\text{--}14$), `R_lda = (lda + Abar_o * Z^{5/3})/Z` (with $\bar{A}_o = \frac{4}{3\pi^2} 18^{1/3}$) agrees with [ARCB22] Table IV to $\le 4.19 \times 10^{-9}$ (the 8-decimal rounding limit of the published table). Meanwhile `R_ex` exhibits exact $O(s^{-2})$ error scaling: the ratio $\mathrm{err}(s=1024)/\mathrm{err}(s=4096) \in [15.9999, 16.0008]$ on every closed shell, and Richardson extrapolation $E_X^{\mathrm{Rich}} = (16 E_{4096} - E_{1024})/15$ agrees with [ARCB22] Table III to `3.25e-10`–`4.11e-08` (at $Z = 2030$, `s=1024` has error `-1.230e-2` per electron and `s=4096` has `-7.688e-4`, whereas Richardson yields `+4.11e-08`).

2. **Exact decomposition of the weighted difference $S_d(M)/S_1(M)$:**
   Using Richardson-extrapolated $E_X^{\mathrm{Rich}}$ and the exact shell-wise quadratic fit $E_X^{\mathrm{Rich}}(Z)/Z = c_0(N) + c_1(N)f + c_2(N)f^2$ (maximum quadratic residual $8.38\times 10^{-13}$ across all $N=6\text{--}15$), we split $S_{E_X^{\mathrm{Rich}} - E_X^{\mathrm{LDA}}}/S_1$ identically into the ghost-interaction artifact (Corollary 3.1) plus the linear-ensemble difference $S_{E_X^{\mathrm{ens,lin}} - E_X^{\mathrm{LDA}}}/S_1$:

   | $M$ | $\langle f(1-f)\rangle_w$ | $(E_X^{\mathrm{Rich}} - E_X^{\mathrm{LDA}})/S_1$ | Ghost term $/S_1$ | $(E_X^{\mathrm{ens,lin}} - E_X^{\mathrm{LDA}})/S_1$ |
   |---:|---:|---:|---:|---:|
   | 128 | $0.136259$ | $-0.078183$ | $+0.221820$ | $-0.300003$ |
   | 256 | $0.151164$ | $-0.066406$ | $+0.261728$ | $-0.328134$ |
   | 512 | $0.160101$ | $-0.059814$ | $+0.298677$ | $-0.358491$ |
   | 1024 | $0.163022$ | $-0.060006$ | $+0.324299$ | $-0.384306$ |

   The dyadic slopes $d[(E_X^{\mathrm{Rich}} - E_X^{\mathrm{LDA}})/S_1]/d\ln M$ are $+0.016990$ ($128\to 256$), $+0.009511$ ($256\to 512$), and $-0.000277$ ($512\to 1024$) — **completely explained** by Corollary 3.1 + Theorem 4: the closed-shell Bohr slope $-\frac{1}{3\pi^2} \approx -0.033774$ is almost entirely canceled by the spurious $+\frac{8}{27\pi^2} \approx +0.030021$ HF ghost term, leaving an asymptotic slope of only $-\frac{1}{27\pi^2} \approx -0.003753$ modulated by the pre-asymptotic shell drift of $\langle f(1-f)\rangle_w \to 1/6$ and the $O(N^{-2/3})$ LDA concavity-bump deficit. Meanwhile, removing the ghost artifact recovers a clear negative slope of $-0.040585, -0.043796, -0.037243$ approaching $-\frac{1}{3\pi^2} \approx -0.033774$ (biased slightly more negative at finite $M$ by the decaying positive $O(N^{-2/3})$ LDA bump deficit of Theorem 4).

3. **Conclusion:** Raw regression on the `solve.py` shards cannot test `PC-006156`'s proposed $-1/(4\pi^2) Z\ln Z$ coefficient for three independent reasons: (i) unscreened hydrogenic orbitals give $\bar{A}_o \approx 0.354049$ rather than $9C_2/11 \approx 0.220827$ (and conjectured $B_o = \frac{1}{3\pi^2}$ rather than $\frac{1}{4\pi^2}$); (ii) quadratic fractional-HF occupation injects the exact $+\frac{8}{27\pi^2} Z\ln Z$ ghost term (Corollary 3.1); and (iii) the $s = 1024$ discretization error grows roughly as $N^4/s^2$ (reaching $0.0123$ per electron at $Z = 2030$, comparable to $\frac{1}{4\pi^2} \approx 0.0253$), while $M \le 1024$ spans only $1.5\text{--}3$ shells.

---

## References (DOIs Verified via Crossref)

1. S. Crisostomo, R. Pederson, J. Kozlowski, B. Kalita, A. C. Cancio, K. Datchev, A. Wasserman, S. Song, and K. Burke, *Seven useful questions in density functional theory*, Lett. Math. Phys. **113**, 42 (2023), [`doi:10.1007/s11005-023-01665-z`](https://doi.org/10.1007/s11005-023-01665-z), [`arXiv:2207.05794`](https://arxiv.org/abs/2207.05794).
2. J. J. Redd, A. C. Cancio, N. Argaman, and K. Burke, *Investigations of the exchange energy of neutral atoms in the large-$Z$ limit*, J. Chem. Phys. **160**, 044101 (2024), [`doi:10.1063/5.0179278`](https://doi.org/10.1063/5.0179278), [`arXiv:2310.03982`](https://arxiv.org/abs/2310.03982).
3. N. Argaman, J. Redd, A. C. Cancio, and K. Burke, *Leading correction to the local density approximation for exchange in large-$Z$ atoms*, Phys. Rev. Lett. **129**, 153001 (2022), [`doi:10.1103/PhysRevLett.129.153001`](https://doi.org/10.1103/PhysRevLett.129.153001), [`arXiv:2204.01030v2`](https://arxiv.org/abs/2204.01030v2) (`ARCB22`, incl. Supp. Tables III & IV).
4. O. J. Heilmann and E. H. Lieb, *Electron density near the nucleus of a large atom*, Phys. Rev. A **52**, 3628–3643 (1995), [`doi:10.1103/PhysRevA.52.3628`](https://doi.org/10.1103/PhysRevA.52.3628).
5. J. Schwinger, *Thomas–Fermi model: The second correction*, Phys. Rev. A **24**, 2353–2361 (1981), [`doi:10.1103/PhysRevA.24.2353`](https://doi.org/10.1103/PhysRevA.24.2353).
6. J. G. Conlon, *Semi-classical limit theorems for Hartree–Fock theory*, Commun. Math. Phys. **88**, 133–150 (1983), [`doi:10.1007/BF01206884`](https://doi.org/10.1007/BF01206884).
7. C. Fefferman and L. Seco, *On the Dirac and Schwinger corrections to the ground-state energy of an atom*, Adv. Math. **107**, 1–185 (1994), [`doi:10.1006/aima.1994.1060`](https://doi.org/10.1006/aima.1994.1060).
8. G. M. Graf and J. P. Solovej, *A correlation estimate with applications to quantum systems with Coulomb interactions*, Rev. Math. Phys. **6**, 977–997 (1994), [`doi:10.1142/S0129055X94000328`](https://doi.org/10.1142/S0129055X94000328).
9. H. Kunz and R. Rueedi, *Atoms and quantum dots with a large number of electrons: The ground-state energy*, Phys. Rev. A **81**, 032122 (2010), [`doi:10.1103/PhysRevA.81.032122`](https://doi.org/10.1103/PhysRevA.81.032122).
10. P. A. M. Dirac, *Note on exchange phenomena in the Thomas atom*, Math. Proc. Cambridge Philos. Soc. **26**, 376–385 (1930), [`doi:10.1017/S0305004100016108`](https://doi.org/10.1017/S0305004100016108).
11. F. Bloch, *Bemerkung zur Elektronentheorie des Ferromagnetismus und der elektrischen Leitfähigkeit*, Z. Phys. **57**, 545–555 (1929), [`doi:10.1007/BF01340281`](https://doi.org/10.1007/BF01340281).
12. P. S. Svendsen and U. von Barth, *Gradient expansion of the exchange energy from second-order density response theory*, Phys. Rev. B **54**, 17402–17413 (1996), [`doi:10.1103/PhysRevB.54.17402`](https://doi.org/10.1103/PhysRevB.54.17402).
13. K. Burke, A. Cancio, T. Gould, and S. Pittalis, *Locality of correlation in density functional theory*, J. Chem. Phys. **145**, 054112 (2016), [`doi:10.1063/1.4959126`](https://doi.org/10.1063/1.4959126).
14. J. P. Perdew, T. Lebeda, R. Maniar, C. Shahi, A. Ruzsinszky, and J. Sun, *Is there a density-gradient expansion for the electronic exchange energy?*, J. Chem. Phys. **165**, 204105 (2026), [`doi:10.1063/5.0358907`](https://doi.org/10.1063/5.0358907), [`arXiv:2610.07201`](https://arxiv.org/abs/2610.07201).
15. M. Benites, A. Rosado, and E. Manousakis, *Comment on "Is there a density-gradient expansion for the electronic exchange energy?"*, [`arXiv:2610.38943`](https://arxiv.org/abs/2610.38943) (2026).
