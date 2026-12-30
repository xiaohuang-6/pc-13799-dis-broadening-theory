# Certified Analytical, Statistical, and Primary-Source Results on PC-13799

**Problem:** [PC-13799 · Nuclear broadening of the back-to-back peak in small-$x$ DIS](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13799) (`PC-013799`).

**Scope:** Strict **partial result**. We build beyond the accepted simulation study [`OpenRSI-Foundation/physics-commons#8032`](https://github.com/OpenRSI-Foundation/physics-commons/issues/8032) by providing exact analytical theorems, 100-dps `python-flint` Arb / `mpmath` certificates, a fully reproducible audit of the exploratory 4.29-billion-draw Monte Carlo benchmark (exact standalone C++17 generator and seeds in `src/legacy_pivot_gen.cpp`), a dynamic primary-source audit of 2025–2026 arXiv papers, and an independent zero-warning ISO C++17 cross-check. We do **not** claim an experimental discovery, a full ePIC GEANT4 detector simulation, or a closed non-back-to-back NLO event-generator prediction.

---

## Theorem 1 — Truncated-Window Sign Reversal, Monotonicity, Dilution & De-Truncation

Consider a centered Gaussian azimuthal or transverse-momentum fluctuation $X \sim \mathcal{N}(0, \sigma^2)$ observed on a symmetric window $|X| < c$ with dimensionless cutoff $\xi \equiv c/\sigma > 0$, standard normal PDF $\phi(x) = e^{-x^2/2}/\sqrt{2\pi}$, and acceptance $P(\xi) = \operatorname{erf}(\xi/\sqrt{2})$.

### 1.1 Exact truncated moments (SymPy-verified)

$$
M_2(\sigma, c) \equiv \mathbb{E}\!\left[X^2 \mathbf{1}_{|X|<c}\right] = \sigma^2\bigl[P(\xi) - 2\xi\phi(\xi)\bigr],
$$

$$
M_4(\sigma, c) \equiv \mathbb{E}\!\left[X^4 \mathbf{1}_{|X|<c}\right] = \sigma^4\bigl[3P(\xi) - 2\xi(\xi^2+3)\phi(\xi)\bigr],
$$

with conditional variance $V(\sigma, c) \equiv M_2/P = \sigma^2 \eta(\xi)$, where $\eta(\xi) = 1 - 2\xi\phi(\xi)/P(\xi) = \frac{1}{3}\xi^2 - \frac{2}{45}\xi^4 + \frac{2}{945}\xi^6 + \mathcal{O}(\xi^8)$.

### 1.2 Unnormalized sign-reversal theorem

Differentiating $M_2$ with respect to $\sigma^2$ yields

$$
\frac{\partial M_2}{\partial(\sigma^2)} = g(\xi) \equiv P(\xi) - \xi(\xi^2 + 2)\phi(\xi), \qquad g'(\xi) = \xi^2(\xi^2 - 1)\phi(\xi).
$$

Since $g(0^+) = 0$, $g'(\xi) < 0$ on $(0,1)$, $g'(\xi) > 0$ on $(1,\infty)$, and $\lim_{\xi\to\infty} g(\xi) = 1$, there exists a **unique** positive root $\xi^* > 1$:

$$
\xi^* = 1.36875672746697808420164913162549024477819667288521270901369733595818427293\ldots
$$

certified with residual $|g(\xi^*)| = 3.05\times 10^{-85}$ (100-dps Arb) and maximum unnormalized variance $M_2(\sigma^*, c)/c^2 = 0.21399916$ at $\sigma^*/c = 1/\xi^* = 0.73059002$. Whenever $\xi < \xi^*$, adding positive nuclear broadening $\Delta\sigma^2 > 0$ **decreases** the unnormalized truncated second moment $M_2$, mimicking narrowing.

### 1.3 Conditional monotonicity and exact dilution factor

Because the truncated Gaussian forms a one-parameter canonical exponential family with natural parameter $\theta = -1/(2\sigma^2)$ and sufficient statistic $T(x) = x^2$,

$$
\frac{\partial V}{\partial(\sigma^2)} = \frac{\operatorname{Var}(X^2 \mid |X|<c)}{2\sigma^4} \in (0, 1) \quad \forall\, c > 0,\ \sigma > 0.
$$

Thus $V(\sigma, c)$ is **strictly increasing** in $\sigma^2$ everywhere — sign reversal never occurs once normalized by $P(\xi)$. However, window truncation still suppresses the relative broadening via the exact dilution factor

$$
D_{\mathrm{win}}(\xi) \equiv \frac{\partial \ln\sqrt{V}}{\partial \ln\sigma} = \frac{\sigma^2}{V}\frac{\partial V}{\partial(\sigma^2)} = \frac{e_4 - e_2^2}{2 e_2} \in (0, 1),
$$

where $e_k \equiv \mathbb{E}[Z^k \mid |Z|<\xi]$ for $Z \sim \mathcal{N}(0,1)$. Moreover, $\sigma \mapsto \sqrt{V(\sigma, c)}$ is a strict bijection $(0, \infty) \to (0, c/\sqrt{3})$, enabling unique Gaussian de-truncation. On the uniform-pedestal mixture $p(x) = (1-\lambda)p_{\mathrm{sig}}(x) + \lambda/(2w)$ on $[-w,w]$, $V_{\mathrm{tot}} = (1-\lambda)V_{\mathrm{sig}} + \lambda w^2/3$; at $w=0.3\pi$ and $\sigma_{\mathrm{sig}}=0.35$ rad, even a $5\%$ unsubtracted pedestal shifts $\sigma_{\mathrm{obs}}$ by $+0.01304$ rad ($+3.84\%$).

### 1.4 Diagnostic application to published EIC windows ($w = 0.3\pi = 0.94248$ rad, ceiling $w/\sqrt{3} = 0.54414$ rad)

| Published benchmark | $\sigma_{\mathrm{obs}}$ (rad) | De-truncated $\tilde\sigma$ (rad) | Inflation | $\xi_{\mathrm{true}}$ | $D_{\mathrm{win}}$ | $\partial M_2/\partial\sigma^2$ |
|---|---:|---:|---:|---:|---:|---:|
| `#8032` S0 bare WW ($ep$) | `0.15166` | `0.15166` | `0.00%` | `6.2144` | `1.0000` | `+1.0000` |
| `#8032` S1 WW+Sudakov ($ep$) | `0.27927` | `0.28061` | `+0.48%` | `3.3587` | `0.9505` | `+0.9360` |
| `#8032` S3 dijet $R=0.4$ ($ep$) | `0.33917` | `0.34924` | `+2.97%` | `2.6986` | `0.8089` | `+0.7310` |
| `#8032` S3 fiducial $\Delta\eta=3$ ($ep$) | `0.35248` | `0.36674` | `+4.04%` | `2.5699` | `0.7656` | `+0.6652` |
| `#8032` S3 leading hadrons ($ep$) | `0.35764` | `0.37385` | `+4.53%` | `2.5210` | `0.7479` | `+0.6381` |
| `2609.03434v2` Fig. 8 $ep$ $20\times 250$ GeV | `0.430` | `0.50744` | `+18.01%` | `1.8573` | `0.4638` | `+0.2172` |
| `2609.03434v2` Fig. 8 $e\mathrm{Au}$ $20\times 250$ GeV | `0.463` | `0.61307` | `+32.41%` | `1.5373` | `0.3247` | `+0.0549` |
| `2609.03434v2` Fig. 7/8 $ep$ $20\times 1000$ GeV | `0.467` | `0.62998` | `+34.90%` | `1.4960` | `0.3078` | `+0.0393` |
| `2609.03434v2` Fig. 7/8 $ep$ $20\times 25000$ GeV | `0.518` | `1.10329` | `+112.99%` | **`0.8542`** | **`0.0994`** | **`-0.0389`** |

In the visually inspected Fig. 8 of `arXiv:2609.03434v2` (PDF p. 20), the reported $[0.7\pi, 1.3\pi]$ shift paradoxically shrinks from `+0.033 rad` ($20\times 250$: `0.430 -> 0.463`, `85.1%` of ceiling) to `+0.021 rad` ($20\times 1000$: `0.467 -> 0.488`, `89.7%` of ceiling) to `+0.016 rad` ($20\times 25000$: `0.518 -> 0.534`, **`98.1%`** of ceiling). Under a Gaussian diagnostic (noting the true `CGC-py` distribution has non-Gaussian tails and a small pedestal), the de-truncated widths expand from `+0.106` (`+20.8%`) to `+0.115` (`+18.3%`) to `+0.675` rad (`+61.2%`), and `#8032` S3 dijet $R=0.4$ de-truncates from `B_obs = 1.82%` to `B_true = 2.28%` (`0.797x` suppression).

### 1.5 Reproducible audit of the exploratory 4.29-billion-draw MC benchmark (`src/legacy_pivot_gen.cpp`)

The standalone zero-warning generator `src/legacy_pivot_gen.cpp` (extracted verbatim from the `id==13799` branch of the original multi-problem driver, preserving the unused `x = 2U - 1` draw per iteration so the RNG stream is untouched) samples $p = (0.15+u)G_1 + 0.35 G_2$, $q = p + v G_3$, $A = p^2\mathbf{1}_{|p|<c}$, $B = q^2\mathbf{1}_{|q|<c}$ on `32,768` rows (`4` tasks $\times$ `8,192` rows $\times$ `131,072` draws = `4,294,967,296` draws) using `std::mt19937_64` with exact per-row seed

$$
\mathrm{seed}(t, i) = (13799 \times 2^{32}) + (t \times 2^{24}) + i, \qquad t \in \{0,1,2,3\},\quad i \in \{0,\ldots,8191\},
$$

`std::uniform_real_distribution<double>`, and `std::normal_distribution<double>` (GCC/libstdc++ `14.3.0`, `-std=c++17 -O3 -fopenmp -march=native -Wall -Wextra -Wpedantic -Werror` — all four files reproduced **byte-identically** on Slurm job `64190108`; exact bit-level replay depends on libstdc++ and FMA flags, while all statistical counts hold on any conforming C++17 implementation). Running `python3 -B src/audit_legacy_pivot.py --source-dir <dir> --verify` on the regenerated files reproduces `data/legacy_pivot_summary.json` byte-for-byte with SHA-256 digests:
- Task 0 (`c=0.6`): `b47d88d412980a4e962450ee435a77d87d8b4fde167ceb8c94f43a73a6eb7b7e`
- Task 1 (`c=1.1`): `fa8084ca7e3751b0a3c372e71a36519139e34703ece46297b77661edd8c1d5fc`
- Task 2 (`c=1.6`): `5b15c3fd74fbda3dcb63b834e792edc7006a85b182ac596531856af2c96bd1d1`
- Task 3 (`c=2.1`): `e8e14afbf40effc082f890d22fe7eeee49cdf506966170abdfd22edaf6f021ea`

| Task | Cut $c$ | Observed `ratio < 1` | Exact on sampled $(u,v)$ | Theorem 1 box integral | $>5\sigma$ sign match | Conditional var $>1$ | Paired pull RMS $z$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | `0.6` | `7,743` (`94.52%`) | `7,978` (`97.39%`) | `97.41%` | `6,091 / 6,091` | `8,192 / 8,192` | `1.01205` |
| 1 | `1.1` | `4,179` (`51.01%`) | `4,289` (`52.36%`) | `52.25%` | `5,631 / 5,631` | `8,192 / 8,192` | `1.00964` |
| 2 | `1.6` | `956` (`11.67%`) | `792` (`9.67%`) | `10.28%` | `6,062 / 6,062` | `8,192 / 8,192` | `0.99255` |
| 3 | `2.1` | `71` (`0.87%`) | `0` (`0.00%`) | `0.00%` | `7,530 / 7,530` | `8,192 / 8,192` | `1.00741` |

The legacy Monte Carlo is statistically **unbiased** (`25,314/25,314` $>5\sigma$ exact sign match; `|z|<=2` in `95.24%–95.59%`, `|z|<=3` in `99.63%–99.83%`); its apparent narrowing (`12,949/32,768` rows) is purely the unnormalized truncation artifact proved above.

---

## Theorem 2 — Exact WW Gluon TMD, Variance-Dilution Budget & Boundary-Optimal $P_T^*$

### 2.1 Closed-form GBW and regularized MV Weizsäcker–Williams TMDs

With dipole opacity $\Gamma(b)$ and adjoint factor $N_c/C_F = 9/4$, the coordinate-space WW correlators are $\mathcal{W}_{\pm}(b) = \frac{1-e^{-(N_c/C_F)\Gamma(b)}}{\Gamma(b)}(\Gamma'' \pm \Gamma'/b)$.

- **GBW ($\Gamma = \frac{1}{4}Q_s^2 b^2$):** SymPy proves $\Gamma'' + \Gamma'/b = Q_s^2$ and $\Gamma'' - \Gamma'/b \equiv 0$ (identically zero linearly polarized gluon TMD). The normalized momentum-space WW TMD has the exact closed form $f_{\mathrm{WW}}^{\mathrm{GBW}}(k) = \frac{2}{Q_{sA}^2} E_1(k^2/Q_{sA}^2)$, with $\int_0^\infty k\,dk\,f_{\mathrm{WW}} = 1$ and $\langle k^2\rangle = Q_{sA}^2/2$ (verified to `0.0` error and `<1e-22` Hankel transform agreement).
- **Regularized MV ($\Gamma = \frac{1}{4}Q_s^2 b^2 \ln(u + e)$, $u = 1/(b\Lambda_{\mathrm{IR}})$):** SymPy verifies the exact closed forms
  $$\Gamma'' + \frac{\Gamma'}{b} = Q_s^2\!\left[\ln(u+e) - \frac{u(4u+3e)}{4(u+e)^2}\right], \qquad \Gamma'' - \frac{\Gamma'}{b} = -Q_s^2\frac{u(2u+e)}{4(u+e)^2} < 0.$$
  Euler-accelerated Bessel-zero Hankel transforms (`Q_{s0,p}^2 = 0.104 GeV^2`, `Lambda_IR = 0.241 GeV`, `c_Au = 2.67`) satisfy positivity and the Mulders–Rodrigues bound $|h_g| \le f_g$ at every $k_T \in [0.5, 4.0]$ GeV, with $h_g/f_g$ rising from `0.143` (`0.5 GeV`) $\to$ `0.629` (`1.0 GeV`) $\to$ `0.971` (`4.0 GeV`) and nuclear modification $R_{\mathrm{Au}/p} = f_{\mathrm{Au}}/(c f_p)$ exhibiting a Cronin peak `1.694` at `1.0 GeV` relaxing to `1.033` at `4.0 GeV`.

### 2.2 Exact 4-component additive variance-dilution budget & Zheng et al. (`1403.2413v3` Table II)

In the small-angle approximation, fragmentation contributes $\sigma_{h,\mathrm{frag}}^2 = \frac{\langle j_T^2\rangle}{2 P^2}(z_1^{-2}+z_2^{-2})$, and additive variance components yield $B = \sqrt{1 + \Delta\sigma_{\mathrm{nuc}}^2/\sigma_{p,\mathrm{tot}}^2} - 1 = \frac{1}{2}\epsilon - \frac{1}{8}\epsilon^2 + \mathcal{O}(\epsilon^3)$. Re-analyzing the visually confirmed `1403.2413v3` Table II (PDF p. 9; away-side RMS ratios `0.25, 0.72, 0.81, 1.00`) gives marginal variance shares of `6.25%` intrinsic $k_T$, **`45.59%`** ISR, `13.77%` FSR, and **`34.39%`** $p_T^{\mathrm{frag}}$. At the $\sqrt{s}=90$ GeV, $P=4$ GeV benchmark anchored to `#8032` S0/S1:

| Stage | $\sigma_p$ (rad) | $\sigma_{\mathrm{Au}}$ (rad) | $\Delta\sigma$ (rad) | $B$ | Nuclear variance share |
|---|---:|---:|---:|---:|---:|
| Bare WW partons (`S0`) | `0.15166` | `0.17084` | `+0.01918` | `12.65%` | `100.0%` |
| `+` WW Sudakov (`S1`) | `0.27927` | `0.29013` | `+0.01086` | `3.89%` | `29.5%` |
| `+` Jet NP ($2g_\Lambda$) `+` `0.04` rad res | `0.32341` | `0.33283` | `+0.00943` | `2.91%` | `22.0%` |
| `+` `0.03` rad detector res | `0.32479` | `0.33418` | `+0.00939` | `2.89%` | `21.8%` |
| `+` Hadron $j_T^2=0.18$, $z=(0.60,0.50)$ | `0.34076` | `0.34972` | `+0.00896` | `2.63%` | `19.8%` |
| `+` Hadron $j_T^2=0.18$, $z=(0.40,0.30)$ | `0.41910` | `0.42642` | `+0.00732` | `1.75%` | `13.1%` |

### 2.3 Boundary-optimal $P_T^*$ theorem at the EIC gold endpoint ($\sqrt{s_{eN}} = 89$ GeV)

With $x_g = (Q^2 + 4P_T^2)/(ys)$, $Q_{sT}^2(x_g) = c_T Q_{s0}^2 (x_0/x_g)^\lambda$ ($\lambda > 0$), Parisi–Petronzio Sudakov variance $q_{\mathrm{Sud}}^2 \propto P_T^{2\beta}$ ($\beta \ge 0$), and $P_T$-independent $q_{\mathrm{frag}}^2$, SymPy confirms $\frac{d}{dP_T}[(Q^2+4P_T^2)^\lambda (B_s P_T^{2\beta} + B_f)] > 0$ strictly for all $P_T > 0$. Thus relative broadening $B(P_T)$ decreases monotonically (`18.44%` at $P_T=2$ GeV to `5.58%` at $P_T=10$ GeV at $Q^2=2\,\mathrm{GeV}^2, y=0.85$), proving that the optimal EIC hard scale $P_T^*$ is **boundary-determined** by the perturbative ($P_T \gtrsim \text{few } Q_{sA}$), back-to-back ($q_T/P_T$), and jet/hadron reconstruction floors (around $P_T \approx 3\text{–}4$ GeV, where $x_g = 0.0056\text{–}0.0098$).

---

## Theorem 3 — Exact Audit & Arbitrary-$z$ Generalization of Fiducial Hadronic Recoil (`arXiv:2609.02280v1`)

1. **Exact verification of Eqs. (S8)–(S11):** Direct Poisson quadrature reproduces `2609.02280v1` Eq. (S8) to `1.14e-100` ($\mathcal{A}_0$) and `3.57e-102` ($\mathcal{A}_2$), and SymPy verifies $dc_{\mathrm{fid}}/d\Delta\eta = -[\mathcal{A}_0(\Delta\eta/2)+\mathcal{A}_0(-\Delta\eta/2)]/(4C_F)$ identically. Values: $c_{\mathrm{fid}}(1) = 1.273616$ (`1.27` pub.), $c_{\mathrm{fid}}(2) = -0.431324$ (`-0.431` pub.), $c_{\mathrm{fid}}(3) = -1.725427$ (`-1.73` pub.), $c_{\mathrm{fid}}(4) = -2.907985$, with unique zero crossing $\Delta\eta_0 = 1.705609$ and large-$\Delta\eta$ slope $-C_A/(2C_F) = -9/8 = -1.125$.
2. **New arbitrary-$z$ closed form (both jets inside, $\Delta\eta > |\ln\frac{z}{1-z}|$):** With $d = \frac{1}{2}\ln\frac{z}{1-z}$ and $a_\pm = \Delta\eta/2 \mp d > 0$,
   $$c_{\mathrm{fid}}(\Delta\eta, z) = \frac{1}{2C_F}\!\left[C_A\!\left(-\Delta\eta - \ln(1-e^{-2a_+}) - \ln(1-e^{-2a_-}) - \ln[z(1-z)]\right) - 2\!\left(C_F - \frac{C_A}{2}\right)\ln\!\left(1 - \frac{\cosh^2 d}{\cosh^2(\Delta\eta/2)}\right)\right].$$
   Verified to reduce identically to Eq. (S11) at $z=1/2$ (`diff=0` symbolically, `6.3e-81` in Arb) and to match direct rapidity integration at $z=0.30, \Delta\eta=3.0$ to **`4.84e-22`**. Shifting $z$ from $0.50 \to 0.30 \to 0.20 \to 0.15$ raises $c_{\mathrm{fid}}(\Delta\eta=3)$ from `-1.7254` to `-1.4864 -> -1.0909 -> -0.7298` (`+0.996`), and **breaks** the symmetric $\mathcal{A}_2/\mathcal{A}_0 = e^{-2|y|}$ suppression (at $z=0.30, y=2.0$, $\mathcal{A}_2/\mathcal{A}_0 = 0.02557$ vs $0.01832$, a **`1.396x`** enhancement of the competing soft-gluon harmonic).
3. **Negative-kernel clamping crisis at small-$x$ EIC:** In `2609.02280v1` Eq. (7), at `Lin & Zhou`'s benchmark ($P_T=15, Q=10$ GeV, $n_f=5$), $\mu_{\mathrm{crit}} = 4.086$ GeV and **`44.0%`** of the $\ln\mu$ range at $b=5\,\mathrm{GeV}^{-1}$ is negative. At EIC small-$x$ ($P_T=4, Q^2=4\,\mathrm{GeV}^2, n_f=3$), $\mu_{\mathrm{crit}} = 0.932$ GeV and **`89.2%`** of the $\ln\mu$ range at $b=5\,\mathrm{GeV}^{-1}$ is negative — unclamped gives **anti-Sudakov** $e^{-S_{\mathrm{pert}}(5)} = 1.833$ vs clamped `0.983` (versus dijet $R=0.4$'s `0.144`). Furthermore, switching $n_f=5\to 3$ shifts $-2\beta_0$ by $-2/9 = -0.2222$.
4. **Visually confirmed typo (`AUD-02`):** `arXiv:2609.02280v1` PDF p. 7 Eq. (S5) prints $\exp(+Q_h^2 b^2/12)$ without a minus sign (`4160.26` at $b=10\,\mathrm{GeV}^{-1}, Q_h=1\,\mathrm{GeV}$ vs convergent `2.404e-4` for $\exp(-Q_h^2 b^2/12)$).

---

## Theorem 4 — Single-$T_A$ Woods–Saxon Optical Glauber Averaging & Global Recoil $C_T$

1. **Exact single-$T_A$ optical-Glauber theorem (round-1 correction):** In the previous draft, Theorem 4.1 weighted the unnormalized WW correlator $\mathcal{W}_{\mathrm{WW}}(r; c) = \frac{1-e^{-(N_c/C_F)c\Gamma_p}}{\Gamma_p}(\Gamma_p''+\Gamma_p'/r)$ — which already scales as $r_{\mathrm{adj}} c (\Gamma_p''+\Gamma_p'/r) \propto T_A(b_{\mathrm{imp}})$ as $r\to 0$ — by $p_1(b_{\mathrm{imp}})\propto b_{\mathrm{imp}} T_A(b_{\mathrm{imp}})$, thereby multiplying by $T_A(b_{\mathrm{imp}})$ **twice**. We withdraw that double-weighted `1.138` second-moment ratio, the `+22.1%` (`1.2205`) shift, the "strictly broader" statement, and audit entry `AUD-06`. For single-hard-scattering $e+A$ DIS, integrating $\mathcal{W}_{\mathrm{WW}}$ over geometric area $d^2 b_{\mathrm{imp}} = 2\pi b_{\mathrm{imp}}\,db_{\mathrm{imp}}$ is identically equivalent to averaging the **individually normalized** WW distributions $f_{\mathrm{WW}}^{\mathrm{norm}}(k; c) = \widetilde{\mathcal{W}}_{\mathrm{WW}}(k; c)/c$ under the single-$T_A$ probability weight $p_1(b_{\mathrm{imp}})\,db_{\mathrm{imp}} = 2\pi b_{\mathrm{imp}} T_A(b_{\mathrm{imp}})\,db_{\mathrm{imp}}/A$. Three exact results follow:
   - **GBW second-moment invariance (`ratio === 1`):** Using $\int_0^\infty t^n E_1(t)\,dt = n!/(n+1) = (1, 1/2, 2/3)$ for $n=0,1,2$, each component has $\langle k_T^2\rangle = \frac{1}{2} r_{\mathrm{adj}} Q_{s0,p}^2 c$, so
     $$\frac{\langle k_T^2\rangle_{\mathrm{WS,single}}}{\langle k_T^2\rangle_{\mathrm{plug}(\mathbb{E}_{p_1}[c])}} = \frac{\mathbb{E}_{p_1}[c]}{\mathbb{E}_{p_1}[c]} \equiv 1, \qquad \frac{\Delta\langle k_T^2\rangle_{\mathrm{WS,single}}}{\Delta\langle k_T^2\rangle_{\mathrm{plug}(\mathbb{E}_{p_1}[c])}} \equiv 1.$$
   - **Strict convexity of the normalized WW kernel (opposite curvature to the withdrawn claim):** The normalized coordinate-space kernel $h(c) \equiv (1 - e^{-r_{\mathrm{adj}} c\Gamma_p})/c$ satisfies $h(0^+)=r_{\mathrm{adj}}\Gamma_p$ and $h''(c) = [2 - e^{-x}(x^2+2x+2)]/c^3 > 0$ for all $x = r_{\mathrm{adj}} c \Gamma_p > 0$ (since $2-e^{-x}(x^2+2x+2)$ vanishes at $0$ with derivative $x^2 e^{-x} > 0$). Thus Jensen's inequality gives $\mathbb{E}_{p_1}[h(c)] > h(\mathbb{E}_{p_1}[c])$ for all $\Gamma_p > 0$ (e.g. ratio `1.00197, 1.02674, 1.11632, 1.25590, 1.41393` at $\Gamma_p = 0.05, 0.2, 0.5, 1.0, 2.0$), just as dipole survival $S_A(c)=e^{-c\Gamma_p}$ is strictly convex ($\mathbb{E}_{p_1}[S_A] > S_A(\mathbb{E}_{p_1}[c])$). Hence the normalized single-$T_A$ WW correlator decays **slower** in dipole size $r$ than plug-in $c = \mathbb{E}_{p_1}[c]$.
   - **Fourth-moment (kurtosis) excess at fixed variance:** The small-$\Gamma_p$ expansion $h(c) = r_{\mathrm{adj}}\Gamma_p - \frac{1}{2}r_{\mathrm{adj}}^2 c\Gamma_p^2 + \frac{1}{6}r_{\mathrm{adj}}^3 c^2\Gamma_p^3 + \cdots$ and $\langle k_T^4\rangle = \frac{2}{3} Q_{sA}^4 \propto c^2$ give
     $$\frac{\langle k_T^4\rangle_{\mathrm{WS,single}}}{\langle k_T^4\rangle_{\mathrm{plug}(\mathbb{E}_{p_1}[c])}} = \frac{\mathbb{E}_{p_1}[c^2]}{\mathbb{E}_{p_1}[c]^2} = 1 + \frac{\operatorname{Var}_{p_1}(c)}{\mathbb{E}_{p_1}[c]^2}.$$
   For $^{197}\mathrm{Au}$ ($R=6.38$ fm, $a=0.535$ fm, `n_b=128`, calibrated to $\langle c\rangle_{\mathrm{MB}}=2.67$ from `2512.21466v2` p. 6), we obtain $\rho_0 = 0.16935\,\mathrm{fm}^{-3}$, $T_A(0) = 2.1609\,\mathrm{fm}^{-2}$, and central opacity $\langle c\rangle_{b\le 3\,\mathrm{fm}} = \mathbf{3.6493}$ (matching `#8032`'s `3.649` to `0.007%`). Verified by 25-dps `mpmath.quad` (`norm=1.00000`, `k2_ratio=1.00000`, `k4_ratio=1.13793`, with centrality-bin kurtosis factors `0–20%`: `1.00049`, `20–40%`: `1.00100`, `40–60%`: `1.00271`, `60–80%`: `1.01113`, `80–100%`: `1.25813`, and `<k_T^2>` ratio `1.00000` in every bin). In a finite cut $k_T \le 3.4$ GeV ($Q_{s0}^2=0.10\,\mathrm{GeV}^2$), the heavier tail gives conditional RMS `0.54806459` vs `0.54806477` GeV (`0.99999966x`). Note that `#8032` §3.4's reported WS min-bias vs plug-in shift (`+0.00552` vs `+0.00460` rad) is **not** implied by the single-$T_A$ GBW second-moment theorem; diagnosing its origin requires inspecting `#8032`'s weighting code (not included in this repository).
2. **Global hadronic recoil $C_T$ (`arXiv:2609.04964v1` Eq. (4)):** Modeling $N_{\mathrm{acc}}$ accepted hadrons capturing recoil fraction $\eta_{\mathrm{acc}} = \sum f_i$ ($S_2 = \sum f_i^2$) with fragmentation kicks of variance $j^2$ gives $C_T^{\mathrm{indep}} = (\eta_{\mathrm{acc}}^2 - S_2)k_T^2/(S_2 k_T^2 + N_{\mathrm{acc}} j^2)$ (strictly zero at $k_T^2=0$, strictly increasing in $k_T^2$), and under exact global momentum conservation adds covariance $-\frac{N_{\mathrm{acc}}(N_{\mathrm{acc}}-1)}{N_{\mathrm{tot}}-1}j^2$. Representative $k_{T,p}=1.2\to k_{T,\mathrm{Au}}=1.45$ GeV shifts give $\Delta C_T = +0.172\text{ to }+0.220$ at $\eta_{\mathrm{acc}}=1.0$ (matching the `+0.15` to `+0.22` plateau in `2609.04964v1` Fig. 5, PDF p. 4), attenuating to `+0.045`–`+0.071` at $\eta_{\mathrm{acc}}=0.5$.

---

## Theorem 5 — Pair-Imbalance Jacobian, Equal-$p_T$ Slice Bias & Positivity Criterion

The transformation $(\mathbf{k}_1, \mathbf{k}_2) = (\mathbf{P}+\mathbf{q}/2, -\mathbf{P}+\mathbf{q}/2)$ has exact unit Jacobian $|\det J| = 1$ and $\sin a \propto Pq|\sin\theta|$, $\cos a \propto P^2 - q^2/4$. For a polarized Gaussian $F(q,\theta) \propto e^{-q^2/(2\sigma^2)}(1+2\rho_2\cos 2\theta)$, $\mathbb{E}_{2\mathrm{D}}[a^2] = (1-\rho_2)\sigma^2/P^2$. Under the $P=4$ GeV, $q\in[0.02, 3.4]$ GeV, $[L,U]=[3,5]$ GeV cuts, switching from exact 2D integration to the 1D equal-$p_T$ slice ($\theta=\pi/2, \cos 2\theta=-1$) inflates $\Delta\sigma$ by `1.171x` (isotropic Gaussian), `1.215x` (`+15%` tail), `1.277x` (`+rho_2=+0.15`), and `1.316x` (tail + $\rho_2=+0.15$), illuminating `#8032`'s `1.694x` gap (`0.00779` vs `0.00460` rad; `1.580x` even after matching $q_{\max}=3.4$ GeV, with the remaining gap from fixed hard scale and $\cos 2\theta$ structure where `cos(2*theta)` supplies `12.8%` of `#8032`'s 2D shift). Positivity $F_0(q) + 2F_2(q)\cos 2\theta \ge 0\;\forall\theta$ holds if and only if $|2F_2(q)| \le F_0(q)$.

---

## Theorem 6 — Fisher Information, Systematic Floor, Eddington Migration & EIC Luminosity Bounds

1. **Exact Cramér–Rao attainment & truncation penalty:** For truncated $\mathcal{N}(0,\sigma^2)$ on $|x|<w$, Fisher information per accepted event is $\sigma^2 I_1(\sigma;w) = \operatorname{Var}(Z^2\mid |Z|<\xi) = e_4 - e_2^2$ ($\to 2$ as $\xi\to\infty$, $\sim \frac{4}{45}\xi^4$ as $\xi\to 0$). The truncated RMS estimator attains **exact** $\mathrm{ARE} = 1.0000000$ relative to the CRLB (confirmed to `0.28%` in the 200k C++17 MC: `1.2679e-3` vs `1.2715e-3`). Relative to an untruncated sample, truncation imposes sample-size penalties of `1.26x` ($\xi=2.78$), `1.36x` ($\xi=2.63$), `1.95x` ($\xi=2.19$), `5.86x` ($\xi=1.5$), and `25.1x` ($\xi=1.0$).
2. **Exact systematic-floor theorem & required pair counts ($N_p = N_{\mathrm{Au}} = N$, $Z=5\sigma$):** No integrated luminosity achieves significance $Z$ unless $B > Z\,\delta_{\mathrm{sys}}$ strictly.

| Channel (anchored to `#8032`) | $B_{\mathrm{obs}}$ | $N_{\mathrm{each}}^{3\sigma}$ (stat) | $N_{\mathrm{each}}^{5\sigma}$ (stat) | $\mathcal{L}_{\mathrm{int}}^{5\sigma}$ (`10 pb` / `1 pb`) | Hard floor $\delta_{\mathrm{sys}}^{5\sigma}$ | $N_{\mathrm{each}}^{5\sigma}$ ($\delta_{\mathrm{sys}}=0.2\%$) |
|---|---:|---:|---:|---:|---:|---:|
| S3 dijet $R=0.4$ (min-bias) | `1.816%` | `23,403` | `65,006` | `6.50 / 65.0 fb^-1` | **`< 0.363%`** | `93,287` |
| S3 leading hadrons (seed 230) | `1.669%` | `26,395` | `73,317` | `7.33 / 73.3 fb^-1` | **`< 0.334%`** | `114,357` |
| Pooled 6-seed leading hadrons (`#8032` rev2) | `1.007%` | `72,586` | `201,627` | `20.2 / 201.6 fb^-1` | **`< 0.201%`** | **`15,428,842`** |
| S3 fiducial $\Delta\eta=3$ (min-bias) | `2.775%` | `9,689` | `26,914` | `2.69 / 26.9 fb^-1` | **`< 0.555%`** | `30,932` |
| WS central $b\le 3$ fm fiducial | `4.389%` | `3,856` | `10,709` | `1.07 / 10.7 fb^-1` | **`< 0.878%`** | `11,295` |
| `lowPT3` ($P=3, Q^2=2$) fiducial | `4.522%` | `3,473` | `9,646` | `0.97 / 9.65 fb^-1` | **`< 0.904%`** | `10,142` |

*Order-of-magnitude note:* $\mathcal{L}_{\mathrm{int}}$ columns scale inversely with the true accepted fiducial cross section (shown transparently for reference `1 pb` and `10 pb`, NOT full ePIC GEANT4 simulation).

3. **Angular resolution vs Eddington $p_T$-migration:** At $\sigma_p = 0.34$ rad, $\sigma_{\mathrm{det}} = 0.03$ rad retains `99.23%` of $B$ (only `1.56%` more events needed). By contrast, Gaussian $p_T$-resolution smearing across a steep spectrum $e^{-\alpha p_T}$ inflates accepted yields by $\exp(\alpha^2 \sigma_{p_T}^2/2)$ and shifts mean $p_T$ downward by $\alpha\sigma_{p_T}^2$: at $P_T = 4$ GeV with `25.2%` jet energy resolution (`0.50/sqrt(E) (+) 0.03`, $\sigma_{p_T} = 1.008$ GeV), $\alpha=1.0\text{–}1.5\,\mathrm{GeV}^{-1}$ produces **`1.66x–3.14x`** Eddington yield inflation and **`1.02–1.52 GeV`** downward shift.

---

## Independent ISO C++17 Cross-Check & Dynamic Primary-Source Audit

- **`src/cross_check.cpp`** (`g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror`, zero warnings, byte-identical replay): `T1 = 2.22e-16`, `T2 = 3.33e-16`, `T3 = 3.86e-16`, `T4 = 1.05e-14`, `T5 = 2.51e-08`, `T6 = 2.22e-16`. Its 200,000-event paired MC confirms `unnorm_ratio = 0.9923 < 1` (exact `0.9976`) while `cond_rms_ratio = 1.0464 > 1` (exact `1.0493`), and matches the CRLB relative SE to `0.28%`.
- **`src/audit_primary_sources.py`** (`data/audit_report.json`): `15` `checked_by_calculation` checks (**`7` flagged** programmatically, zero hardcoded booleans; `AUD-06` withdrawn in round 1) and `14` strictly separated `manual_reading_only` entries spanning all 7 card sources, all 3 `settled` items, `2609.02280v1`, `2609.02356v1`, `2611.04724v1`, `2602.15137v2`, `2607.12268v1`, `2208.13872v2`, `2405.19404v1`, `2008.04372v1`, and `#8032`. Key flags: `AUD-02` (`2609.02280v1` Eq. (S5) missing minus sign, PDF p. 7), `AUD-03` (`89.2%` negative Sudakov kernel at EIC), `AUD-04` (`2609.03434v2` `20x25000` de-truncated $\xi_{\mathrm{true}}=0.854 < \xi^*$), `AUD-08` (6-seed empirical SD `0.00302` vs seed-230 SE `0.00225`), `AUD-10` ($n_f=3$ vs $5$ $\beta_0$ shift), `AUD-11` (`c=2.67` vs `2.57`, `3.89%`), `AUD-12` (`1.694x` slice-to-2D gap).
