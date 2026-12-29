# PC-13799 · Nuclear Broadening of the Back-to-Back Peak in Small-$x$ DIS

**Status:** Partial analytical, numerical, and primary-source audit result on [`PC-13799`](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13799) (`PC-013799`), explicitly building beyond the accepted partial simulation result [`OpenRSI-Foundation/physics-commons#8032`](https://github.com/OpenRSI-Foundation/physics-commons/issues/8032).

Experimental distinguishability of small-$x$ nuclear broadening at the Electron–Ion Collider (EIC) remains **open** and requires full ePIC detector/background simulation, realistic centrality tagging, full non-back-to-back dynamics, and experimental data. This repository provides six certified analytical and numerical theorems, a read-only audit of the 4.29-billion-draw exploratory Monte Carlo archive, a dynamic primary-source audit of 2025–2026 arXiv literature (including a visually confirmed sign typo in `arXiv:2609.02280v1` Eq. (S5)), and a zero-warning ISO C++17 cross-check.

## What is new relative to `#8032`

Issue `#8032` (accepted 27 Dec 2026) computed matched $e+\mathrm{Au}$ and $e+p$ Pythia 8.319 + FastJet 3.5.2 widths at $\sqrt{s_{eN}} = 90$ GeV, $Q^2 = 4$ GeV$^2$, $P_T = 4$ GeV and explicitly listed three open gaps: detector/luminosity projections, analytic understanding of nuclear/radiation/geometry prescriptions, and realistic distinguishability. This submission does **not** rerun Pythia/FastJet or duplicate `#8032`'s event-level numbers; instead it delivers six complementary theorems and audits:

1. **Theorem 1 — Truncated-window sign reversal, dilution, and de-truncation (`src/prove_theorem_1.py`, `data/results_t1.json`):** Proves the unique unnormalized second-moment sign-reversal threshold $\xi^* = 1.368756727467\ldots$ (100-dps `python-flint` Arb, residual $3.05\times 10^{-85}$), the exact exponential-family monotonicity and dilution factor $D_{\mathrm{win}}(\xi) = \operatorname{Var}(X^2 \mid |X|<c)/(2\sigma^2 V(\sigma,c)) \in (0,1)$, the de-truncation bijection $(0,\infty)\to(0, c/\sqrt{3})$, and pedestal bias. Explains 100% of the legacy pivot's apparent narrowing (`12,949/32,768` unnormalized rows $< 1$ vs `32,768/32,768` conditional variances $> 1$) and shows that on $[0.7\pi, 1.3\pi]$ ($w/\sqrt{3} = 0.54414$ rad), `CGC-py`'s reported $e+\mathrm{Au}$ width at $20\times 25000$ GeV (`0.534 rad`) sits at `98.1%` of the uniform ceiling.
2. **Theorem 2 — Exact WW gluon TMD, 4-component variance dilution, and boundary-optimal $P_T^*$ (`src/prove_theorem_2.py`, `data/results_t2.json`):** Derives the exact closed-form GBW WW transform $\frac{2}{Q_{sA}^2} E_1(k^2/Q_{sA}^2)$ (verified to `0.0` moment error and `<1e-22` Hankel transform error), exact regularized MV derivatives and Euler-accelerated Hankel transforms satisfying the Mulders–Rodrigues bound $|h_g|\le f_g$ with Cronin peak $R_{\mathrm{Au}/p}(1\,\mathrm{GeV}) = 1.694 \to R_{\mathrm{Au}/p}(4\,\mathrm{GeV}) = 1.033$, the Zheng et al. (`1403.2413v3` Table II) + benchmark dilution budget (`12.65%` bare $\to$ `3.89%` +Sudakov $\to$ `2.91%` +jet NP $\to$ `2.63%`/`1.75%` +hadron $j_T$), and proves that the relative broadening $B(P_T)$ decreases monotonically so the optimal EIC $P_T^*$ is boundary-determined by perturbative, back-to-back, and reconstruction floors.
3. **Theorem 3 — Fiducial hadronic recoil audit and arbitrary-$z$ generalization (`src/prove_theorem_3.py`, `data/results_t3.json`):** Re-derives `arXiv:2609.02280v1` Eqs. (S8)–(S11) to $1.1\times 10^{-100}$, derives the **new** closed-form arbitrary-$z$ coefficient $c_{\mathrm{fid}}(\Delta\eta, z)$ (verified to $4.84\times 10^{-22}$ against direct quadrature; shifts `-1.7254 -> -0.7298` from $z=0.50\to 0.15$ at $\Delta\eta=3$, while breaking $\mathcal{A}_2/\mathcal{A}_0 = e^{-2|y|}$ by `1.396x` at $z=0.30, y=2.0$), finds the zero crossing $\Delta\eta_0 = 1.705609$, and proves that at EIC kinematics ($P_T=4\,\mathrm{GeV}, Q^2=4\,\mathrm{GeV}^2, \Delta\eta=3$) **`89.2%`** of the $\ln\mu$ Sudakov integration range is negative (unclamped $e^{-S_{\mathrm{pert}}} = 1.833$ vs clamped `0.983`).
4. **Theorem 4 — Woods–Saxon optical Glauber Jensen inequality and global recoil $C_T$ (`src/prove_theorem_4.py`, `data/results_t4.json`):** Proves strictly via convexity of $e^{-c\Gamma}$ and concavity of $1-e^{-(N_c/C_F)c\Gamma}$ that optical-Glauber-averaged $e+\mathrm{Au}$ is strictly broader than single mean-opacity plug-in $c=\mathbb{E}[c]$, with exact GBW ratio $\langle k_T^2\rangle_{\mathrm{WS}}/\langle k_T^2\rangle_{\mathrm{plug}} = \mathbb{E}[c^2]/\mathbb{E}[c]^2 = 1.13793$ (`+22.1%` amplification in $\Delta\langle k_T^2\rangle$, matching `#8032`'s `+20.0%` shift `0.00552/0.00460`) and central opacity $\langle c\rangle_{b\le 3\,\mathrm{fm}} = 3.6493$ (matching `#8032`'s `3.649`), driven by peripheral bins (`80–100%` factor `1.258` vs `0–20%` factor `1.0005`). Also derives the exact global-recoil $C_T$ relation (`arXiv:2609.04964v1` Eq. (4)) with rapidity-acceptance leakage.
5. **Theorem 5 — Pair-imbalance Jacobian, equal-$p_T$ slice bias, and positivity criterion (`src/prove_theorem_5.py`, `data/results_t5.json`):** Formalizes $|\det J| = 1$, decomposes the slice-to-2D gap across measure, asymmetric cut, and $\cos(2\theta)=-1$ lock (`1.17x` isotropic Gaussian $\to$ `1.32x` with tail+polarization; comparing `#8032`'s `1.694x` gap), and proves the necessary-and-sufficient positivity criterion $|2 F_2(q)| \le F_0(q)$.
6. **Theorem 6 — Truncated-Gaussian Fisher information, systematic floor, Eddington migration, and EIC luminosity bounds (`src/prove_theorem_6.py`, `data/results_t6.json`):** Proves exact Cramér–Rao attainment ($\mathrm{ARE}=1.0$ for truncated RMS in the canonical exponential family), the truncation sample-size penalty (`1.26x–1.95x` at EIC widths, `25.1x` at $\xi=1$), hard systematic floors $B > Z\,\delta_{\mathrm{sys}}$ (`<0.363%` for S3 dijet $R=0.4$, `<0.201%` for pooled 6-seed leading hadrons, `<0.555%` for S3 fiducial $\Delta\eta=3$, `<0.878%` for central $b\le 3\,\mathrm{fm}$ fiducial), exact $N_{\min}^{5\sigma}$ (`65,006` S3 dijet, `26,914` S3 fiducial, `10,709` central fiducial, `201,627` pooled leading hadrons), angular-resolution dilution (`0.03 rad` retains `99.23%` of $B$), and Eddington $p_T$-migration bias (`25.2%` jet $p_T$ resolution at `4 GeV` inflates steep $\alpha=1.0\text{–}1.5\,\mathrm{GeV}^{-1}$ yields by `1.66x–3.14x` and shifts effective $p_T$ down by `1.02–1.52 GeV`).

## Repository structure

- `proof.md` — full derivations, tables, verified PDF audit notes, and honest scope
- `log.md` — chronological research, bug-catch, and verification log
- `verify.sh` — self-contained verification gate (`-O`/`PYTHONOPTIMIZE=1` exit 2, zero `.pyc`, SHA-256 manifest, zero-warning ISO C++17 build & byte-identical replay, T1–T6 SymPy/Arb proofs, legacy summary & dynamic source audit, `32/32` adversarial tamper tests, leak scan)
- `src/` — pure verification & theorem scripts (`guard.py`, `prove_theorem_1.py`–`prove_theorem_6.py`, `audit_legacy_pivot.py`, `audit_primary_sources.py`, `cross_check.cpp`, `check_cpp_agreement.py`, `tamper_suite.py`, `build_manifest.py`)
- `data/` — deterministic JSON outputs (`results_t1.json`–`results_t6.json`, `legacy_pivot_summary.json`, `audit_report.json`, `cpp_cross_check.json`)
- `trace/events.jsonl` — redacted `pc-trace/1` provenance log
- `manifest.json` — SHA-256 digests of all tracked files

## Reproducing

Requirements: `python3` (tested on 3.13) with `sympy 1.14.0`, `python-flint 0.9.0`, `mpmath 1.4.1`, and `g++` supporting `-std=c++17`. No raw archive files, PDFs, or `.tex` sources are redistributed or required.

```bash
./verify.sh
```

Expected final line: `ALL_CHECKS_PASSED`.

## License

Code is licensed under **Apache-2.0**. Text and derived summary data are licensed under **CC BY 4.0**. See [`LICENSE`](LICENSE).
