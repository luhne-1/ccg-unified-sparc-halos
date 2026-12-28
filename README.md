# Computational Complexity Gravity (CCG 2.0): Unification of Bounded Local Gravitational Enhancement and Emergent Dust Halos

[![License: MIT](https://shields.io)](LICENSE)
[![Python 3.10+](https://shields.io)](https://python.org)
[![Data: SPARC](https://shields.io)](http://cwru.edu)

Official repository containing the 7-page REVTeX 4-2 manuscript (`paper3.pdf` / `paper3.tex`) and the reproducible empirical verification pipeline for **Bounded Scalar Computational Complexity Gravity (CCG 2.0)** evaluated across the complete **SPARC 175-galaxy rotation-curve database** (Lelli et al. 2016), **KiDS-1000 weak lensing** (Brouwer et al. 2021), and **BOSS/eBOSS/DESI DR1 structure growth** (Adame et al. 2025).

---

## Overview

This work demonstrates that sub-parsec gravitational anomalies, high-redshift galaxy maturation, galactic rotation curves, Mpc-scale weak lensing, and colliding cluster lensing offsets emerge from a single relativistic Aether-Scalar-Tensor (AeST)-type effective field theory (EFT) without invoking particulate cold dark matter:

1. **Quasi-Static Spatial-Gradient Sector ($\Gamma(g_{\mathrm{bar}}) \le 4/3$):** Governed by the parameter-free transition function $\mu(z) = \frac{3 + 4z}{4(1 + z)}$ with $z = g_{\mathrm{bar}} / a_0(\Theta)$ and covariantly defined $a_0(\Theta) \equiv \frac{1}{6\pi}\nabla_\mu u^\mu \to cH(z)/(2\pi)$, local gravitational enhancement saturates at $\Gamma_{\mathrm{th}} = 4/3$ for $g_{\mathrm{bar}} \ll a_0$ while preserving Big Bang Nucleosynthesis (BBN) and Solar System PPN bounds.
2. **Temporal Oscillation Sector (Emergent Cored $\theta$-Halo):** Temporal oscillations ($X > X_0$) with ultraviolet cutoff $M_{\mathrm{CCG}} \gtrsim 10^9\,\mathrm{Mpc}^{-1}$ condense into an irrotational, pressureless dust fluid ($w_\theta \to 0$, $c_s^2 \to 0$, $\rho_\theta \propto a^{-3}$) free of ghost and gradient instabilities. Residual wave/virial velocity dispersion sets a finite effective Jeans scale that suppresses central density cusps, yielding an effective $n=1$ Lane--Emden polytropic core in low-mass dwarfs and a virialized cored halo profile in massive spirals:
   $$v_{\mathrm{halo},\theta}(R) = v_\infty \sqrt{1 - \frac{\arctan(R/r_c)}{R/r_c}}$$

### Key Empirical Results (Full SPARC 175-Galaxy Sample)

All global theory constants ($\Gamma_{\mathrm{th}} = 4/3$, $a_0 = cH_0/(2\pi) = 3425.0\,(\mathrm{km/s})^2/\mathrm{kpc}$) and stellar mass-to-light ratios ($\Upsilon_{\mathrm{disk}} = 0.50$, $\Upsilon_{\mathrm{bul}} = 0.70$) are held **strictly fixed** across all galaxies. Following standard $\Lambda\mathrm{CDM}$ and cored-halo modeling practice, two emergent halo parameters $(v_\infty, r_c)$ are fitted per galaxy across **3,389 valid radial data points** (incorporating disk, gas, and 1,141 non-zero bulge velocity measurements):

| Model / Sector | Global Velocity RMSE | RAR Residual Scatter ($\sigma$) |
| :--- | :---: | :---: |
| **1. Pure Newtonian Baryons ($\Gamma = 1$)** | 58.62 km/s | — |
| **2. Local Gradient Sector Only ($\Gamma \le 4/3$)** | 50.67 km/s | — |
| **3. Unified CCG 2.0 (Eq. 15: Boost + $\theta$-Halo)** | **11.05 km/s** | **0.1002 dex** |

![Unified CCG 2.0 SPARC Verification](paper3_sparc_unification.png)

---

## v1.1.0 Update: Universal Scaling Laws & Parameter Reduction

To audit overfitting and reduce halo degrees of freedom across the 175 SPARC galaxies (3,389 data points), we extracted global power-law scaling relations from the unconstrained fits (Model A):
- **Core–Velocity Relation:** $r_c = 1.923\,(v_\infty / 100\,\mathrm{km/s})^{1.135}\,\mathrm{kpc}$ (implying nearly universal central core density $\rho_0$)
- **Baryonic Tully–Fisher (BTF) Lock:** $v_\infty = 113.84\,(M_{\mathrm{bar}} / 10^{10}\,M_\odot)^{0.25}\,\mathrm{km/s}$

| Model Variant | Free Halo Params ($k$) | Global RMSE [km/s] | RAR Scatter [dex] | Total $\chi^2$ |
| :--- | :---: | :---: | :---: | :---: |
| Newtonian Baryons Only | 0 | 58.62 | 0.3087 | 1,378,403 |
| CCG Local Boost Only ($\Gamma \le 4/3$) | 0 | 50.79 | 0.2833 | 1,019,231 |
| Model A: 2-Param $(v_\infty, r_c)$ | 350 | 11.01 | 0.0999 | 15,046 |
| Model B: 1-Param ($v_\infty$ + Scaling) | 177 | 15.49 | 0.1392 | 38,700 |
| **Model C: 1-Param (BTF + $r_c$)** | **176** | **13.56** | **0.1187** | **28,518** |
| Model D3-opt: 0-Param ($M_{\mathrm{bar}} + R_{\mathrm{bar}}$) | 4 | 22.16 | 0.1880 | 122,462 |

![Universal Scaling Laws and Parameter Reduction](sparc_scaling_4panel.png)

---

## v1.2.0 Update: First-Principles Audits & Multi-Scale Discriminators

To separate parameter-free predictions from empirical fits and resolve scale consistency across the CCG 2.0 series, we introduce four multi-scale benchmarks:
- **Dwarf Core--Cusp vs. Virialized Halos (SPARC):** Across $18$ feedback-free low-mass dwarfs ($V_{\max} < 60\,\mathrm{km/s}$, $266$ points), the effective $n=1$ Lane--Emden polytrope yields $\chi^2 = 517.85$ vs. $\chi^2 = 619.43$ for two-parameter $\Lambda\mathrm{CDM}$ NFW cusps ($\Delta\chi^2 = -101.58$, **$10.1\sigma$**). Across all $175$ SPARC galaxies ($3,389$ points), virialized cored $\theta$-halos achieve $\chi^2 = 15,046$ vs. $\chi^2 = 20,433.57$ for NFW ($\Delta\chi^2 = -5,387.57$; global $\Delta\mathrm{BIC} = -5,424.87$).
- **KiDS-1000 Mpc-Scale Weak Lensing Split:** Holding $a_0 = cH_0/(2\pi)$ fixed, a one-parameter sweep of the early-type circumgalactic hot gas ratio $f_{\mathrm{CGM}} = M_{\mathrm{CGM}}/M_* \in \{0, 0.25, 0.50, 0.75, 1.00\}$ monotonically improves the full-covariance lensing RAR fit ($\chi^2_{\mathrm{cov}}: 231.08 \to 83.65$, $\Delta\chi^2_{\mathrm{cov}} = -147.43$).
- **Cosmological Linear Growth $f\sigma_8(z)$:** Matches 6dFGS, SDSS, BOSS, eBOSS, and DESI DR1 ($\chi^2 = 9.52 / 13\,\mathrm{dof}$ vs. $\Lambda\mathrm{CDM}$ $\chi^2 = 9.49$), while excluding unscreened $4/3$ cosmological growth ($\chi^2 = 39.47$) at **$5.5\sigma$**.
- **Dark-Matter-Free Systems Forecast ($N = 11$):** Across TDGs, outer GCs, and NGC 1052-DF2/DF4 with a $15\%$ stellar $M/L$ systematic floor, the weighted mean $\Gamma_{\mathrm{obs}} = 1.172 \pm 0.133$ excludes standard MOND ($\chi^2 = 145.11$) at **$11.8\sigma$** and forecasts a **$10.7\sigma$** exclusion of $\Lambda\mathrm{CDM}$ ($\Gamma = 1.00$) at $\pm 3\%$ velocity precision (ELT / TMT / Gaia).

![First-Principles Benchmarks](paper3_strict_fp.png)
![Cosmological Structure Growth](ccg_cosmological_fsigma8.png)

---

## Related Works in the CCG 2.0 Series

* **Paper I (Sub-Parsec Scale):** K. Nagata, *Testing Bounded Scalar Computational Complexity Gravity against Gaia DR4 Ultra-Wide Binaries*, Zenodo DOI: [10.5281/zenodo.25059221](https://doi.org/10.5281/zenodo.25059221) (2026).
* **Paper II (High-z Cosmology):** K. Nagata, *Cosmological Evolution of the Bounded Holographic Threshold a₀(z) = cH(z)/(2π) in Scalar CCG 2.0*, Zenodo DOI: [10.5281/zenodo.25097900](https://doi.org/10.5281/zenodo.25097900) (2026).
* **Paper III (Galactic Scale — This Repo):** K. Nagata, *Unification of Bounded Local Gravitational Enhancement and Emergent Dust Halos from Computational Complexity Gravity*, Zenodo DOI: [10.5281/zenodo.25293043](https://doi.org/10.5281/zenodo.25293043) (2026).
* **Paper IV (Statistical Mechanics):** K. Nagata, *Statistical-Mechanical Origin and Universal Data Collapse of Bounded Gravity*, Zenodo DOI: [10.5281/zenodo.25332628](https://doi.org/10.5281/zenodo.25332628) (2026).
* **Paper V (Full-Sky CMB):** K. Nagata, *Full-Sky Relativistic Boltzmann Verification of Bounded Scalar CCG 2.0*, Zenodo DOI: [10.5281/zenodo.25412850](https://doi.org/10.5281/zenodo.25412850) (2026).

---

## Repository Structure

```text
.
├── paper3.tex                          # LaTeX source of the 7-page manuscript (REVTeX 4-2, v1.2.1)
├── paper3.pdf                          # Compiled 7-page manuscript PDF (v1.2.1)
├── reproduce_all.sh                    # Master shell script executing all v1.2.1 benchmarks
├── verify_paper3_sparc.py              # Baseline SPARC 175-galaxy verification script (Model A)
├── verify_sparc_scaling.py             # Hierarchical parameter-reduction script (Models A–D)
├── verify_sparc_rbar_model_d3.py       # Zero-parameter R_bar scaling verification script (Model D3)
├── make_4panel_fig.py                  # Script generating the 4-panel scaling figure (Fig. 2)
├── compute_exact_global_bic.py         # Full 175-galaxy NFW vs. CCG 2.0 chi2 & global BIC audit
├── run_first_principles_audit.py       # Effective n=1 Lane-Emden polytrope & KiDS CGM audit
├── run_600_audit_zero_bias.py          # Sensitivity sweeps across universal k_J and f_CGM
├── verify_kids_exact_cov.py            # Full covariance matrix (C^-1) weak-lensing test
├── verify_ccg_cosmological_growth.py   # Linear perturbation ODE integration for f*sigma8(z)
├── verify_halo_free_strict_audit.py    # Audit of 11 dark-matter-free systems & ELT/TMT forecast
├── fix_fp_fig.py                       # Generator script for Figure 3 (paper3_strict_fp.png)
├── sparc_scaling_summary.csv           # Per-galaxy fit parameters and chi^2 table (175 galaxies)
├── paper3_sparc_unification.png        # Figure 1: Two-panel baseline SPARC verification
├── sparc_scaling_4panel.png            # Figure 2: Four-panel scaling laws & parameter reduction
├── paper3_strict_fp.png                # Figure 3: DDO 154 n=1 polytrope & KiDS-1000 CGM split
├── ccg_cosmological_fsigma8.png        # Figure 4: Linear growth rate f*sigma8(z) vs. DESI/BOSS
├── ccg_data/
│   ├── sparc_table1_tsv.txt            # Official VizieR SPARC Table 1 dataset (J/AJ/152/157)
│   └── sparc_table2_tsv.txt            # Official VizieR SPARC Table 2 dataset (J/AJ/152/157)
├── kids_lensing_data/                  # KiDS-1000 ESD profiles & covariance matrices (Brouwer+ 2021)
├── CITATION.cff                        # Machine-readable citation metadata
├── requirements.txt                    # Python package dependencies
├── LICENSE                             # MIT License
└── README.md                           # Documentation and reproduction instructions
```

---

## How to Reproduce the Results

### 1. Prerequisites
Ensure Python 3.10 or higher is installed along with the standard scientific computing packages:

```bash
pip install -r requirements.txt
```

### 2. Run the Baseline & v1.1.0 Scripts
```bash
python verify_paper3_sparc.py
python verify_sparc_scaling.py
python verify_sparc_rbar_model_d3.py
python make_4panel_fig.py
```

### 3. Run the Full v1.2.0 First-Principles & Multi-Scale Suite
To reproduce all benchmarks across SPARC, KiDS-1000, BOSS/eBOSS/DESI DR1, and dark-matter-free systems along with Figures 3 and 4, run:

```bash
bash reproduce_all.sh
```

---

## Data Attribution & References

* **SPARC Database:** Lelli, F., McGaugh, S. S., & Schombert, J. M. (2016), *"SPARC: Mass Models for 175 Disk Galaxies with Spitzer Photometry and Accurate Rotation Curves"*, The Astronomical Journal, 152, 157. (VizieR Catalog: `J/AJ/152/157`)
* **KiDS-1000 Weak Lensing:** Brouwer, M. M. *et al.* (2021), *Astronomy & Astrophysics*, 650, A113.
* **DESI DR1 Structure Growth:** Adame, A. G. *et al.* (DESI Collaboration) (2025), *JCAP*, 02, 021.
* **Relativistic AeST Framework:** Skordis, C., & Złośnik, T. (2021), *Physical Review Letters*, 127, 161302.

---

## Citation

If you use this code, data pipeline, or theoretical formulation in your research, please cite:

```bibtex
@article{Nagata2026_CCG_Unification,
  author  = {Nagata, K.},
  title   = {Unification of Bounded Local Gravitational Enhancement and Emergent Dust Halos from Computational Complexity Gravity},
  year    = {2026},
  doi     = {10.5281/zenodo.25293043},
  note    = {Zenodo Preprint / Repository (v1.2.1)}
}
```

## License

This project is licensed under the MIT License — see the [LICENSE](LICENSE) file for details.
## AI Assistance & Transparency Disclosure

This research series, including the theoretical formulations, LaTeX manuscripts, and Python/C verification pipelines, was developed through an iterative human–AI collaborative workflow using Large Language Models (LLMs). The human author conceived the core conceptual direction, guided the multi-scale verification strategy, and executed the data analysis pipelines, while AI tools assisted in mathematical derivation, CLASS Boltzmann code implementation, and manuscript drafting. All data, scripts, and reproduction pipelines are openly provided here for independent verification and exploration by the community.
