# Computational Complexity Gravity (CCG 2.0): Unification of Bounded Local Gravitational Enhancement and Emergent Dust Halos

[![License: MIT](https://shields.io)](LICENSE)
[![Python 3.10+](https://shields.io)](https://python.org)
[![Data: SPARC](https://shields.io)](http://cwru.edu)

Official repository containing the manuscript (`paper3.pdf` / `paper3.tex`) and the reproducible empirical verification pipeline (`verify_paper3_sparc.py`) for **Bounded Scalar Computational Complexity Gravity (CCG 2.0)** evaluated across the complete **SPARC 175-galaxy rotation-curve database** (Lelli et al. 2016).

---

## Overview

This work demonstrates that sub-parsec gravitational anomalies, high-redshift galaxy maturation, galactic rotation curves, and colliding cluster lensing offsets emerge from a single relativistic disformal action without invoking non-baryonic dark matter particles:

1. **Quasi-Static Spatial-Gradient Sector (\(\Gamma(g_{\mathrm{bar}}) \le 4/3\)):** Governed by the parameter-free transition function \(\mu(z) = \frac{3 + 4z}{4(1 + z)}\) with \(z = g_{\mathrm{bar}} / a_0\) and a₀ = cH₀/(2π), local gravitational enhancement saturates at \(\Gamma_{\mathrm{th}} = 4/3\) for \(g_{\mathrm{bar}} \ll a_0\) while preserving Big Bang Nucleosynthesis (BBN) and Solar System bounds.
2. **Temporal Oscillation Sector (Emergent Cored θ-Halo):** Temporal oscillations (X > X₀) condense into an irrotational, pressureless dust fluid (\(w_\theta \to 0\), \(c_s^2 \to 0\), \(\rho_\theta \propto a^{-3}\)) free of ghost and gradient instabilities. The small non-zero sound speed sets a finite Jeans scale \(\lambda_J\) that suppresses central density cusps, yielding a cored halo velocity profile:
   \[v_{\mathrm{halo},\theta}(R) = v_\infty \sqrt{1 - \frac{\arctan(R/r_c)}{R/r_c}}\]

### Key Empirical Results (Full SPARC 175-Galaxy Sample)

All global theory constants (\(\Gamma_{\mathrm{th}} = 4/3\), \(a_0 = cH_0/(2\pi) = 3425.0\,(\mathrm{km/s})^2/\mathrm{kpc}\)) and stellar mass-to-light ratios (\(\Upsilon_{\mathrm{disk}} = 0.50\), \(\Upsilon_{\mathrm{bul}} = 0.70\)) are held **strictly fixed** across all galaxies. Following standard ΛCDM and cored-halo modeling practice, two emergent halo parameters \((v_\infty, r_c)\) are fitted per galaxy across **3,389 valid radial data points** (incorporating disk, gas, and 1,141 non-zero bulge velocity measurements):

| Model / Sector | Global Velocity RMSE | RAR Residual Scatter (σ) |
| :--- | :---: | :---: |
| **1. Pure Newtonian Baryons (Γ = 1)** | 58.62 km/s | — |
| **2. Local Gradient Sector Only (Γ ≤ 4/3)** | 50.67 km/s | — |
| **3. Unified CCG 2.0 (Eq. 15: Boost + θ-Halo)** | **11.05 km/s** | **0.1002 dex** |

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

## Related Works in the CCG 2.0 Series

* **Paper I (Sub-Parsec Scale):** K. Nagata, *Gaia DR4 Ultra-Wide Binaries & Scalar CCG 2.0 (v1.1.0)*, Zenodo DOI: [10.5281/zenodo.25240680](https://doi.org/10.5281/zenodo.25240680) (2026).
* **Paper II (High-z Cosmology):** K. Nagata, *Bounded Scalar CCG 2.0 and JWST High-z Galaxies (v1.1.0)*, Zenodo DOI: [10.5281/zenodo.25129480](https://doi.org/10.5281/zenodo.25129480) (2026).
* **Paper III (Galactic Scale — This Repo):** K. Nagata, *Unified Relativistic Scalar-Khronon Action & SPARC Halos (v1.1.0)*, Zenodo DOI: [10.5281/zenodo.25446297](https://doi.org/10.5281/zenodo.25446297) (2026).
* **Paper IV (Statistical Mechanics):** K. Nagata, *Statistical-Mechanical Origin and Universal Data Collapse of Bounded Gravity (v1.1.0)*, Zenodo DOI: [10.5281/zenodo.25451469](https://doi.org/10.5281/zenodo.25451469) (2026).
* **Paper V (Full-Sky CMB):** K. Nagata, *Full-Sky Relativistic Boltzmann Verification of Bounded Scalar CCG 2.0 (v1.1.0)*, Zenodo DOI: [10.5281/zenodo.25436594](https://doi.org/10.5281/zenodo.25436594) (2026).


---

## Repository Structure

```text
.
├── paper3.tex                     # LaTeX source of the manuscript (REVTeX 4.2, v1.1.0)
├── paper3.pdf                     # Compiled 6-page manuscript PDF (v1.1.0)
├── verify_paper3_sparc.py         # Baseline SPARC 175-galaxy verification script (Model A)
├── verify_sparc_scaling.py        # Hierarchical parameter-reduction script (Models A–D)
├── verify_sparc_rbar_model_d3.py  # Zero-parameter R_bar scaling verification script (Model D3)
├── make_4panel_fig.py             # Script generating the 4-panel scaling figure
├── sparc_scaling_summary.csv      # Per-galaxy fit parameters and chi^2 table (175 galaxies)
├── paper3_sparc_unification.png   # Figure 1: Two-panel baseline SPARC verification
├── sparc_scaling_4panel.png       # Figure 2: Four-panel scaling laws & parameter reduction
├── ccg_data/
│   └── sparc_table2_tsv.txt       # Official VizieR SPARC Table 2 dataset (J/AJ/152/157)
├── LICENSE                        # MIT License
└── README.md                      # Documentation and reproduction instructions
```

---

## How to Reproduce the Results

### 1. Prerequisites
Ensure Python 3.10 or higher is installed along with the standard scientific computing packages:

```bash
pip install numpy pandas scipy matplotlib
```

### 2. Run the Verification Script
Execute the verification script from the root directory:

```bash
python verify_paper3_sparc.py
```

### 3. Run the v1.1.0 Parameter-Reduction & Scaling Analysis
To reproduce Table I and Figure 2 (`sparc_scaling_4panel.png`), run:

```bash
python verify_sparc_scaling.py
python verify_sparc_rbar_model_d3.py
python make_4panel_fig.py
```

The script parses `ccg_data/sparc_table2_tsv.txt` (including `Vgas`, `Vdisk`, and `Vbulge`), excludes unphysical inner gas-depression points where $v_{\mathrm{bar}}^2 \le 0$, performs weighted nonlinear least-squares optimization (`scipy.optimize.least_squares`) for $(v_\infty, r_c)$ per galaxy, prints the summary statistics, and regenerates `paper3_sparc_unification.png`.

---

## Data Attribution & References

* **SPARC Database:** Lelli, F., McGaugh, S. S., & Schombert, J. M. (2016), *"SPARC: Mass Models for 175 Disk Galaxies with Spitzer Photometry and Accurate Rotation Curves"*, The Astronomical Journal, 152, 157. (VizieR Catalog: `J/AJ/152/157/table2`)
* **Relativistic AeST Framework:** Skordis, C., & Złośnik, T. (2021), *Physical Review Letters*, 127, 161302.

---

## Citation

If you use this code, data pipeline, or theoretical formulation in your research, please cite:

```bibtex
@article{Nagata2026_CCG_Unification,
  author  = {Nagata, K.},
  title   = {Unification of Bounded Local Gravitational Enhancement and Emergent Dust Halos from Computational Complexity Gravity},
  year    = {2026},
  note    = {Zenodo Preprint / Repository}
}
```

## License

This project is licensed under the MIT License — see the [LICENSE](LICENSE) file for details.
