# Computational Complexity Gravity (CCG 2.0): Unification of Bounded Local Gravitational Enhancement and Emergent Dust Halos

[![License: MIT](https://shields.io)](LICENSE)
[![Python 3.10+](https://shields.io)](https://python.org)
[![Data: SPARC](https://shields.io)](http://cwru.edu)

Official repository containing the manuscript (`paper3.pdf` / `paper3.tex`) and the reproducible empirical verification pipeline (`verify_paper3_sparc.py`) for **Bounded Scalar Computational Complexity Gravity (CCG 2.0)** evaluated across the complete **SPARC 175-galaxy rotation-curve database** (Lelli et al. 2016).

---

## Overview

This work demonstrates that sub-parsec gravitational anomalies, high-redshift galaxy maturation, galactic rotation curves, and colliding cluster lensing offsets emerge from a single relativistic disformal action without invoking non-baryonic dark matter particles:

1. **Quasi-Static Spatial-Gradient Sector ($\Gamma(g_{\mathrm{bar}}) \le 4/3$):** Governed by the parameter-free transition function $\mu(z) = \frac{3 + 4z}{4(1 + z)}$ with $z = g_{\mathrm{bar}} / a_0$ and $a_0 = cH_0/(2\pi)$, local gravitational enhancement saturates at $\Gamma_{\mathrm{th}} = 4/3$ for $g_{\mathrm{bar}} \ll a_0$ while preserving Big Bang Nucleosynthesis (BBN) and Solar System bounds.
2. **Temporal Oscillation Sector (Emergent Cored $\theta$-Halo):** Temporal oscillations ($X > X_0$) condense into an irrotational, pressureless dust fluid ($w_\theta \to 0$, $c_s^2 \to 0$, $\rho_\theta \propto a^{-3}$) free of ghost and gradient instabilities. The small non-zero sound speed sets a finite Jeans scale $\lambda_J$ that suppresses central density cusps, yielding a cored halo velocity profile:

$$v_{\mathrm{halo},\theta}(R) = v_\infty \sqrt{1 - \frac{\arctan(R/r_c)}{R/r_c}}$$

### Key Empirical Results (Full SPARC 175-Galaxy Sample)

All global theory constants ($\Gamma_{\mathrm{th}} = 4/3$, $a_0 = cH_0/(2\pi) = 3425.0\,(\mathrm{km/s})^2/\mathrm{kpc}$) and stellar mass-to-light ratios ($\Upsilon_{\mathrm{disk}} = 0.50$, $\Upsilon_{\mathrm{bul}} = 0.70$) are held **strictly fixed** across all galaxies. Following standard $\Lambda\mathrm{CDM}$ and cored-halo modeling practice, two emergent halo parameters $(v_\infty, r_c)$ are fitted per galaxy across **3,389 valid radial data points** (incorporating disk, gas, and 1,141 non-zero bulge velocity measurements):

| Model / Sector | Global Velocity RMSE | RAR Residual Scatter ($\sigma$) |
| :--- | :---: | :---: |
| **1. Pure Newtonian Baryons ($\Gamma = 1$)** | $58.62\text{ km/s}$ | — |
| **2. Local Gradient Sector Only ($\Gamma \le 4/3$)** | $50.67\text{ km/s}$ | — |
| **3. Unified CCG 2.0 (Eq. 15: Boost + $\theta$-Halo)** | **$11.05\text{ km/s}$** | **$0.1002\text{ dex}$** |

![Unified CCG 2.0 SPARC Verification](paper3_sparc_unification.png)

---

## Related Works in the CCG 2.0 Series

* **Paper I (Sub-Parsec Scale):** K. Nagata, *Gaia DR4 Ultra-Wide Binaries & Scalar CCG 2.0*, Zenodo DOI: [10.5281/zenodo.25240680](https://doi.org/10.5281/zenodo.25240680) (2026).
* **Paper II (High-z Cosmology):** K. Nagata, *Bounded Scalar CCG 2.0 and JWST High-z Galaxies*, Zenodo DOI: [10.5281/zenodo.25129480](https://doi.org/10.5281/zenodo.25129480) (2026).
* **Paper III (Unified Theory & Galactic Halos):** K. Nagata, *Unification of Bounded Local Gravitational Enhancement and Emergent Dust Halos from Computational Complexity Gravity*, Zenodo DOI: [10.5281/zenodo.25293044](https://doi.org/10.5281/zenodo.25293044) (2026).
* **Paper IV (Statistical Mechanics & Data Collapse):** K. Nagata, *Statistical-Mechanical Origin and Universal Data Collapse of Bounded Gravity*, Zenodo DOI: [10.5281/zenodo.25332629](https://doi.org/10.5281/zenodo.25332629) (2026).
* **Paper V (CMB Boltzmann Verification, v1.1.0):** K. Nagata, *Full-Sky Relativistic Boltzmann Verification of Bounded Scalar Computational Complexity Gravity (CCG 2.0)*, Zenodo DOI: [10.5281/zenodo.25412851](https://doi.org/10.5281/zenodo.25412851) (2026).


---

## Repository Structure

```text
.
├── paper3.tex                     # LaTeX source of the manuscript (REVTeX 4.2)
├── paper3.pdf                     # Compiled 4-page manuscript PDF
├── verify_paper3_sparc.py         # Reproducible SPARC 175-galaxy verification script
├── paper3_sparc_unification.png   # Two-panel publication figure (NGC 3198 & Global RAR)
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
  doi     = {10.5281/zenodo.25293044},
  url     = {https://doi.org/10.5281/zenodo.25293044}
}
```

## License

This project is licensed under the MIT License — see the [LICENSE](LICENSE) file for details.
