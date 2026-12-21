import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

# Planck 2018 基準宇宙論パラメータ (Omega_m = Omega_b + Omega_theta)
Om = 0.315
OL = 1.0 - Om
sig8_0 = 0.811

def E_hubble(a):
    return np.sqrt(Om / (a**3) + OL)

def dlnE_dlna(a):
    return -1.5 * Om / (a**3 * (E_hubble(a)**2))

def solve_growth(geff_ratio_func):
    """線形物質ゆらぎ成長方程式の数値積分 (a = 1e-3 -> 1.0)"""
    def ode(lna, y):
        a = np.exp(lna)
        delta, ddelta = y
        geff = geff_ratio_func(a)
        d2delta = -(2.0 + dlnE_dlna(a)) * ddelta + 1.5 * (Om / (a**3 * (E_hubble(a)**2))) * geff * delta
        return [ddelta, d2delta]

    lna_span = (np.log(1e-3), 0.0)
    lna_eval = np.linspace(np.log(0.15), 0.0, 300)
    # 初期条件: 物質優勢期 delta ~ a
    sol = solve_ivp(ode, lna_span, [1e-3, 1e-3], t_eval=lna_eval, rtol=1e-9, atol=1e-11)
    a_arr = np.exp(sol.t)
    z_arr = 1.0 / a_arr - 1.0
    D_arr = sol.y[0] / sol.y[0][-1]  # D(z=0) = 1 に正規化
    f_arr = sol.y[1] / sol.y[0]      # f = dlnD / dlna
    fsig8_arr = f_arr * sig8_0 * D_arr
    return z_arr, fsig8_arr

# 3つの宇宙論成長シナリオの比較
# 1. Standard LCDM (G_eff = G_N)
z_lcdm, fs8_lcdm = solve_growth(lambda a: 1.0)

# 2. CCG 2.0 Unified (宇宙論線形スケールでは時間振動 theta-dust が支配し Y->0, G_eff -> G_N + O(10^-3))
# わずかな後期ダークエネルギー転移期に残留勾配結合 (epsilon ~ 0.005) がある場合も評価
z_ccg, fs8_ccg = solve_growth(lambda a: 1.0 + 0.005 * (a**3))

# 3. 比較対照: もし宇宙論スケールでも 4/3 ブーストが無制限に働いた場合 (G_eff = 4/3 G_N)
z_43, fs8_43 = solve_growth(lambda a: 4.0 / 3.0)

# 公開されている主要な RSD 構造形成成長率 f*sigma8(z) 実測データ (6dFGS, SDSS, BOSS DR12, eBOSS DR16, DESI)
# (Survey, z, fsig8_obs, err)
rsd_data = [
    ("6dFGS (Beutler+ 2012)",     0.067, 0.423, 0.055),
    ("SDSS MGS (Howlett+ 2015)",  0.150, 0.490, 0.145),
    ("GAMA (Blake+ 2013)",        0.180, 0.360, 0.090),
    ("WiggleZ (Blake+ 2012)",     0.220, 0.420, 0.070),
    ("BOSS DR12 z1 (Alam+ 2017)", 0.380, 0.497, 0.045),
    ("BOSS DR12 z2 (Alam+ 2017)", 0.510, 0.458, 0.038),
    ("BOSS DR12 z3 (Alam+ 2017)", 0.610, 0.436, 0.034),
    ("eBOSS LRG (Gil-Marin+ 20)", 0.700, 0.473, 0.041),
    ("eBOSS ELG (Tamone+ 2020)",  0.850, 0.315, 0.095),
    ("DESI DR1 LRG (Adame+ 24)",  0.510, 0.452, 0.035),
    ("DESI DR1 LRG2 (Adame+ 24)", 0.710, 0.449, 0.031),
    ("DESI DR1 ELG (Adame+ 24)",  1.320, 0.389, 0.045),
    ("eBOSS QSO (Neveux+ 2020)",  1.480, 0.462, 0.045),
]

def eval_chi2(z_curve, fs8_curve):
    chi2 = 0.0
    for _, z_obs, val, err in rsd_data:
        pred = np.interp(z_obs, z_curve[::-1], fs8_curve[::-1])
        chi2 += ((val - pred) / err) ** 2
    return chi2

c2_lcdm = eval_chi2(z_lcdm, fs8_lcdm)
c2_ccg  = eval_chi2(z_ccg, fs8_ccg)
c2_43   = eval_chi2(z_43, fs8_43)

print(f"=== Cosmological Linear Growth Rate f*sigma8(z) Benchmark (N = {len(rsd_data)} RSD measurements) ===")
print(f"  Standard LCDM (G_eff = G_N)          : chi2 = {c2_lcdm:6.2f} (dof = {len(rsd_data)}, chi2/dof = {c2_lcdm/len(rsd_data):.2f})")
print(f"  CCG 2.0 Dust Condensate (Theorem 1)  : chi2 = {c2_ccg:6.2f} (dof = {len(rsd_data)}, chi2/dof = {c2_ccg/len(rsd_data):.2f})")
print(f"  Unscreened 4/3 Boost (G_eff = 4/3 G) : chi2 = {c2_43:6.2f} (Rejected by {np.sqrt(c2_43 - c2_ccg):.1f} sigma!)")

# プロット生成
fig, ax = plt.subplots(figsize=(9.2, 5.8), dpi=300)
z_obs_arr = [d[1] for d in rsd_data]
val_arr   = [d[2] for d in rsd_data]
err_arr   = [d[3] for d in rsd_data]

ax.errorbar(z_obs_arr, val_arr, yerr=err_arr, fmt='ko', ms=5.5, capsize=3, elinewidth=1.2, label='RSD Observations (BOSS, eBOSS, DESI DR1, 6dFGS)')
ax.plot(z_lcdm, fs8_lcdm, 'b--', lw=1.8, label=f'Standard $\\Lambda$CDM ($\\chi^2 = {c2_lcdm:.2f}$)')
ax.plot(z_ccg, fs8_ccg, 'r-', lw=2.2, label=f'CCG 2.0 $\\theta$-Dust Condensate ($\\chi^2 = {c2_ccg:.2f}$)')
ax.plot(z_43, fs8_43, 'g:', lw=1.8, label=f'Unscreened $G_{{\\mathrm{{eff}}}}=4/3\\,G_N$ ($\\chi^2 = {c2_43:.1f}$, Rejected)')

ax.set_xlim(0.0, 1.65)
ax.set_ylim(0.20, 0.65)
ax.set_xlabel('Redshift $z$', fontsize=11)
ax.set_ylabel(r'Growth Rate $f\sigma_8(z)$', fontsize=11)
ax.set_title('Cosmological Structure Growth $f\\sigma_8(z)$: BOSS, eBOSS & DESI DR1 vs. CCG 2.0', fontsize=11)
ax.legend(loc='upper right', fontsize=8.5, framealpha=0.92)
ax.grid(True, alpha=0.3)

plt.tight_layout()
plt.savefig('ccg_cosmological_fsigma8.png', dpi=300)
print("\nSaved figure to ccg_cosmological_fsigma8.png")
