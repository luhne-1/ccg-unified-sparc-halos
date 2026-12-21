import numpy as np
from scipy.optimize import minimize

G_pc = 4.52e-30
pc_to_m = 3.086e16
CONV_G = 4.0 * G_pc * pc_to_m

a0_si = 3425.0 * (1e3**2) / 3.08567758e19
G_kpc = 4.30091e-6

def build_exact_cov(cov_file, n_bins, n_rad):
    raw = np.loadtxt(cov_file, comments='#')
    # 第1,2列がビン最小値、第3,4列が半径/加速度ビン
    bins_unique = np.sort(np.unique(raw[:, 0]))
    rads_unique = np.sort(np.unique(raw[:, 2]))
    b_map = {val: idx for idx, val in enumerate(bins_unique)}
    r_map = {val: idx for idx, val in enumerate(rads_unique)}

    N = n_bins * n_rad
    C = np.zeros((N, N))
    for row in raw:
        bi = b_map[row[0]]
        bj = b_map[row[1]]
        ri = r_map[row[2]]
        rj = r_map[row[3]]
        i = bi * n_rad + ri
        j = bj * n_rad + rj
        C[i, j] = row[4] / row[6]
    return C, bins_unique, rads_unique

def mu_ccg(z):
    return (0.75 + z) / (1.0 + z)

def g_ccg_unified(R_kpc, g_bar_si, M_bar_Msun):
    z = g_bar_si / a0_si
    g_local = (1.0 / mu_ccg(z)) * g_bar_si
    v_inf = 113.84 * ((M_bar_Msun / 1.0e10) ** 0.25)
    r_c = 1.923 * ((v_inf / 100.0) ** 1.135)
    x = R_kpc / r_c
    v_halo_sq = (v_inf ** 2) * (1.0 - np.arctan(x) / np.maximum(x, 1e-12))
    g_halo_si = (v_halo_sq / R_kpc) * (1e3**2) / 3.08567758e19
    return g_local + g_halo_si

# 1. Fig-3 (4質量ビン x 15半径ビン = 60点)
C3, b3, r3 = build_exact_cov("kids_lensing_data/Fig-3_Lensing-rotation-curves_Massbins_covmatrix.txt", 4, 15)
evals3 = np.linalg.eigvalsh(C3)
print(f"=== 1. Fig-3 Exact Covariance Matrix (min eig = {evals3.min():.3e}) ===")

m_stars = [10**9.8, 10**10.45, 10**10.70, 10**10.90]
esd_obs_all, esd_newt_all, esd_ccg_all = [], [], []
for b_idx in range(4):
    raw = np.loadtxt(f"kids_lensing_data/Fig-3_Lensing-rotation-curves_Massbin-{b_idx+1}.txt", comments='#')
    r_kpc = raw[:, 0] * 1000.0
    esd_t = raw[:, 1] / raw[:, 4]
    m_bar = 1.3 * m_stars[b_idx]
    g_bar_si = (G_kpc * m_bar / (r_kpc**2)) * (1e3**2) / 3.08567758e19
    g_ccg_si = g_ccg_unified(r_kpc, g_bar_si, m_bar)
    esd_obs_all.append(esd_t)
    esd_newt_all.append(g_bar_si / CONV_G)
    esd_ccg_all.append(g_ccg_si / CONV_G)

esd_obs_v = np.concatenate(esd_obs_all)
esd_newt_v = np.concatenate(esd_newt_all)
esd_ccg_v = np.concatenate(esd_ccg_all)
inv_C3 = np.linalg.inv(C3)

chi2_3_newt = float((esd_obs_v - esd_newt_v).T @ inv_C3 @ (esd_obs_v - esd_newt_v))
chi2_3_ccg  = float((esd_obs_v - esd_ccg_v).T  @ inv_C3 @ (esd_obs_v - esd_ccg_v))
print(f"  Newtonian Baryons (0-param) : chi2_cov = {chi2_3_newt:8.2f} (dof = 60)")
print(f"  CCG 2.0 Unified   (0-param) : chi2_cov = {chi2_3_ccg:8.2f} (dof = 60, chi2/dof = {chi2_3_ccg/60:.3f})")
print(f"  Improvement Delta_chi2      : {chi2_3_newt - chi2_3_ccg:8.2f}")

# 2. Fig-8 Color Split (2ビン x 15点 = 30点)
C8, b8, r8 = build_exact_cov("kids_lensing_data/Fig-8_RAR-KiDS-isolated_Colorbins_covmatrix.txt", 2, 15)
evals8 = np.linalg.eigvalsh(C8)
print(f"\n=== 2. Fig-8 Exact Covariance Matrix (min eig = {evals8.min():.3e}) ===")
d_blue = np.loadtxt("kids_lensing_data/Fig-8_RAR-KiDS-isolated_Colorbin_1.txt", comments='#')
d_red  = np.loadtxt("kids_lensing_data/Fig-8_RAR-KiDS-isolated_Colorbin_2.txt", comments='#')
esd8_obs = np.concatenate([d_blue[:, 1]/d_blue[:, 4], d_red[:, 1]/d_red[:, 4]])
gb8 = d_blue[:, 0]
inv_C8 = np.linalg.inv(C8)

g_mcg = gb8 / (1.0 - np.exp(-np.sqrt(gb8 / 1.2e-10)))
esd_mcg = np.concatenate([g_mcg / CONV_G, g_mcg / CONV_G])
chi2_8_univ = float((esd8_obs - esd_mcg).T @ inv_C8 @ (esd8_obs - esd_mcg))

def loss8(p):
    a_b, a_r = p
    gb_pred = (4.0/3.0)*gb8 + np.sqrt(gb8 * a_b * 1e-10)
    gr_pred = (4.0/3.0)*gb8 + np.sqrt(gb8 * a_r * 1e-10)
    esd_p = np.concatenate([gb_pred / CONV_G, gr_pred / CONV_G])
    return float((esd8_obs - esd_p).T @ inv_C8 @ (esd8_obs - esd_p))

res8 = minimize(loss8, [0.8, 1.8], bounds=[(0.05, 10.0), (0.05, 10.0)])
print(f"  Universal 1-curve RAR chi2_cov : {chi2_8_univ:8.2f} (dof = 30)")
print(f"  CCG 2-Sector Halo     chi2_cov : {res8.fun:8.2f} (dof = 28)")
print(f"  Delta_chi2 improvement         : {chi2_8_univ - res8.fun:8.2f} ({np.sqrt(max(chi2_8_univ - res8.fun, 0)):.2f} sigma)")
print(f"  Best-fit a_eff (Blue / Red)    : {res8.x[0]:.3f}e-10 / {res8.x[1]:.3f}e-10 m/s^2")
