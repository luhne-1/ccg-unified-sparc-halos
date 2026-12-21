import numpy as np
import pandas as pd
from scipy.optimize import least_squares, minimize_scalar

C_KMS, H0 = 299792.458, 67.4
A0_U = (C_KMS * (H0 / 1000.0)) / (2.0 * np.pi)
A0_SI = A0_U * 1e6 / 3.08567758e19
CONV_G = 4.0 * 4.52e-30 * 3.086e16

def mu_ccg(z):
    return (3.0 + 4.0 * z) / (4.0 * (1.0 + z))

def v2_le(R, v0, kJ):
    x = np.maximum(kJ * R, 1e-8)
    return np.where(x <= np.pi, v0**2 * (np.sin(x)/x - np.cos(x)), v0**2 * np.pi / x)

# 1. SPARC 読み込み
cols = ['recno', 'Galaxy', 'D', 'R', 'Vobs', 'e_Vobs', 'Vgas', 'Vdisk', 'Vbul', 'SBdisk', 'SBbul']
df = pd.read_csv('ccg_data/sparc_table2_tsv.txt', sep='\t', comment='#', skiprows=1, names=cols)
for c in ['R', 'Vobs', 'e_Vobs', 'Vgas', 'Vdisk', 'Vbul']:
    df[c] = pd.to_numeric(df[c], errors='coerce')
df = df.dropna(subset=['R', 'Vobs', 'e_Vobs', 'Vgas', 'Vdisk', 'Vbul'])
df = df[(df['R'] > 0) & (df['Vobs'] > 0) & (df['e_Vobs'] > 0)].copy()
vb2 = np.sign(df['Vgas'])*df['Vgas']**2 + 0.5*np.sign(df['Vdisk'])*df['Vdisk']**2 + 0.7*np.sign(df['Vbul'])*df['Vbul']**2
df = df[vb2 > 0].copy()
df['Vb2'] = vb2[vb2 > 0]
df['Vc2'] = df['Vb2'] / mu_ccg((df['Vb2']/df['R'])/A0_U)

galaxies = [sub.sort_values('R') for _, sub in df.groupby('Galaxy')]

# [厳格監査1] 普遍定数 k_J = M_CCG を全175銀河で単一値に完全ロック (銀河ごとに変えるのを禁止)
def eval_universal_kJ(log_kJ, return_details=False):
    kJ = 10.0 ** log_kJ
    tot_c2, sq_sum = 0.0, 0.0
    for sub in galaxies:
        R, Vo, err, Vc2 = sub['R'].values, sub['Vobs'].values, sub['e_Vobs'].values, sub['Vc2'].values
        fit = least_squares(lambda p: (Vo - np.sqrt(np.maximum(1e-6, Vc2 + v2_le(R, p[0], kJ)))) / err,
                            x0=[100.0], bounds=([1.0], [800.0]))
        tot_c2 += np.sum(fit.fun**2)
        if return_details:
            vp = np.sqrt(np.maximum(1e-6, Vc2 + v2_le(R, fit.x[0], kJ)))
            sq_sum += np.sum((Vo - vp)**2)
    if return_details:
        return tot_c2, np.sqrt(sq_sum / len(df)), kJ
    return tot_c2

opt_k = minimize_scalar(eval_universal_kJ, bounds=(-2.0, 0.5), method='bounded')
c2_univ, rmse_univ, kJ_best = eval_universal_kJ(opt_k.x, return_details=True)

print("=== [STRICT AUDIT 1] Universal Single-Constant k_J = M_CCG Across ALL 175 Galaxies ===")
print(f"  Universal Jeans Wavenumber k_J : {kJ_best:.4f} kpc^-1 (Core radius R_J = pi/k_J = {np.pi/kJ_best:.2f} kpc)")
print(f"  Global chi2 (1-param/gal)      : {c2_univ:10.2f} (3,389 pts)")
print(f"  Global RMSE (Universal k_J)    : {rmse_univ:.2f} km/s (vs Newtonian 58.62 km/s)")

# [厳格監査2] KiDS-1000 形態分裂における周銀河ガス比 f_CGM = M_CGM / M_* の全感度スイープ (0自由パラメータ)
def build_exact_cov(cov_file, n_bins, n_rad):
    raw = np.loadtxt(cov_file, comments='#')
    bins_u, rads_u = np.sort(np.unique(raw[:, 0])), np.sort(np.unique(raw[:, 2]))
    b_map, r_map = {v: i for i, v in enumerate(bins_u)}, {v: i for i, v in enumerate(rads_u)}
    C = np.zeros((n_bins * n_rad, n_bins * n_rad))
    for row in raw:
        C[b_map[row[0]]*n_rad + r_map[row[2]], b_map[row[1]]*n_rad + r_map[row[3]]] = row[4] / row[6]
    return C

C8 = build_exact_cov("kids_lensing_data/Fig-8_RAR-KiDS-isolated_Colorbins_covmatrix.txt", 2, 15)
inv_C8 = np.linalg.inv(C8)
db = np.loadtxt("kids_lensing_data/Fig-8_RAR-KiDS-isolated_Colorbin_1.txt", comments='#')
dr = np.loadtxt("kids_lensing_data/Fig-8_RAR-KiDS-isolated_Colorbin_2.txt", comments='#')
esd8_obs = np.concatenate([db[:, 1]/db[:, 4], dr[:, 1]/dr[:, 4]])
gb_star = db[:, 0]
rar_fn = lambda g: g / (1.0 - np.exp(-np.sqrt(np.maximum(g / A0_SI, 1e-30))))

print("\n=== [STRICT AUDIT 2] KiDS-1000 Morphology Split Sensitivity to Early-Type Hot Gas f_CGM = M_CGM/M_* ===")
for f_cgm in [0.0, 0.25, 0.50, 0.75, 1.00]:
    esd_p = np.concatenate([rar_fn(gb_star)/CONV_G, rar_fn((1.0 + f_cgm) * gb_star)/CONV_G])
    c2 = float((esd8_obs - esd_p).T @ inv_C8 @ (esd8_obs - esd_p))
    print(f"  f_CGM = {f_cgm:4.2f} (M_bar_early = {1+f_cgm:4.2f} M_*) -> chi2_cov = {c2:7.2f} (dof = 30)")
