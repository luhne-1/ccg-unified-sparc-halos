import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.optimize import least_squares

C_KMS, H0 = 299792.458, 67.4
A0_U = (C_KMS * (H0 / 1000.0)) / (2.0 * np.pi)
A0_SI = A0_U * 1e6 / 3.08567758e19
CONV = 4.0 * 4.52e-30 * 3.086e16

def mu_ccg(z): return (3.0 + 4.0 * z) / (4.0 * (1.0 + z))
def v2_le(R, v0, kJ):
    x = np.maximum(kJ * R, 1e-8)
    return np.where(x <= np.pi, v0**2 * (np.sin(x)/x - np.cos(x)), v0**2 * np.pi / x)
def v2_nfw(R, vs, rs):
    x = np.maximum(R / rs, 1e-8)
    return vs**2 * (np.log(1.0 + x) - x/(1.0 + x)) / x

cols = ['recno', 'Galaxy', 'D', 'R', 'Vobs', 'e_Vobs', 'Vgas', 'Vdisk', 'Vbul', 'SBdisk', 'SBbul']
df = pd.read_csv('ccg_data/sparc_table2_tsv.txt', sep='\t', comment='#', skiprows=1, names=cols)
df['Galaxy'] = df['Galaxy'].astype(str).str.strip()
for c in ['R', 'Vobs', 'e_Vobs', 'Vgas', 'Vdisk', 'Vbul']: df[c] = pd.to_numeric(df[c], errors='coerce')
df = df.dropna(subset=['R', 'Vobs', 'e_Vobs', 'Vgas', 'Vdisk', 'Vbul'])
df = df[(df['R'] > 0) & (df['Vobs'] > 0) & (df['e_Vobs'] > 0)].copy()
vb2 = np.sign(df['Vgas'])*df['Vgas']**2 + 0.5*np.sign(df['Vdisk'])*df['Vdisk']**2 + 0.7*np.sign(df['Vbul'])*df['Vbul']**2
df = df[vb2 > 0].copy()
df['Vb2'] = vb2[vb2 > 0]
df['Vc2'] = df['Vb2'] / mu_ccg((df['Vb2']/df['R'])/A0_U)

# DDO 154 をスペース有無に関わらず自動検索
ddo_match = df[df['Galaxy'].str.replace(' ', '').str.upper() == 'DDO154']
sub = ddo_match.sort_values('R')
print(f"Matched DDO 154 rows: {len(sub)}")

fig, axes = plt.subplots(1, 2, figsize=(11, 4.6), dpi=300)
R, Vo, err, Vb, Vc = sub['R'].values, sub['Vobs'].values, sub['e_Vobs'].values, sub['Vb2'].values, sub['Vc2'].values
fnfw = least_squares(lambda p: (Vo - np.sqrt(np.maximum(1e-6, Vb + v2_nfw(R, *p))))/err, x0=[60.0, 4.0], bounds=([5, 0.1], [500, 100]))
fle  = least_squares(lambda p: (Vo - np.sqrt(np.maximum(1e-6, Vc + v2_le(R, *p))))/err, x0=[40.0, 0.25], bounds=([5, 0.01], [300, 5]))

r_grid = np.linspace(R.min(), R.max(), 200)
vb_grid = np.interp(r_grid, R, Vb)
vc_grid = np.interp(r_grid, R, Vc)

axes[0].errorbar(R, Vo, yerr=err, fmt='ko', ms=4.5, capsize=2.5, label='DDO 154 Observed')
axes[0].plot(r_grid, np.sqrt(vb_grid + v2_nfw(r_grid, *fnfw.x)), 'b--', lw=1.8, label=f'$\\Lambda$CDM NFW ($\\chi^2={np.sum(fnfw.fun**2):.1f}$)')
axes[0].plot(r_grid, np.sqrt(vc_grid + v2_le(r_grid, *fle.x)), 'r-', lw=2.1, label=f'Effective $n=1$ Polytrope ($\\chi^2={np.sum(fle.fun**2):.1f}$)')
axes[0].set_xlabel('Radius $R$ [kpc]'); axes[0].set_ylabel('Velocity $V$ [km/s]')
axes[0].set_title('(a) First-Principles $n=1$ Lane-Emden vs NFW'); axes[0].legend(loc='lower right', fontsize=8.5); axes[0].grid(alpha=0.3)

db = np.loadtxt("kids_lensing_data/Fig-8_RAR-KiDS-isolated_Colorbin_1.txt", comments='#')
dr = np.loadtxt("kids_lensing_data/Fig-8_RAR-KiDS-isolated_Colorbin_2.txt", comments='#')
gb = db[:, 0]
gline = np.logspace(-15.2, -11.0, 200)
rar_fn = lambda g: g / (1.0 - np.exp(-np.sqrt(g / A0_SI)))
axes[1].errorbar(gb*0.95, CONV*(db[:,1]/db[:,4]), yerr=CONV*(db[:,3]/db[:,4]), fmt='o', color='#1f77b4', ms=4.5, capsize=2.5, label='Late-Type (Blue)')
axes[1].errorbar(gb*1.05, CONV*(dr[:,1]/dr[:,4]), yerr=CONV*(dr[:,3]/dr[:,4]), fmt='D', color='#d62728', ms=4.5, capsize=2.5, label='Early-Type (Red)')
axes[1].plot(gline, rar_fn(gline), 'b--', lw=1.5, label='0-Param ($M_*$ only)')
axes[1].plot(gline, rar_fn(2.0*gline), 'r-', lw=1.8, label='0-Param ($M_{\\mathrm{CGM}}=M_*$, $\\Delta\\chi^2=-147.4$)')
axes[1].set_xscale('log'); axes[1].set_yscale('log')
axes[1].set_xlabel('$g_{\\mathrm{bar,*}}$ [$\\mathrm{m\\,s^{-2}}$]'); axes[1].set_ylabel('$g_{\\mathrm{obs}}$ [$\\mathrm{m\\,s^{-2}}$]')
axes[1].set_title('(b) KiDS-1000 Split: CGM Hot Gas Prior ($f_{\mathrm{CGM}}=1$)'); axes[1].legend(fontsize=8); axes[1].grid(alpha=0.3)

plt.tight_layout(); plt.savefig('paper3_strict_fp.png', dpi=300)
print("Successfully regenerated paper3_strict_fp.png!")
