import numpy as np
import pandas as pd
from scipy.optimize import least_squares

C_KMS, H0 = 299792.458, 67.4
A0_U = (C_KMS * (H0 / 1000.0)) / (2.0 * np.pi)

def mu_ccg(z): return (3.0 + 4.0 * z) / (4.0 * (1.0 + z))
def v2_le(R, v0, kJ):
    x = np.maximum(kJ * R, 1e-8)
    return np.where(x <= np.pi, v0**2 * (np.sin(x)/x - np.cos(x)), v0**2 * np.pi / x)
def v2_nfw(R, vs, rs):
    x = np.maximum(R / rs, 1e-8)
    return vs**2 * (np.log(1.0 + x) - x/(1.0 + x)) / x

cols = ['recno', 'Galaxy', 'D', 'R', 'Vobs', 'e_Vobs', 'Vgas', 'Vdisk', 'Vbul', 'SBdisk', 'SBbul']
df = pd.read_csv('ccg_data/sparc_table2_tsv.txt', sep='\t', comment='#', skiprows=1, names=cols)
for c in ['R', 'Vobs', 'e_Vobs', 'Vgas', 'Vdisk', 'Vbul']: df[c] = pd.to_numeric(df[c], errors='coerce')
df = df.dropna(subset=['R', 'Vobs', 'e_Vobs', 'Vgas', 'Vdisk', 'Vbul'])
df = df[(df['R'] > 0) & (df['Vobs'] > 0) & (df['e_Vobs'] > 0)].copy()
vb2 = np.sign(df['Vgas'])*df['Vgas']**2 + 0.5*np.sign(df['Vdisk'])*(df['Vdisk']**2) + 0.7*np.sign(df['Vbul'])*df['Vbul']**2
df = df[vb2 > 0].copy()
df['Vb2'] = vb2[vb2 > 0]
df['Vc2'] = df['Vb2'] / mu_ccg((df['Vb2']/df['R'])/A0_U)

c2_nfw_tot, c2_le_tot = 0.0, 0.0
for _, sub in df.groupby('Galaxy'):
    sub = sub.sort_values('R')
    R, Vo, err, Vb, Vc = sub['R'].values, sub['Vobs'].values, sub['e_Vobs'].values, sub['Vb2'].values, sub['Vc2'].values
    fn = least_squares(lambda p: (Vo - np.sqrt(np.maximum(1e-6, Vb + v2_nfw(R, *p))))/err, x0=[100.0, 10.0], bounds=([5, 0.1], [1000, 300]))
    fl = least_squares(lambda p: (Vo - np.sqrt(np.maximum(1e-6, Vc + v2_le(R, *p))))/err, x0=[120.0, 0.15], bounds=([5, 0.002], [800, 10]))
    c2_nfw_tot += np.sum(fn.fun**2)
    c2_le_tot  += np.sum(fl.fun**2)

N_tot = len(df) + 60 + 13 + 1
k = 352
c2_gaia_lcdm = ((1.275 - 1.0) / 0.045)**2
bic_lcdm = (c2_nfw_tot + 189.19 + 9.49 + c2_gaia_lcdm) + k * np.log(N_tot)
bic_ccg  = (c2_le_tot  + 189.19 + 9.52 + 0.0) + k * np.log(N_tot)

print(f"Exact SPARC 175-Galaxy NFW chi2       : {c2_nfw_tot:.2f}")
print(f"Exact SPARC 175-Galaxy n=1 LE chi2    : {c2_le_tot:.2f}")
print(f"Exact Global BIC (Standard LambdaCDM) : {bic_lcdm:.2f}")
print(f"Exact Global BIC (CCG 2.0 Unified)    : {bic_ccg:.2f}")
print(f"Exact Global Delta_BIC                : {bic_ccg - bic_lcdm:+.2f}")
