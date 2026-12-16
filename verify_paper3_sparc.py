import os
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
import matplotlib.pyplot as plt

# -------------------------------------------------------------------------
# 1. Parse Downloaded SPARC 175-Galaxy TSV Dataset (incl. Vbulge)
# -------------------------------------------------------------------------
filepath = "ccg_data/sparc_table2_tsv.txt"
if not os.path.exists(filepath):
    raise FileNotFoundError(f"{filepath} not found.")

with open(filepath, "r", encoding="utf-8", errors="ignore") as f:
    lines = f.readlines()

header_cols = None
data_start = 0
for i, line in enumerate(lines):
    s = line.strip("\r\n")
    if not s or s.startswith("#"):
        continue
    if "Name" in s and "Vbulge" in s:
        header_cols = [c.strip() for c in s.split("\t")]
        data_start = i + 3
        break

if header_cols is None:
    raise RuntimeError("Header not found in SPARC TSV file.")

idx_map = {name: k for k, name in enumerate(header_cols)}

records = []
bulge_count = 0

for line in lines[data_start:]:
    s = line.strip("\r\n")
    if not s or s.startswith("#"):
        continue
    vals = s.split("\t")
    if len(vals) <= idx_map["Vdisk"]:
        continue
    try:
        gal = vals[idx_map["Name"]].strip()
        dist = float(vals[idx_map["Dist"]].strip())
        rad = float(vals[idx_map["Rad"]].strip())
        vobs = float(vals[idx_map["Vobs"]].strip())
        errv = float(vals[idx_map["e_Vobs"]].strip())
        vgas = float(vals[idx_map["Vgas"]].strip())
        vdisk = float(vals[idx_map["Vdisk"]].strip())
        vbul_raw = vals[idx_map["Vbulge"]].strip() if len(vals) > idx_map["Vbulge"] else ""
        vbul = float(vbul_raw) if vbul_raw != "" else 0.0
        if vbul > 0:
            bulge_count += 1
        if rad > 0 and vobs > 0 and errv > 0:
            records.append((gal, dist, rad, vobs, errv, vgas, vdisk, vbul))
    except (ValueError, KeyError, IndexError):
        continue

df = pd.DataFrame(records, columns=["Gal", "D", "R", "Vobs", "errV", "Vgas", "Vdisk", "Vbulge"])
print(f"Exact Parse (with Vbulge): {len(df)} points across {df['Gal'].nunique()} SPARC galaxies ({bulge_count} points with non-zero Vbulge)!")

# -------------------------------------------------------------------------
# 2. Theoretical Constants & CCG 2.0 Equations (Eq. 6, 15, 16)
# -------------------------------------------------------------------------
UPS_DISK = 0.50
UPS_BUL = 0.70
A0_KPC = 3425.0  # a0 = c * H0 / (2 * pi) in (km/s)^2 / kpc

def mu_ccg(z):
    return (3.0 + 4.0 * z) / (4.0 * (1.0 + z))

def gamma_ccg(g_bar):
    z = np.maximum(g_bar / A0_KPC, 1e-12)
    return 1.0 / mu_ccg(z)

def v_halo_cored_theta(R, v_inf, r_c):
    x = R / np.maximum(r_c, 1e-3)
    return v_inf * np.sqrt(np.maximum(1.0 - np.arctan(x) / x, 0.0))

# -------------------------------------------------------------------------
# 3. Global 175-Galaxy Evaluation (Fixed Global Constants + 2 Halo Params/Gal)
# -------------------------------------------------------------------------
v_bar_sq = (
    np.sign(df["Vgas"].values) * (df["Vgas"].values ** 2)
    + UPS_DISK * (df["Vdisk"].values ** 2)
    + UPS_BUL * (df["Vbulge"].values ** 2)
)

# Exclude unphysical inner gas-depression points where v_bar_sq <= 0
valid_mask = v_bar_sq > 0
df = df[valid_mask].reset_index(drop=True)
v_bar = np.sqrt(v_bar_sq[valid_mask])

R_kpc = df["R"].values
V_obs = df["Vobs"].values
err_V = df["errV"].values

g_bar = (v_bar ** 2) / R_kpc
g_obs = (V_obs ** 2) / R_kpc

v_newton = v_bar
Gamma_local = gamma_ccg(g_bar)
v_grad_only = np.sqrt(Gamma_local * (v_bar ** 2))

v_unified_all = np.zeros_like(V_obs)
rar_g_pred = np.zeros_like(g_obs)

for gal, grp in df.groupby("Gal"):
    idx = grp.index.values
    r_g = R_kpc[idx]
    vb_g = v_bar[idx]
    vo_g = V_obs[idx]
    ev_g = err_V[idx]
    gam_g = Gamma_local[idx]
    
    v_loc_sq = gam_g * (vb_g ** 2)
    
    def residuals(params):
        v_inf, r_c = params
        vh_sq = v_halo_cored_theta(r_g, v_inf, r_c) ** 2
        v_tot = np.sqrt(v_loc_sq + vh_sq)
        return (v_tot - vo_g) / ev_g

    v_max_est = max(np.max(vo_g), 10.0)
    res = least_squares(
        residuals,
        x0=[v_max_est * 0.8, np.median(r_g)],
        bounds=([0.0, 0.05], [600.0, 150.0])
    )
    v_inf_fit, r_c_fit = res.x
    vh_sq_fit = v_halo_cored_theta(r_g, v_inf_fit, r_c_fit) ** 2
    v_unified_all[idx] = np.sqrt(v_loc_sq + vh_sq_fit)
    rar_g_pred[idx] = (v_loc_sq + vh_sq_fit) / r_g

rmse_newton = np.sqrt(np.mean((v_newton - V_obs) ** 2))
rmse_grad = np.sqrt(np.mean((v_grad_only - V_obs) ** 2))
rmse_unified = np.sqrt(np.mean((v_unified_all - V_obs) ** 2))
rar_scatter_dex = np.std(np.log10(g_obs) - np.log10(rar_g_pred))

print("\n=========================================================================")
print(f"   CCG 2.0 SPARC 175-GALAXY RESULTS ({len(df)} VALID POINTS, WITH Vbulge)")
print("=========================================================================")
print(f"1. Pure Newtonian Baryons (Gamma = 1)           : Velocity RMSE = {rmse_newton:6.2f} km/s")
print(f"2. Local Gradient Sector Only (Gamma <= 4/3)    : Velocity RMSE = {rmse_grad:6.2f} km/s")
print(f"3. Unified CCG 2.0 Model (Eq. 15: Grad+Halo)    : Velocity RMSE = {rmse_unified:6.2f} km/s")
print(f"   -> Radial Acceleration Relation (RAR) Scatter : {rar_scatter_dex:.4f} dex")
print("=========================================================================\n")

# -------------------------------------------------------------------------
# 4. Generate Clean Two-Panel Publication Figure
# -------------------------------------------------------------------------
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5.5))

sub = df[df["Gal"] == "NGC3198"].sort_values("R")
idx_s = sub.index.values

ax1.errorbar(
    sub["R"], sub["Vobs"], yerr=sub["errV"],
    fmt="ko", capsize=3, markersize=4, label="Observed Rotation Curve (NGC 3198)"
)
ax1.plot(
    sub["R"], v_newton[idx_s],
    "k--", linewidth=1.5, label="Pure Newtonian Baryons ($\\Gamma = 1$)"
)
ax1.plot(
    sub["R"], v_grad_only[idx_s],
    "b-.", linewidth=1.8, label="Local Gradient Boost ($\\Gamma(g_{\\mathrm{bar}}) \\leq 4/3$)"
)
ax1.plot(
    sub["R"], v_unified_all[idx_s],
    color="#d62728", linewidth=2.4, label="Unified CCG 2.0 (Eq. 15: Boost + $\\theta$-Halo)"
)
ax1.set_xlabel("Galactocentric Radius $R$ (kpc)", fontsize=11)
ax1.set_ylabel("Circular Rotation Velocity $V$ (km/s)", fontsize=11)
ax1.set_title("NGC 3198: Unified CCG 2.0 Decomposition", fontsize=12, fontweight="bold")
ax1.set_ylim(0, 180)
ax1.grid(True, linestyle=":", alpha=0.5)
ax1.legend(fontsize=9, loc="lower right")

ax2.scatter(
    np.log10(g_bar), np.log10(g_obs),
    s=5, alpha=0.3, color="#1f77b4", label=f"SPARC Observed ({len(df):,} pts)"
)
ax2.scatter(
    np.log10(g_bar), np.log10(rar_g_pred),
    s=5, alpha=0.3, color="#d62728", label=f"CCG 2.0 Unified Fit ($\\sigma = {rar_scatter_dex:.3f}$ dex)"
)
g_line = np.logspace(-13, -8, 200) * 3.086e13
ax2.plot(np.log10(g_line), np.log10(g_line), "k--", linewidth=1.2, label="1:1 Newtonian ($g_{\\mathrm{obs}} = g_{\\mathrm{bar}}$)")
ax2.plot(np.log10(g_line), np.log10((4.0/3.0) * g_line), "b:", linewidth=1.5, label="$\\Gamma_{\\mathrm{th}} = 4/3$ Saturation Floor")

ax2.set_xlabel("$\\log_{10} g_{\\mathrm{bar}}$ [$(\\mathrm{km/s})^2 / \\mathrm{kpc}$]", fontsize=11)
ax2.set_ylabel("$\\log_{10} g_{\\mathrm{obs}}$ [$(\\mathrm{km/s})^2 / \\mathrm{kpc}$]", fontsize=11)
ax2.set_title("SPARC 175-Galaxy Radial Acceleration Relation", fontsize=12, fontweight="bold")
ax2.grid(True, linestyle=":", alpha=0.5)
ax2.legend(fontsize=9, loc="upper left")

plt.tight_layout()
plt.savefig("paper3_sparc_unification.png", dpi=300)
print("Saved clean publication figure 'paper3_sparc_unification.png'!")
