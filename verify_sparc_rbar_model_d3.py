import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.optimize import least_squares

DATA_PATH = os.path.join("ccg_data", "sparc_table2_tsv.txt")
OUT_FIG = "sparc_rbar_model_d3.png"

C_KMS = 299792.458
H0_KMS_MPC = 67.36
A0 = (C_KMS * (H0_KMS_MPC / 1000.0)) / (2.0 * np.pi)
G_KPC_KMS2_MSUN = 4.30091e-6
UPSILON_DISK = 0.50
UPSILON_BUL = 0.70

def gamma_ccg(g_bar):
    z = np.maximum(g_bar / A0, 1e-12)
    mu = (3.0 + 4.0 * z) / (4.0 * (1.0 + z))
    return 1.0 / mu

def v_halo_ccg(R, v_inf, r_c):
    x = R / np.maximum(r_c, 1e-4)
    return v_inf * np.sqrt(np.maximum(0.0, 1.0 - np.arctan(x) / x))

def compute_rar_scatter(g_bar, g_obs_pred, g_obs_data):
    valid = (g_bar > 0) & (g_obs_pred > 0) & (g_obs_data > 0)
    return np.std(np.log10(g_obs_data[valid]) - np.log10(g_obs_pred[valid]))

def load_sparc_with_rbar(filepath):
    rows = []
    with open(filepath, "r", encoding="utf-8") as f:
        for line in f:
            line_s = line.strip()
            if not line_s or line_s.startswith("#") or line_s.startswith("-"):
                continue
            parts = line_s.split("\t") if "\t" in line_s else line_s.split()
            if len(parts) < 10:
                continue
            try:
                gal = parts[1].strip()
                rad = float(parts[3])
                vobs = float(parts[4])
                evobs = float(parts[5])
                vgas = float(parts[6])
                vdisk = float(parts[7])
                vbul = float(parts[8])
                sbdisk = float(parts[9])
                rows.append((gal, rad, vobs, evobs, vgas, vdisk, vbul, sbdisk))
            except ValueError:
                continue

    df = pd.DataFrame(rows, columns=["Galaxy", "R", "Vobs", "e_Vobs", "Vgas", "Vdisk", "Vbul", "SBdisk"])
    df["Vbar_sq"] = df["Vgas"] * np.abs(df["Vgas"]) + UPSILON_DISK * (df["Vdisk"] ** 2) + UPSILON_BUL * (df["Vbul"] ** 2)
    df = df[(df["R"] > 0) & (df["Vbar_sq"] > 0)].copy()
    df["e_Vobs"] = np.maximum(df["e_Vobs"], 1.0)
    df["Vbar"] = np.sqrt(df["Vbar_sq"])
    df["g_bar"] = df["Vbar_sq"] / df["R"]
    df["g_obs"] = (df["Vobs"] ** 2) / df["R"]
    df["Vbar_boosted"] = df["Vbar"] * np.sqrt(gamma_ccg(df["g_bar"].values))

    gal_mbar, gal_rbar, gal_sb0 = {}, {}, {}
    for gal, gdf in df.groupby("Galaxy", sort=False):
        gdf_s = gdf.sort_values("R")
        R_arr = gdf_s["R"].values
        m_enc = (R_arr * gdf_s["Vbar_sq"].values) / G_KPC_KMS2_MSUN
        m_tot = np.max(m_enc)
        gal_mbar[gal] = m_tot

        half_m = 0.5 * m_tot
        if len(R_arr) > 1 and m_enc[0] < half_m:
            r_half = np.interp(half_m, np.maximum.accumulate(m_enc), R_arr)
        else:
            r_half = R_arr[0]
        gal_rbar[gal] = max(r_half, 0.1)

        sb_max = gdf_s["SBdisk"].max()
        gal_sb0[gal] = sb_max if sb_max > 0 else 10.0

    df["M_bar"] = df["Galaxy"].map(gal_mbar)
    df["R_bar"] = df["Galaxy"].map(gal_rbar)
    df["SB0"] = df["Galaxy"].map(gal_sb0)
    return df

def main():
    df = load_sparc_with_rbar(DATA_PATH)
    galaxies = df["Galaxy"].unique()

    fit_rows = []
    for gal in galaxies:
        m = (df["Galaxy"] == gal).values
        R, v_obs, err_v, v_bb = df.loc[m, "R"].values, df.loc[m, "Vobs"].values, df.loc[m, "e_Vobs"].values, df.loc[m, "Vbar_boosted"].values
        m_bar, r_bar, sb0 = df.loc[m, "M_bar"].values[0], df.loc[m, "R_bar"].values[0], df.loc[m, "SB0"].values[0]
        opt_a = least_squares(lambda p: (v_obs - np.sqrt(v_bb**2 + v_halo_ccg(R, p[0], p[1])**2)) / err_v,
                              x0=[100.0, 3.0], bounds=([1.0, 0.05], [1000.0, 100.0]))
        fit_rows.append({"Galaxy": gal, "M_bar": m_bar, "R_bar": r_bar, "SB0": sb0, "v_inf_A": opt_a.x[0], "r_c_A": opt_a.x[1]})

    df_fit = pd.DataFrame(fit_rows)
    clean = (df_fit["v_inf_A"] > 15.0) & (df_fit["r_c_A"] > 0.15) & (df_fit["r_c_A"] < 40.0)
    log_m10 = np.log10(np.maximum(df_fit.loc[clean, "M_bar"] / 1e10, 1e-5))
    v0_btf = 10.0 ** np.median(np.log10(df_fit.loc[clean, "v_inf_A"]) - 0.25 * log_m10)

    rc_c_list = []
    for gal in galaxies:
        m = (df["Galaxy"] == gal).values
        R, v_obs, err_v, v_bb = df.loc[m, "R"].values, df.loc[m, "Vobs"].values, df.loc[m, "e_Vobs"].values, df.loc[m, "Vbar_boosted"].values
        vi_fix = v0_btf * ((max(df.loc[m, "M_bar"].values[0], 1e5) / 1e10) ** 0.25)
        opt_c = least_squares(lambda p: (v_obs - np.sqrt(v_bb**2 + v_halo_ccg(R, vi_fix, p[0])**2)) / err_v,
                              x0=[3.0], bounds=([0.05], [100.0]))
        rc_c_list.append(opt_c.x[0])
    df_fit["r_c_C"] = rc_c_list

    clean_c = (df_fit["r_c_C"] > 0.15) & (df_fit["r_c_C"] < 40.0)
    X_rbar = np.column_stack([
        np.ones(clean_c.sum()),
        np.log10(np.maximum(df_fit.loc[clean_c, "M_bar"] / 1e10, 1e-5)),
        np.log10(df_fit.loc[clean_c, "R_bar"])
    ])
    coef_r, _, _, _ = np.linalg.lstsq(X_rbar, np.log10(df_fit.loc[clean_c, "r_c_C"].values), rcond=None)
    rc0_r, beta_r, delta_r = 10.0 ** coef_r[0], coef_r[1], coef_r[2]

    R_all, v_obs_all, v_bb_all = df["R"].values, df["Vobs"].values, df["Vbar_boosted"].values
    m_all = np.maximum(df["M_bar"].values, 1e5) / 1e10
    rbar_all = df["R_bar"].values

    def global_rmse_res(p):
        v0_g, rc0_g, b_g, d_g = p
        vi_g = v0_g * (m_all ** 0.25)
        rc_g = rc0_g * (m_all ** b_g) * (rbar_all ** d_g)
        return v_obs_all - np.sqrt(v_bb_all**2 + v_halo_ccg(R_all, vi_g, rc_g)**2)

    opt_g = least_squares(global_rmse_res, x0=[v0_btf, rc0_r, beta_r, delta_r],
                          bounds=([50.0, 0.05, -1.0, -1.0], [250.0, 20.0, 1.5, 2.0]))
    v0_opt, rc0_opt, beta_opt, delta_opt = opt_g.x

    print("\n[Extracted Total-Baryon Radius Scaling Laws]")
    print(f"  D3 (Log-Fit)  : r_c = {rc0_r:.3f} * (M_bar/10^10)^({beta_r:+.3f}) * (R_bar/kpc)^({delta_r:+.3f}) kpc")
    print(f"  D3 (RMSE-Opt) : v_inf = {v0_opt:.2f} * (M_bar/10^10)^0.25 km/s, "
          f"r_c = {rc0_opt:.3f} * (M_bar/10^10)^({beta_opt:+.3f}) * (R_bar/kpc)^({delta_opt:+.3f}) kpc")

    alpha_1d, log_rc0_1d = np.polyfit(np.log10(df_fit.loc[clean, "v_inf_A"] / 100.0), np.log10(df_fit.loc[clean, "r_c_A"]), 1)
    rc0_1d = 10.0 ** log_rc0_1d

    clean_sb = clean_c & (df_fit["SB0"] > 1.0)
    X_sb = np.column_stack([np.ones(clean_sb.sum()), np.log10(np.maximum(df_fit.loc[clean_sb, "M_bar"]/1e10, 1e-5)), np.log10(df_fit.loc[clean_sb, "SB0"]/100.0)])
    coef_sb, _, _, _ = np.linalg.lstsq(X_sb, np.log10(df_fit.loc[clean_sb, "r_c_C"].values), rcond=None)
    rc0_sb, beta_sb, gamma_sb = 10.0 ** coef_sb[0], coef_sb[1], coef_sb[2]

    vi_base = v0_btf * (m_all ** 0.25)
    vp_d1 = np.sqrt(v_bb_all**2 + v_halo_ccg(R_all, vi_base, rc0_1d * ((vi_base / 100.0) ** alpha_1d))**2)
    vp_d2 = np.sqrt(v_bb_all**2 + v_halo_ccg(R_all, vi_base, rc0_sb * (m_all ** beta_sb) * ((df["SB0"].values / 100.0) ** gamma_sb))**2)
    vp_d3 = np.sqrt(v_bb_all**2 + v_halo_ccg(R_all, vi_base, rc0_r * (m_all ** beta_r) * (rbar_all ** delta_r))**2)
    vp_d3_opt = np.sqrt(v_bb_all**2 + v_halo_ccg(R_all, v0_opt * (m_all ** 0.25), rc0_opt * (m_all ** beta_opt) * (rbar_all ** delta_opt))**2)

    print("\n" + "=" * 84)
    print(f"{'0-Parameter Model Variant':<44} | {'k':>3} | {'RMSE':>7} | {'RAR(dex)':>8} | {'Chi2':>9}")
    print("-" * 84)
    for name, vp, k in [
        ("Model D1: Mass Only (BTF)", vp_d1, 3),
        ("Model D2: Mass + Stellar SB_disk", vp_d2, 4),
        ("Model D3: Mass + Total Baryon R_bar (Log)", vp_d3, 4),
        ("Model D3-opt: Mass + Total Baryon R_bar (Opt)", vp_d3_opt, 4),
    ]:
        rmse = np.sqrt(np.mean((v_obs_all - vp) ** 2))
        rar = compute_rar_scatter(df["g_bar"].values, (vp**2) / R_all, df["g_obs"].values)
        chi2 = np.sum(((v_obs_all - vp) / df["e_Vobs"].values) ** 2)
        print(f"{name:<44} | {k:>3} | {rmse:>7.2f} | {rar:>8.4f} | {chi2:>9.1f}")
    print("=" * 84)

    fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.0), dpi=300)
    ax = axes[0]
    rc_pred = rc0_opt * ((np.maximum(df_fit.loc[clean_c, "M_bar"], 1e5)/1e10) ** beta_opt) * (df_fit.loc[clean_c, "R_bar"] ** delta_opt)
    ax.scatter(df_fit.loc[clean_c, "r_c_C"], rc_pred, s=24, alpha=0.7, color="#9467bd")
    lims = [0.15, 45.0]
    ax.plot(lims, lims, "k--", lw=1.3, label="1:1 Exact Prediction")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(lims)
    ax.set_ylim(lims)
    ax.set_xlabel("Fitted Core Radius r_c (Model C) [kpc]", fontsize=11)
    ax.set_ylabel("Predicted r_c(M_bar, R_bar) [kpc]", fontsize=11)
    ax.set_title(f"(a) Core Radius vs. Total Baryon R_bar (delta = {delta_opt:+.2f})", fontsize=11.5, fontweight="bold")
    ax.grid(True, which="both", ls=":", alpha=0.4)
    ax.legend(fontsize=9.5)

    ax = axes[1]
    g_bar = df["g_bar"].values
    ax.scatter(np.log10(g_bar), np.log10(df["g_obs"].values), s=3, alpha=0.18, color="gray", label="Observed SPARC")
    ax.scatter(np.log10(g_bar), np.log10((vp_d3_opt**2) / R_all), s=3, alpha=0.28, color="#9467bd", label="Model D3-opt (0-Param Mass+R_bar)")
    gb_line = np.logspace(1.0, 5.5, 200)
    ax.plot(np.log10(gb_line), np.log10(gb_line), "k:", lw=1.2, label="1:1 Newton Line")
    rmse_opt = np.sqrt(np.mean((v_obs_all - vp_d3_opt) ** 2))
    rar_opt = compute_rar_scatter(g_bar, (vp_d3_opt**2) / R_all, df["g_obs"].values)
    ax.text(0.05, 0.92, f"Model D3-opt (0-Param):\nRMSE = {rmse_opt:.2f} km/s\nRAR sigma = {rar_opt:.4f} dex",
            transform=ax.transAxes, fontsize=9.5, verticalalignment="top",
            bbox=dict(boxstyle="round", facecolor="white", alpha=0.85))
    ax.set_xlabel("log10 g_bar [(km/s)^2 / kpc]", fontsize=11)
    ax.set_ylabel("log10 g_obs [(km/s)^2 / kpc]", fontsize=11)
    ax.set_title("(b) Global RAR (0-Parameter Mass + R_bar)", fontsize=11.5, fontweight="bold")
    ax.grid(True, ls=":", alpha=0.4)
    ax.legend(fontsize=8.5, loc="lower right")

    plt.tight_layout()
    plt.savefig(OUT_FIG, dpi=300)
    print(f"Saved figure to: {OUT_FIG}")

if __name__ == "__main__":
    main()
