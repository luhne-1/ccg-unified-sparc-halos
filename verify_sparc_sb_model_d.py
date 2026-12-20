import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.optimize import least_squares

DATA_PATH = os.path.join("ccg_data", "sparc_table2_tsv.txt")
OUT_FIG = "sparc_sb_model_d.png"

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

def load_sparc_with_sb(filepath):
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

    gal_mbar, gal_sb0 = {}, {}
    for gal, gdf in df.groupby("Galaxy", sort=False):
        idx_max = gdf["R"].idxmax()
        gal_mbar[gal] = (gdf.loc[idx_max, "R"] * gdf.loc[idx_max, "Vbar_sq"]) / G_KPC_KMS2_MSUN
        sb_max = gdf["SBdisk"].max()
        gal_sb0[gal] = sb_max if sb_max > 0 else 10.0
    df["M_bar"] = df["Galaxy"].map(gal_mbar)
    df["SB0"] = df["Galaxy"].map(gal_sb0)
    return df

def main():
    df = load_sparc_with_sb(DATA_PATH)
    galaxies = df["Galaxy"].unique()
    n_pts = len(df)

    # 1. Model A (2-Param) と Model C (BTF + 1-Param r_c) のフィット結果取得
    fit_rows = []
    for gal in galaxies:
        m = (df["Galaxy"] == gal).values
        R = df.loc[m, "R"].values
        v_obs = df.loc[m, "Vobs"].values
        err_v = df.loc[m, "e_Vobs"].values
        v_bb = df.loc[m, "Vbar_boosted"].values
        m_bar = df.loc[m, "M_bar"].values[0]
        sb0 = df.loc[m, "SB0"].values[0]

        opt_a = least_squares(lambda p: (v_obs - np.sqrt(v_bb**2 + v_halo_ccg(R, p[0], p[1])**2)) / err_v,
                              x0=[100.0, 3.0], bounds=([1.0, 0.05], [1000.0, 100.0]))
        fit_rows.append({"Galaxy": gal, "M_bar": m_bar, "SB0": sb0, "v_inf_A": opt_a.x[0], "r_c_A": opt_a.x[1]})

    df_fit = pd.DataFrame(fit_rows)
    clean = (df_fit["v_inf_A"] > 15.0) & (df_fit["r_c_A"] > 0.15) & (df_fit["r_c_A"] < 40.0) & (df_fit["SB0"] > 1.0)

    # BTF係数 v0
    log_m10 = np.log10(np.maximum(df_fit.loc[clean, "M_bar"] / 1e10, 1e-5))
    v0_btf = 10.0 ** np.median(np.log10(df_fit.loc[clean, "v_inf_A"]) - 0.25 * log_m10)

    # Model C の r_c を再フィットして最もクリーンなターゲット r_c_C を抽出
    rc_c_list = []
    for gal in galaxies:
        m = (df["Galaxy"] == gal).values
        R, v_obs, err_v, v_bb = df.loc[m, "R"].values, df.loc[m, "Vobs"].values, df.loc[m, "e_Vobs"].values, df.loc[m, "Vbar_boosted"].values
        m_bar = df.loc[m, "M_bar"].values[0]
        vi_fix = v0_btf * ((max(m_bar, 1e5) / 1e10) ** 0.25)
        opt_c = least_squares(lambda p: (v_obs - np.sqrt(v_bb**2 + v_halo_ccg(R, vi_fix, p[0])**2)) / err_v,
                              x0=[3.0], bounds=([0.05], [100.0]))
        rc_c_list.append(opt_c.x[0])
    df_fit["r_c_C"] = rc_c_list

    # 2. 表面輝度 SB0 を含む2変数スケーリング則の抽出: log10(r_c) = a + beta*log10(M/10^10) + gamma*log10(SB0/100)
    clean_c = (df_fit["r_c_C"] > 0.15) & (df_fit["r_c_C"] < 40.0) & (df_fit["SB0"] > 1.0)
    X_mat = np.column_stack([
        np.ones(clean_c.sum()),
        np.log10(np.maximum(df_fit.loc[clean_c, "M_bar"] / 1e10, 1e-5)),
        np.log10(df_fit.loc[clean_c, "SB0"] / 100.0)
    ])
    y_vec = np.log10(df_fit.loc[clean_c, "r_c_C"].values)
    coef, _, _, _ = np.linalg.lstsq(X_mat, y_vec, rcond=None)
    rc0_sb = 10.0 ** coef[0]
    beta_m = coef[1]
    gamma_sb = coef[2]

    # 従来の質量のみスケーリング (Model D1)
    alpha_1d, log_rc0_1d = np.polyfit(np.log10(df_fit.loc[clean, "v_inf_A"] / 100.0), np.log10(df_fit.loc[clean, "r_c_A"]), 1)
    rc0_1d = 10.0 ** log_rc0_1d

    print(f"\n[Extracted Surface-Brightness Core Scaling Law]")
    print(f"  r_c = {rc0_sb:.3f} * (M_bar / 10^10 M_sun)^{beta_m:+.3f} * (SB_0 / 100 L_sun/pc^2)^{gamma_sb:+.3f} kpc")

    # 3. Model D1 (質量のみ0-Param) vs Model D2 (質量 + 表面輝度 0-Param) 予測計算
    v_pred_d1 = np.zeros(n_pts)
    v_pred_d2 = np.zeros(n_pts)
    for gal in galaxies:
        m = (df["Galaxy"] == gal).values
        R = df.loc[m, "R"].values
        v_bb = df.loc[m, "Vbar_boosted"].values
        m_bar = df.loc[m, "M_bar"].values[0]
        sb0 = df.loc[m, "SB0"].values[0]

        vi = v0_btf * ((max(m_bar, 1e5) / 1e10) ** 0.25)
        rc_d1 = rc0_1d * ((vi / 100.0) ** alpha_1d)
        rc_d2 = rc0_sb * ((max(m_bar, 1e5) / 1e10) ** beta_m) * ((max(sb0, 1.0) / 100.0) ** gamma_sb)

        v_pred_d1[m] = np.sqrt(v_bb**2 + v_halo_ccg(R, vi, rc_d1)**2)
        v_pred_d2[m] = np.sqrt(v_bb**2 + v_halo_ccg(R, vi, rc_d2)**2)

    print("\n" + "=" * 82)
    print(f"{'0-Parameter Model Variant':<42} | {'k':>3} | {'RMSE':>7} | {'RAR(dex)':>8} | {'Chi2':>9}")
    print("-" * 82)
    for name, vp, k in [
        ("Model D1: 0-Param (Mass Only)", v_pred_d1, 3),
        ("Model D2: 0-Param (Mass + SB_disk)", v_pred_d2, 4),
    ]:
        rmse = np.sqrt(np.mean((df["Vobs"].values - vp) ** 2))
        rar = compute_rar_scatter(df["g_bar"].values, (vp**2) / df["R"].values, df["g_obs"].values)
        chi2 = np.sum(((df["Vobs"].values - vp) / df["e_Vobs"].values) ** 2)
        print(f"{name:<42} | {k:>3} | {rmse:>7.2f} | {rar:>8.4f} | {chi2:>9.1f}")
    print("=" * 82)

    # 4. 比較図生成
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.0), dpi=300)
    ax = axes[0]
    rc_pred_sb = rc0_sb * ((np.maximum(df_fit.loc[clean_c, "M_bar"], 1e5) / 1e10) ** beta_m) * ((df_fit.loc[clean_c, "SB0"] / 100.0) ** gamma_sb)
    ax.scatter(df_fit.loc[clean_c, "r_c_C"], rc_pred_sb, s=24, alpha=0.7, color="#2ca02c")
    lims = [0.15, 45.0]
    ax.plot(lims, lims, "k--", lw=1.3, label="1:1 Exact Prediction")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(lims)
    ax.set_ylim(lims)
    ax.set_xlabel(r"Fitted Core Radius $r_c$ (Model C) [kpc]", fontsize=11)
    ax.set_ylabel(r"Predicted $r_c(M_{\mathrm{bar}}, SB_0)$ [kpc]", fontsize=11)
    ax.set_title(rf"(a) Core Radius Scaling ($\gamma_{{SB}} = {gamma_sb:+.2f}$)", fontsize=12, fontweight="bold")
    ax.grid(True, which="both", ls=":", alpha=0.4)
    ax.legend(fontsize=9.5)

    ax = axes[1]
    g_bar = df["g_bar"].values
    ax.scatter(np.log10(g_bar), np.log10(df["g_obs"].values), s=3, alpha=0.18, color="gray", label="Observed SPARC")
    ax.scatter(np.log10(g_bar), np.log10((v_pred_d2**2) / df["R"].values), s=3, alpha=0.28, color="#2ca02c", label="Model D2 (0-Param Mass+SB)")
    gb_line = np.logspace(1.0, 5.5, 200)
    ax.plot(np.log10(gb_line), np.log10(gb_line), "k:", lw=1.2, label="1:1 Newton Line")
    rmse_d2 = np.sqrt(np.mean((df["Vobs"].values - v_pred_d2) ** 2))
    rar_d2 = compute_rar_scatter(g_bar, (v_pred_d2**2) / df["R"].values, df["g_obs"].values)
    ax.text(0.05, 0.92, f"Model D2 (0-Param):\nRMSE = {rmse_d2:.2f} km/s\nRAR $\\sigma$ = {rar_d2:.4f} dex",
            transform=ax.transAxes, fontsize=9.5, verticalalignment="top",
            bbox=dict(boxstyle="round", facecolor="white", alpha=0.85))
    ax.set_xlabel(r"$\log_{10}\, g_{\mathrm{bar}}$ [$(\mathrm{km/s})^2/\mathrm{kpc}$]", fontsize=11)
    ax.set_ylabel(r"$\log_{10}\, g_{\mathrm{obs}}$ [$(\mathrm{km/s})^2/\mathrm{kpc}$]", fontsize=11)
    ax.set_title("(b) Global RAR (0-Parameter Mass + SB)", fontsize=12, fontweight="bold")
    ax.grid(True, ls=":", alpha=0.4)
    ax.legend(fontsize=8.5, loc="lower right")

    plt.tight_layout()
    plt.savefig(OUT_FIG, dpi=300)
    print(f"Saved figure to: {OUT_FIG}")

if __name__ == "__main__":
    main()
