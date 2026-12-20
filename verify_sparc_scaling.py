import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.optimize import least_squares

# ==============================================================================
# 0. 定数・設定 (Paper III と完全同一の固定定数)
# ==============================================================================
DATA_PATH = os.path.join("ccg_data", "sparc_table2_tsv.txt")
OUT_FIG = "sparc_scaling_reduction.png"
OUT_CSV = "sparc_scaling_summary.csv"

C_KMS = 299792.458
H0_KMS_MPC = 67.36
H0_KMS_KPC = H0_KMS_MPC / 1000.0
A0 = (C_KMS * H0_KMS_KPC) / (2.0 * np.pi)  # 3425.0 (km/s)^2 / kpc
G_KPC_KMS2_MSUN = 4.30091e-6               # kpc * (km/s)^2 / M_sun

UPSILON_DISK = 0.50
UPSILON_BUL = 0.70

# ==============================================================================
# 1. 物理モデル関数 (CCG 2.0 局所ブースト + コア付き θ-ハロー)
# ==============================================================================
def gamma_ccg(g_bar):
    """有界な局所重力増強係数 Gamma(z) <= 4/3"""
    z = np.maximum(g_bar / A0, 1e-12)
    mu = (3.0 + 4.0 * z) / (4.0 * (1.0 + z))
    return 1.0 / mu

def v_halo_ccg(R, v_inf, r_c):
    """時間振動セクターから創発するコア付きダストハローの円速度"""
    x = R / np.maximum(r_c, 1e-4)
    term = 1.0 - np.arctan(x) / x
    return v_inf * np.sqrt(np.maximum(0.0, term))

def compute_rar_scatter(g_bar, g_obs_pred, g_obs_data):
    """Radial Acceleration Relation (RAR) の対数残差標準偏差 (dex)"""
    valid = (g_bar > 0) & (g_obs_pred > 0) & (g_obs_data > 0)
    res_dex = np.log10(g_obs_data[valid]) - np.log10(g_obs_pred[valid])
    return np.std(res_dex)

# ==============================================================================
# 2. SPARC Table 2 パーサー
# ==============================================================================
def load_sparc_data(filepath):
    if not os.path.exists(filepath):
        raise FileNotFoundError(
            f"データファイルが見つかりません: {filepath}\n"
            f"ccg-unified-sparc-halos/ccg_data/sparc_table2_tsv.txt を配置してください。"
        )

    rows = []
    with open(filepath, "r", encoding="utf-8") as f:
        for line in f:
            line_s = line.strip()
            if not line_s or line_s.startswith("#") or line_s.startswith("-"):
                continue
            parts = line_s.split("\t") if "\t" in line_s else line_s.split()
            if len(parts) < 8:
                continue
            try:
                gal = parts[1].strip()
                rad = float(parts[3])
                vobs = float(parts[4])
                evobs = float(parts[5])
                vgas = float(parts[6])
                vdisk = float(parts[7])
                vbul = float(parts[8])
                rows.append((gal, rad, vobs, evobs, vgas, vdisk, vbul))
            except ValueError:
                continue

    df = pd.DataFrame(rows, columns=["Galaxy", "R", "Vobs", "e_Vobs", "Vgas", "Vdisk", "Vbul"])

    vgas_sq = df["Vgas"] * np.abs(df["Vgas"])
    vdisk_sq = UPSILON_DISK * (df["Vdisk"] ** 2)
    vbul_sq = UPSILON_BUL * (df["Vbul"] ** 2)
    df["Vbar_sq"] = vgas_sq + vdisk_sq + vbul_sq

    df = df[(df["R"] > 0) & (df["Vbar_sq"] > 0)].copy()
    df["e_Vobs"] = np.maximum(df["e_Vobs"], 1.0)
    df["Vbar"] = np.sqrt(df["Vbar_sq"])
    df["g_bar"] = df["Vbar_sq"] / df["R"]
    df["g_obs"] = (df["Vobs"] ** 2) / df["R"]

    df["Gamma"] = gamma_ccg(df["g_bar"].values)
    df["Vbar_boosted"] = df["Vbar"] * np.sqrt(df["Gamma"])

    gal_mbar = {}
    for gal, gdf in df.groupby("Galaxy", sort=False):
        idx_max = gdf["R"].idxmax()
        r_max = gdf.loc[idx_max, "R"]
        vbar_sq_max = gdf.loc[idx_max, "Vbar_sq"]
        gal_mbar[gal] = (r_max * vbar_sq_max) / G_KPC_KMS2_MSUN
    df["M_bar"] = df["Galaxy"].map(gal_mbar)

    return df

# ==============================================================================
# 3. 4つのモデル (Model A 〜 D) のフィッティングと評価
# ==============================================================================
def run_all_models(df):
    galaxies = df["Galaxy"].unique()
    n_gal = len(galaxies)
    n_pts = len(df)
    print(f"Loaded SPARC dataset: {n_gal} galaxies, {n_pts} valid radial points.")

    # Model A: 現行 Paper III (2パラメータ自由フィット)
    fit_a = []
    v_pred_a = np.zeros(n_pts)
    for gal in galaxies:
        mask = (df["Galaxy"] == gal).values
        R = df.loc[mask, "R"].values
        v_obs = df.loc[mask, "Vobs"].values
        err_v = df.loc[mask, "e_Vobs"].values
        v_bb = df.loc[mask, "Vbar_boosted"].values
        m_bar = df.loc[mask, "M_bar"].values[0]

        def res_a(p):
            vh = v_halo_ccg(R, p[0], p[1])
            vm = np.sqrt(v_bb**2 + vh**2)
            return (v_obs - vm) / err_v

        opt = least_squares(res_a, x0=[100.0, 3.0], bounds=([1.0, 0.05], [1000.0, 100.0]))
        v_inf, r_c = opt.x
        vm = np.sqrt(v_bb**2 + v_halo_ccg(R, v_inf, r_c)**2)
        v_pred_a[mask] = vm
        chi2 = np.sum(((v_obs - vm) / err_v) ** 2)
        fit_a.append({"Galaxy": gal, "M_bar": m_bar, "v_inf_A": v_inf, "r_c_A": r_c, "chi2_A": chi2})

    df_fit = pd.DataFrame(fit_a)

    # スケーリング則の抽出
    clean = (df_fit["v_inf_A"] > 15.0) & (df_fit["r_c_A"] > 0.15) & (df_fit["r_c_A"] < 40.0)
    log_v100 = np.log10(df_fit.loc[clean, "v_inf_A"] / 100.0)
    log_rc = np.log10(df_fit.loc[clean, "r_c_A"])
    alpha, log_rc0 = np.polyfit(log_v100, log_rc, 1)
    rc0 = 10.0 ** log_rc0

    log_m10 = np.log10(np.maximum(df_fit.loc[clean, "M_bar"] / 1e10, 1e-5))
    log_v0 = np.median(np.log10(df_fit.loc[clean, "v_inf_A"]) - 0.25 * log_m10)
    v0_btf = 10.0 ** log_v0

    print(f"\n[Extracted Global Scaling Laws]")
    print(f"  1) Core-Velocity Relation : r_c = {rc0:.3f} * (v_inf / 100)^{alpha:.3f} kpc")
    print(f"  2) Baryonic TF Relation   : v_inf = {v0_btf:.2f} * (M_bar / 10^10 M_sun)^0.25 km/s")

    # Model B: 1パラメータ (v_inf のみ銀河ごとフィット, r_c はスケーリング則で固定)
    v_pred_b = np.zeros(n_pts)
    v_inf_b_list, r_c_b_list, chi2_b_list = [], [], []
    for gal in galaxies:
        mask = (df["Galaxy"] == gal).values
        R = df.loc[mask, "R"].values
        v_obs = df.loc[mask, "Vobs"].values
        err_v = df.loc[mask, "e_Vobs"].values
        v_bb = df.loc[mask, "Vbar_boosted"].values

        def res_b(p):
            vi = p[0]
            rc = rc0 * ((vi / 100.0) ** alpha)
            vm = np.sqrt(v_bb**2 + v_halo_ccg(R, vi, rc)**2)
            return (v_obs - vm) / err_v

        opt = least_squares(res_b, x0=[100.0], bounds=([1.0], [1000.0]))
        vi = opt.x[0]
        rc = rc0 * ((vi / 100.0) ** alpha)
        vm = np.sqrt(v_bb**2 + v_halo_ccg(R, vi, rc)**2)
        v_pred_b[mask] = vm
        v_inf_b_list.append(vi)
        r_c_b_list.append(rc)
        chi2_b_list.append(np.sum(((v_obs - vm) / err_v) ** 2))

    df_fit["v_inf_B"] = v_inf_b_list
    df_fit["r_c_B"] = r_c_b_list
    df_fit["chi2_B"] = chi2_b_list

    # Model C: 1パラメータ (v_inf を BTF則で固定, r_c のみ銀河ごとフィット)
    v_pred_c = np.zeros(n_pts)
    v_inf_c_list, r_c_c_list, chi2_c_list = [], [], []
    for gal in galaxies:
        mask = (df["Galaxy"] == gal).values
        R = df.loc[mask, "R"].values
        v_obs = df.loc[mask, "Vobs"].values
        err_v = df.loc[mask, "e_Vobs"].values
        v_bb = df.loc[mask, "Vbar_boosted"].values
        m_bar = df.loc[mask, "M_bar"].values[0]
        vi_fixed = v0_btf * ((max(m_bar, 1e5) / 1e10) ** 0.25)

        def res_c(p):
            rc = p[0]
            vm = np.sqrt(v_bb**2 + v_halo_ccg(R, vi_fixed, rc)**2)
            return (v_obs - vm) / err_v

        opt = least_squares(res_c, x0=[3.0], bounds=([0.05], [100.0]))
        rc = opt.x[0]
        vm = np.sqrt(v_bb**2 + v_halo_ccg(R, vi_fixed, rc)**2)
        v_pred_c[mask] = vm
        v_inf_c_list.append(vi_fixed)
        r_c_c_list.append(rc)
        chi2_c_list.append(np.sum(((v_obs - vm) / err_v) ** 2))

    df_fit["v_inf_C"] = v_inf_c_list
    df_fit["r_c_C"] = r_c_c_list
    df_fit["chi2_C"] = chi2_c_list

    # Model D: 0パラメータ (完全予言モデル)
    v_pred_d = np.zeros(n_pts)
    chi2_d_list = []
    for gal in galaxies:
        mask = (df["Galaxy"] == gal).values
        R = df.loc[mask, "R"].values
        v_obs = df.loc[mask, "Vobs"].values
        err_v = df.loc[mask, "e_Vobs"].values
        v_bb = df.loc[mask, "Vbar_boosted"].values
        m_bar = df.loc[mask, "M_bar"].values[0]

        vi_zero = v0_btf * ((max(m_bar, 1e5) / 1e10) ** 0.25)
        rc_zero = rc0 * ((vi_zero / 100.0) ** alpha)
        vm = np.sqrt(v_bb**2 + v_halo_ccg(R, vi_zero, rc_zero)**2)
        v_pred_d[mask] = vm
        chi2_d_list.append(np.sum(((v_obs - vm) / err_v) ** 2))

    df_fit["chi2_D"] = chi2_d_list

    # 統計サマリー比較表 (RMSE, RAR Scatter, Chi2, BIC)
    models = [
        ("Newton (Baryons Only)", df["Vbar"].values, 0),
        ("CCG Local Boost Only (Gamma<=4/3)", df["Vbar_boosted"].values, 0),
        ("Model A: 2-Param (v_inf, r_c)", v_pred_a, 2 * n_gal),
        ("Model B: 1-Param (v_inf + Scaling)", v_pred_b, 1 * n_gal + 2),
        ("Model C: 1-Param (BTF + r_c)", v_pred_c, 1 * n_gal + 1),
        ("Model D: 0-Param (Full Prediction)", v_pred_d, 3),
    ]

    summary_rows = []
    bic_ref = None
    for name, vp, k_params in models:
        rmse = np.sqrt(np.mean((df["Vobs"].values - vp) ** 2))
        g_pred = (vp ** 2) / df["R"].values
        rar_sig = compute_rar_scatter(df["g_bar"].values, g_pred, df["g_obs"].values)
        chi2_tot = np.sum(((df["Vobs"].values - vp) / df["e_Vobs"].values) ** 2)
        bic = chi2_tot + k_params * np.log(n_pts)
        if "Model A" in name:
            bic_ref = bic
        summary_rows.append({
            "Model": name,
            "k_params": k_params,
            "RMSE_kms": rmse,
            "RAR_dex": rar_sig,
            "Chi2_total": chi2_tot,
            "BIC": bic
        })

    df_sum = pd.DataFrame(summary_rows)
    df_sum["Delta_BIC_vs_A"] = df_sum["BIC"] - bic_ref

    print("\n" + "=" * 88)
    print(f"{'Model':<36} | {'k':>4} | {'RMSE':>7} | {'RAR(dex)':>8} | {'Chi2':>9} | {'Delta BIC':>10}")
    print("-" * 88)
    for _, r in df_sum.iterrows():
        print(f"{r['Model']:<36} | {int(r['k_params']):>4} | {r['RMSE_kms']:>7.2f} | "
              f"{r['RAR_dex']:>8.4f} | {r['Chi2_total']:>9.1f} | {r['Delta_BIC_vs_A']:>+10.1f}")
    print("=" * 88)

    df_fit.to_csv(OUT_CSV, index=False)
    print(f"\nSaved per-galaxy fit table to: {OUT_CSV}")
    return df, df_fit, df_sum, (rc0, alpha, v0_btf), (v_pred_a, v_pred_b, v_pred_c, v_pred_d)

# ==============================================================================
# 4. 3パネル出版品質プロットの生成
# ==============================================================================
def make_comparison_figure(df, df_fit, df_sum, params, preds):
    rc0, alpha, v0_btf = params
    v_pred_a, v_pred_b, v_pred_c, v_pred_d = preds

    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.0), dpi=300)

    # Panel 1: (v_inf, r_c) スケーリング則
    ax = axes[0]
    clean = (df_fit["v_inf_A"] > 15.0) & (df_fit["r_c_A"] > 0.15) & (df_fit["r_c_A"] < 40.0)
    ax.scatter(df_fit.loc[clean, "v_inf_A"], df_fit.loc[clean, "r_c_A"],
               s=22, alpha=0.65, color="#1f77b4", edgecolors="none", label="SPARC 2-Param Fits (Model A)")

    v_grid = np.logspace(1.2, 2.6, 100)
    rc_grid = rc0 * ((v_grid / 100.0) ** alpha)
    ax.plot(v_grid, rc_grid, color="#d62728", lw=2.2,
            label=rf"Scaling: $r_c = {rc0:.2f}\,(v_\infty/100)^{{{alpha:.2f}}}$ kpc")

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"Asymptotic Halo Velocity $v_\infty$ [km/s]", fontsize=11)
    ax.set_ylabel(r"Core Radius $r_c$ [kpc]", fontsize=11)
    ax.set_title(r"(a) Emergent $\theta$-Halo Scaling Law", fontsize=12, fontweight="bold")
    ax.grid(True, which="both", ls=":", alpha=0.4)
    ax.legend(fontsize=9, loc="upper left")

    # Panel 2: NGC 3198 回転曲線比較
    ax = axes[1]
    target_gal = "NGC3198" if "NGC3198" in df["Galaxy"].values else df["Galaxy"].values[0]
    m = (df["Galaxy"] == target_gal).values
    R_g = df.loc[m, "R"].values
    ax.errorbar(R_g, df.loc[m, "Vobs"].values, yerr=df.loc[m, "e_Vobs"].values,
                fmt="ko", ms=4, elinewidth=1, capsize=2, label=f"{target_gal} Observed")
    ax.plot(R_g, df.loc[m, "Vbar"].values, "k:", lw=1.3, label="Newton Baryons")
    ax.plot(R_g, v_pred_a[m], color="#1f77b4", lw=2.2, label="Model A (2-Param)")
    ax.plot(R_g, v_pred_c[m], color="#ff7f0e", ls="-", lw=2.0, label="Model C (1-Param BTF+$r_c$)")
    ax.plot(R_g, v_pred_b[m], color="#d62728", ls="--", lw=1.8, label="Model B (1-Param Scaling)")
    ax.plot(R_g, v_pred_d[m], color="#2ca02c", ls="-.", lw=1.8, label="Model D (0-Param Pred.)")

    ax.set_xlabel("Galactocentric Radius $R$ [kpc]", fontsize=11)
    ax.set_ylabel("Circular Velocity $V$ [km/s]", fontsize=11)
    ax.set_title(f"(b) Rotation Curve ({target_gal})", fontsize=12, fontweight="bold")
    ax.grid(True, ls=":", alpha=0.4)
    ax.legend(fontsize=8.5, loc="lower right")

    # Panel 3: Global RAR (Model B)
    ax = axes[2]
    g_bar = df["g_bar"].values
    g_obs_data = df["g_obs"].values
    g_obs_c = (v_pred_c ** 2) / df["R"].values

    ax.scatter(np.log10(g_bar), np.log10(g_obs_data), s=3, alpha=0.18, color="gray", label="Observed SPARC (3,389 pts)")
    ax.scatter(np.log10(g_bar), np.log10(g_obs_c), s=3, alpha=0.28, color="#ff7f0e", label="Model C (1-Param BTF+$r_c$)")

    gb_line = np.logspace(1.0, 5.5, 200)
    ax.plot(np.log10(gb_line), np.log10(gb_line), "k:", lw=1.2, label="1:1 Newton Line")

    rar_c = df_sum.loc[df_sum["Model"].str.contains("Model C"), "RAR_dex"].values[0]
    rmse_c = df_sum.loc[df_sum["Model"].str.contains("Model C"), "RMSE_kms"].values[0]
    ax.text(0.05, 0.92, f"Model C (1-Param BTF+$r_c$):\nRMSE = {rmse_c:.2f} km/s\nRAR $\\sigma$ = {rar_c:.4f} dex",
            transform=ax.transAxes, fontsize=9.5, verticalalignment="top",
            bbox=dict(boxstyle="round", facecolor="white", alpha=0.85))

    ax.set_xlabel(r"$\log_{10}\, g_{\mathrm{bar}}$ [$(\mathrm{km/s})^2/\mathrm{kpc}$]", fontsize=11)
    ax.set_ylabel(r"$\log_{10}\, g_{\mathrm{obs}}$ [$(\mathrm{km/s})^2/\mathrm{kpc}$]", fontsize=11)
    ax.set_title("(c) Global RAR (1-Parameter Reduced)", fontsize=12, fontweight="bold")
    ax.grid(True, ls=":", alpha=0.4)
    ax.legend(fontsize=8.5, loc="lower right")

    plt.tight_layout()
    plt.savefig(OUT_FIG, dpi=300)
    print(f"Saved 3-panel comparison figure to: {OUT_FIG}")

if __name__ == "__main__":
    df_sparc = load_sparc_data(DATA_PATH)
    df_sparc, df_fits, df_summary, scaling_params, predictions = run_all_models(df_sparc)
    make_comparison_figure(df_sparc, df_fits, df_summary, scaling_params, predictions)
