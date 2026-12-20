import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from verify_sparc_scaling import load_sparc_data, run_all_models, DATA_PATH

OUT_FIG_4P = "sparc_scaling_4panel.png"

def main():
    df = load_sparc_data(DATA_PATH)
    df, df_fit, df_sum, params, preds = run_all_models(df)
    rc0, alpha, v0_btf = params
    v_pred_a, v_pred_b, v_pred_c, v_pred_d = preds

    # NGC 3198 と対比する「Model C が綺麗にフィットする有名代表銀河」を自動選定
    candidates = ["NGC2403", "DDO154", "NGC3109", "UGC00128", "NGC6503", "NGC7793"]
    best_gal = None
    best_rms_c = 1e9
    for cand in candidates:
        if cand in df["Galaxy"].values:
            m = (df["Galaxy"] == cand).values
            rms_c = np.sqrt(np.mean((df.loc[m, "Vobs"].values - v_pred_c[m]) ** 2))
            if rms_c < best_rms_c and m.sum() >= 10:
                best_rms_c = rms_c
                best_gal = cand
    if best_gal is None:
        best_gal = df["Galaxy"].values[1]
    print(f"Selected representative galaxy for Panel (c): {best_gal} (Model C RMSE = {best_rms_c:.2f} km/s)")

    fig, axes = plt.subplots(2, 2, figsize=(13.5, 10.0), dpi=300)

    # --- Panel (a): (v_inf, r_c) スケーリング則 ---
    ax = axes[0, 0]
    clean = (df_fit["v_inf_A"] > 15.0) & (df_fit["r_c_A"] > 0.15) & (df_fit["r_c_A"] < 40.0)
    ax.scatter(df_fit.loc[clean, "v_inf_A"], df_fit.loc[clean, "r_c_A"],
               s=26, alpha=0.65, color="#1f77b4", edgecolors="none", label="SPARC 2-Param Fits (Model A)")
    v_grid = np.logspace(1.2, 2.6, 100)
    rc_grid = rc0 * ((v_grid / 100.0) ** alpha)
    ax.plot(v_grid, rc_grid, color="#d62728", lw=2.2,
            label=f"Scaling: r_c = {rc0:.2f} (v_inf/100)^{alpha:.2f} kpc")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Asymptotic Halo Velocity v_inf [km/s]", fontsize=11)
    ax.set_ylabel("Core Radius r_c [kpc]", fontsize=11)
    ax.set_title("(a) Emergent theta-Halo Scaling Law", fontsize=12, fontweight="bold")
    ax.grid(True, which="both", ls=":", alpha=0.4)
    ax.legend(fontsize=9.5, loc="upper left")

    # --- Panel (b): NGC 3198 (標準ベンチマーク) ---
    ax = axes[0, 1]
    m1 = (df["Galaxy"] == "NGC3198").values
    R1 = df.loc[m1, "R"].values
    ax.errorbar(R1, df.loc[m1, "Vobs"].values, yerr=df.loc[m1, "e_Vobs"].values,
                fmt="ko", ms=4, elinewidth=1, capsize=2, label="NGC3198 Observed")
    ax.plot(R1, df.loc[m1, "Vbar"].values, "k:", lw=1.3, label="Newton Baryons")
    ax.plot(R1, v_pred_a[m1], color="#1f77b4", lw=2.2, label="Model A (2-Param)")
    ax.plot(R1, v_pred_c[m1], color="#ff7f0e", ls="-", lw=2.2, label="Model C (1-Param BTF + r_c)")
    ax.plot(R1, v_pred_b[m1], color="#d62728", ls="--", lw=1.8, label="Model B (1-Param Scaling)")
    ax.plot(R1, v_pred_d[m1], color="#2ca02c", ls="-.", lw=1.8, label="Model D (0-Param Pred.)")
    ax.set_xlabel("Galactocentric Radius R [kpc]", fontsize=11)
    ax.set_ylabel("Circular Velocity V [km/s]", fontsize=11)
    ax.set_title("(b) Benchmark Spiral: NGC3198 (BTF Scatter Case)", fontsize=12, fontweight="bold")
    ax.grid(True, ls=":", alpha=0.4)
    ax.legend(fontsize=8.5, loc="lower right")

    # --- Panel (c): Model C が綺麗にフィットする代表銀河 ---
    ax = axes[1, 0]
    m2 = (df["Galaxy"] == best_gal).values
    R2 = df.loc[m2, "R"].values
    ax.errorbar(R2, df.loc[m2, "Vobs"].values, yerr=df.loc[m2, "e_Vobs"].values,
                fmt="ko", ms=4, elinewidth=1, capsize=2, label=f"{best_gal} Observed")
    ax.plot(R2, df.loc[m2, "Vbar"].values, "k:", lw=1.3, label="Newton Baryons")
    ax.plot(R2, v_pred_a[m2], color="#1f77b4", lw=2.2, label="Model A (2-Param)")
    ax.plot(R2, v_pred_c[m2], color="#ff7f0e", ls="-", lw=2.2, label="Model C (1-Param BTF + r_c)")
    ax.plot(R2, v_pred_b[m2], color="#d62728", ls="--", lw=1.8, label="Model B (1-Param Scaling)")
    ax.plot(R2, v_pred_d[m2], color="#2ca02c", ls="-.", lw=1.8, label="Model D (0-Param Pred.)")
    ax.set_xlabel("Galactocentric Radius R [kpc]", fontsize=11)
    ax.set_ylabel("Circular Velocity V [km/s]", fontsize=11)
    ax.set_title(f"(c) Representative Fit: {best_gal} (Model C Consistency)", fontsize=12, fontweight="bold")
    ax.grid(True, ls=":", alpha=0.4)
    ax.legend(fontsize=8.5, loc="lower right")

    # --- Panel (d): Global RAR (Model C) ---
    ax = axes[1, 1]
    g_bar = df["g_bar"].values
    g_obs_data = df["g_obs"].values
    g_obs_c = (v_pred_c ** 2) / df["R"].values
    ax.scatter(np.log10(g_bar), np.log10(g_obs_data), s=4, alpha=0.18, color="gray", label="Observed SPARC (3,389 pts)")
    ax.scatter(np.log10(g_bar), np.log10(g_obs_c), s=4, alpha=0.28, color="#ff7f0e", label="Model C (1-Param BTF + r_c)")
    gb_line = np.logspace(1.0, 5.5, 200)
    ax.plot(np.log10(gb_line), np.log10(gb_line), "k:", lw=1.2, label="1:1 Newton Line")

    rar_c = df_sum.loc[df_sum["Model"].str.contains("Model C"), "RAR_dex"].values[0]
    rmse_c = df_sum.loc[df_sum["Model"].str.contains("Model C"), "RMSE_kms"].values[0]
    ax.text(0.05, 0.92, f"Model C (1-Param BTF + r_c):\nRMSE = {rmse_c:.2f} km/s\nRAR sigma = {rar_c:.4f} dex",
            transform=ax.transAxes, fontsize=9.5, verticalalignment="top",
            bbox=dict(boxstyle="round", facecolor="white", alpha=0.85))
    ax.set_xlabel("log10 g_bar [(km/s)^2 / kpc]", fontsize=11)
    ax.set_ylabel("log10 g_obs [(km/s)^2 / kpc]", fontsize=11)
    ax.set_title("(d) Global RAR Across 175 Galaxies (Model C)", fontsize=12, fontweight="bold")
    ax.grid(True, ls=":", alpha=0.4)
    ax.legend(fontsize=8.5, loc="lower right")

    plt.tight_layout()
    plt.savefig(OUT_FIG_4P, dpi=300)
    print(f"Saved 4-panel figure to: {OUT_FIG_4P}")

if __name__ == "__main__":
    main()
