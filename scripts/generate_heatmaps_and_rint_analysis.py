import os
import shutil
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "font.size": 9.6,
    "axes.titlesize": 10.8,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.8,
    "xtick.labelsize": 8.6,
    "ytick.labelsize": 8.6,
})

BF_DIR = "DATA PENGUJIAN BF"
R_WIRE = 0.140
MCP = 41.85
R_INT_CALC = 2.50
A_EFF = 3.80e-3
H_RAD = 5.45

# ===========================================================================
# PART 1: UPGRADED 11-SCENARIO SIMULINK ERROR HEATMAP (Fig_15_heatmap_BF.png)
# ===========================================================================
sim_files = [
    ("A1\n0.5C\n25°C",     "sim_A1_05C_25C_BF.csv"),
    ("A2\n1.0C\n25°C",     "sim_A2_1C_25C_BF.csv"),
    ("A3\n2.0C\n25°C",     "sim_A3_2C_25C_BF.csv"),
    ("B1\n1C Shock\n10°C", "sim_B1_1C_10C_BF.csv"),
    ("B2\n1C Shock\n40°C", "sim_B2_1C_40C_BF.csv"),
    ("B3\n1C Shock\n60°C", "sim_B3_1C_60C_BF.csv"),
    ("E1\n1C Eq.\n10°C",   "sim_E1_1C_10C_eq_BF.csv"),
    ("E2\n1C Eq.\n40°C",   "sim_E2_1C_40C_eq_BF.csv"),
    ("E3\n1C Eq.\n60°C",   "sim_E3_1C_60C_eq_BF.csv"),
    ("D1\nPulse\n0–3.5A",  "sim_D1_Dynamic_BF.csv"),
    ("D2\nPulse\n0–6.0A",  "sim_D2_Dynamic_BF.csv"),
]

row_labels = [
    r"$\mathrm{HGR_B}$ (Core-Ref. Baseline)",
    r"$\mathrm{HGR_{BS}}$ (Surface-Driven)",
    r"$\mathrm{HGR_{Cal}}$ (Boundary Calorimetry)",
    r"$\mathrm{HGR_{ECM}}$ vs. $\dot{Q}_{\mathrm{irr}}$ (Joule)",
    r"$\mathrm{HGR_{ECM}}$ vs. $\dot{Q}_{\mathrm{Ref}}$ (Total)",
]

mat_nrmse = np.zeros((5, len(sim_files)))
for j, (_, fname) in enumerate(sim_files):
    df = pd.read_csv(os.path.join(BF_DIR, fname))
    df = df[df["Time_s"] >= 1].reset_index(drop=True)
    qref = df["HGR_Ref_W"].values
    qirr = df["Qirr_Ref_W"].values
    mat_nrmse[0, j] = np.sqrt(np.mean((df["HGR_B_W"] - qref) ** 2)) / qref.mean() * 100.0
    mat_nrmse[1, j] = np.sqrt(np.mean((df["HGR_BS_W"] - qref) ** 2)) / qref.mean() * 100.0
    mat_nrmse[2, j] = np.sqrt(np.mean((df["HGR_Cal_W"] - qref) ** 2)) / qref.mean() * 100.0
    mat_nrmse[3, j] = np.sqrt(np.mean((df["HGR_ECM_W"] - qirr) ** 2)) / qirr.mean() * 100.0
    mat_nrmse[4, j] = np.sqrt(np.mean((df["HGR_ECM_W"] - qref) ** 2)) / qref.mean() * 100.0

fig, ax = plt.subplots(figsize=(13.4, 4.9), dpi=300)
# Custom piecewise colormap: green <= 5%, yellow 5-15%, orange 15-35%, red > 35%
bounds = [0, 1, 5, 10, 20, 40, 85]
colors_hex = ["#1e8449", "#52be80", "#f7dc6f", "#f39c12", "#e67e22", "#c0392b"]
cmap = mcolors.LinearSegmentedColormap.from_list(
    "bms_compliance",
    [(0.00, "#196f3d"), (0.055, "#2ecc71"), (0.062, "#f9e79f"), (0.18, "#f39c12"), (0.45, "#e74c3c"), (1.00, "#922b21")]
)
im = ax.imshow(mat_nrmse, cmap=cmap, vmin=0, vmax=80, aspect="auto")

ax.set_xticks(np.arange(len(sim_files)))
ax.set_xticklabels([s[0] for s in sim_files], fontsize=8.4, fontweight="bold")
ax.set_yticks(np.arange(len(row_labels)))
ax.set_yticklabels(row_labels, fontsize=9.2, fontweight="bold")

# Vertical group separators
for x_sep in [2.5, 5.5, 8.5]:
    ax.axvline(x_sep, color="white", lw=2.6)

# Group headers above
group_headers = [
    (1.0, "Group A: C-Rate"),
    (4.0, "Group B: Non-Eq. Shock"),
    (7.0, "Group E: Pre-Equil."),
    (9.5, "Group D: Dynamic Pulse"),
]
for gx, glbl in group_headers:
    ax.text(gx, -0.72, glbl, ha="center", va="center", fontsize=8.8, fontweight="bold", color="#1b4f72")

for i in range(mat_nrmse.shape[0]):
    for j in range(mat_nrmse.shape[1]):
        val = mat_nrmse[i, j]
        status = "OK" if val <= 5.0 else "FAIL"
        txt_col = "white" if (val <= 3.0 or val >= 28.0) else "#111111"
        ax.text(j, i, f"{val:.2f}%\n[{status}]", ha="center", va="center",
                fontsize=7.6, fontweight="bold", color=txt_col)

cbar = plt.colorbar(im, ax=ax, fraction=0.022, pad=0.018)
cbar.set_label("Tracking Error, NRMSE (%)", fontsize=9.2, fontweight="bold")
ax.set_title("11-Scenario HGR Estimator NRMSE Compliance Matrix (Panasonic NCR18650BF, Simulink R2024b; BMS Pass Limit ≤ 5%)", pad=24)

plt.tight_layout()
p15 = os.path.join(BF_DIR, "Fig_15_heatmap_BF.png")
plt.savefig(p15, dpi=300, bbox_inches="tight", facecolor="white")
shutil.copy2(p15, "Fig_15_heatmap_BF.png")
plt.close()
print("Updated 11-scenario Fig_15_heatmap_BF.png cleanly!")

# ===========================================================================
# PART 2: EXPERIMENTAL vs. SIMULINK T_SURF ERROR HEATMAP + R_INT COMPARISON
# ===========================================================================
def load_exp(fname):
    df = pd.read_csv(os.path.join(BF_DIR, fname))
    ts = pd.to_datetime(df["iso_timestamp"])
    t_abs = (ts - ts.iloc[0]).dt.total_seconds().values
    I_A = np.abs(df["ina.mA (mA)"].values.astype(float)) / 1000.0
    V_raw = df["ina.V (V)"].values.astype(float)
    V_true = V_raw + I_A * R_WIRE

    ntc0 = df["ntc[0] (°C)"].values.astype(float)
    ntc1 = df["ntc[1] (°C)"].values.astype(float)
    ntc2 = df["ntc[2] (°C)"].values.astype(float)
    T_mean = (ntc0 + ntc1 + ntc2) / 3.0
    Ta = df["dht.t1 (°C)"].values.astype(float)

    act = np.where(I_A >= 0.4)[0]
    i_on, i_off = act[0], act[-1]
    dis_all = np.arange(i_on, i_off + 1)
    i_cut25 = dis_all[V_true[dis_all] <= 2.50][0]
    dis = np.arange(i_on, i_cut25 + 1)

    t_dis = t_abs[dis] - t_abs[i_on]
    dt_arr = np.diff(t_dis, prepend=t_dis[0])
    Q_cum = np.cumsum(I_A[dis] * dt_arr) / 3600.0
    dod = Q_cum / Q_cum[-1] * 100.0

    # Instantaneous Load-ON DC resistance (with R_wire compensated)
    r_dc_on = (V_true[i_on - 1] - V_true[i_on + 2]) / (I_A[i_on + 2] - I_A[i_on - 1]) * 1e3  # mOhm

    # Cooldown tau
    cd = np.arange(i_off + 11, len(df))
    t_cd = t_abs[cd] - t_abs[cd[0]]
    dT_cd = T_mean[cd] - Ta[cd]
    popt, _ = curve_fit(lambda x, a, tau: a * np.exp(-x / tau), t_cd, dT_cd, p0=[dT_cd[0], 1100.0])

    return {
        "t_dis": t_dis, "I": I_A[dis], "V": V_true[dis], "V_raw": V_raw[dis],
        "ntc0": ntc0[dis], "ntc1": ntc1[dis], "ntc2": ntc2[dis], "T_mean": T_mean[dis],
        "Ta": Ta[dis], "dod": dod, "Q_tot": Q_cum[-1], "r_dc_on": r_dc_on, "tau": popt[1],
    }

def load_sim(fname):
    df = pd.read_csv(os.path.join(BF_DIR, fname))
    df = df[df["Time_s"] >= 1].reset_index(drop=True)
    df["DOD_pct"] = (df["SOC"].iloc[0] - df["SOC"]) / df["SOC"].iloc[0] * 100.0
    return df

e05 = load_exp("exp_05C_raw_2026-12-03.csv")
e10 = load_exp("exp_1C_raw_2026-12-03.csv")
s05_cal = load_sim("sim_EXP05_BF_h48.csv")
s05_h10 = load_sim("sim_EXP05_BF_h10.csv")
s10_cal = load_sim("sim_EXP10_BF_h56.csv")
s10_h10 = load_sim("sim_EXP10_BF_h10.csv")

# Build Experimental vs Simulink T_surf RMSE matrix (4 sensor targets x 8 comparison columns)
sensor_rows = [
    ("NTC[0]: Mid-Body", "ntc0"),
    ("NTC[1]: Near (+) Tab", "ntc1"),
    ("NTC[2]: Near (−) Base", "ntc2"),
    ("3-NTC Axial Mean", "T_mean"),
]
comp_cols = [
    ("0.5C Time\n(h_cal=4.79)", e05, s05_cal, "time"),
    ("0.5C DOD\n(h_cal=4.79)",  e05, s05_cal, "dod"),
    ("0.5C Time\n(h=10.0)",     e05, s05_h10, "time"),
    ("0.5C DOD\n(h=10.0)",      e05, s05_h10, "dod"),
    ("1.0C Time\n(h_cal=5.58)", e10, s10_cal, "time"),
    ("1.0C DOD\n(h_cal=5.58)",  e10, s10_cal, "dod"),
    ("1.0C Time\n(h=10.0)",     e10, s10_h10, "time"),
    ("1.0C DOD\n(h=10.0)",      e10, s10_h10, "dod"),
]

rmse_mat = np.zeros((len(sensor_rows), len(comp_cols)))
mae_mat  = np.zeros((len(sensor_rows), len(comp_cols)))

print("\n=== EXPERIMENTAL vs. SIMULINK T_SURF RMSE (°C) MATRIX ===")
header = f"{'Sensor':22s} | " + " | ".join([c[0].replace("\n", " ") for c in comp_cols])
print(header)
print("-" * len(header))
for i, (slbl, skey) in enumerate(sensor_rows):
    vals_str = []
    for j, (_, exp, sim, mode) in enumerate(comp_cols):
        if mode == "time":
            tmax = min(exp["t_dis"][-1], sim["Time_s"].max())
            m = (exp["t_dis"] >= 1.0) & (exp["t_dis"] <= tmax)
            tsim = np.interp(exp["t_dis"][m], sim["Time_s"], sim["T_Surf_C"])
            texp = exp[skey][m]
        else:
            m = (exp["dod"] >= 0.5) & (exp["dod"] <= 94.5)
            tsim = np.interp(exp["dod"][m], sim["DOD_pct"], sim["T_Surf_C"])
            texp = exp[skey][m]
        rmse_mat[i, j] = np.sqrt(np.mean((tsim - texp) ** 2))
        mae_mat[i, j]  = np.mean(np.abs(tsim - texp))
        vals_str.append(f"{rmse_mat[i, j]:5.3f}")
    print(f"{slbl:22s} | " + " | ".join(vals_str))

# ===========================================================================
# PART 3: R_INT COMPARISON (ELECTRICAL R0 & THERMAL R_int,eff)
# ===========================================================================
dod_grid = np.linspace(5, 90, 86)
V05_g = np.interp(dod_grid, e05["dod"], e05["V"])
V10_g = np.interp(dod_grid, e10["dod"], e10["V"])
dI = e10["I"].mean() - e05["I"].mean()  # 3.0984 - 1.5447 = 1.5537 A
R_exp_diff_mOhm = (V05_g - V10_g) / dI * 1e3

# Also compute Simulink differential resistance (V_sim_05 - V_sim_10) / dI AND true R0_used_Ohm!
V05_sim_g = np.interp(dod_grid, s05_cal["DOD_pct"], s05_cal["V_bat_V"])
V10_sim_g = np.interp(dod_grid, s10_cal["DOD_pct"], s10_cal["V_bat_V"])
R_sim_diff_mOhm = (V05_sim_g - V10_sim_g) / dI * 1e3
R0_sim05_mOhm = np.interp(dod_grid, s05_cal["DOD_pct"], s05_cal["R0_used_Ohm"]) * 1e3
R0_sim10_mOhm = np.interp(dod_grid, s10_cal["DOD_pct"], s10_cal["R0_used_Ohm"]) * 1e3
Req_25_mOhm   = np.interp(dod_grid, s10_cal["DOD_pct"], s10_cal["Req_ECM_Ohm"]) * 1e3

# Thermal resistance breakdown
R_tot_05 = e05["tau"] / MCP
R_tot_10 = e10["tau"] / MCP
R_ext_05 = R_tot_05 - R_INT_CALC
R_ext_10 = R_tot_10 - R_INT_CALC
Bi_05 = R_INT_CALC / R_ext_05
Bi_10 = R_INT_CALC / R_ext_10

print("\n=== ELECTRICAL R_INT COMPARISON (mOhm) ===")
print(f"  Exp NCR18650B Load-ON R_DC (SOC~100%)   : 0.5C = {e05['r_dc_on']:.1f} mOhm | 1.0C = {e10['r_dc_on']:.1f} mOhm")
print(f"  Sim NCR18650BF R0 at SOC=100% (27°C)    : 0.5C = {s05_cal['R0_used_Ohm'].iloc[0]*1e3:.1f} mOhm | 1.0C = {s10_cal['R0_used_Ohm'].iloc[0]*1e3:.1f} mOhm")
print(f"  Exp Differential R_eff (DOD 5..90%)     : mean = {R_exp_diff_mOhm.mean():.1f} mOhm (mid DOD 20-70%: {R_exp_diff_mOhm[(dod_grid>=20)&(dod_grid<=70)].mean():.1f} mOhm, min={R_exp_diff_mOhm.min():.1f}, max={R_exp_diff_mOhm.max():.1f})")
print(f"  Sim Differential R_eff (DOD 5..90%)     : mean = {R_sim_diff_mOhm.mean():.1f} mOhm (mid DOD 20-70%: {R_sim_diff_mOhm[(dod_grid>=20)&(dod_grid<=70)].mean():.1f} mOhm)")
print(f"  Sim True R0_used (0.5C / 1.0C, 5..90%)  : 0.5C mean = {R0_sim05_mOhm.mean():.1f} mOhm | 1.0C mean = {R0_sim10_mOhm.mean():.1f} mOhm | Req(25C) mean = {Req_25_mOhm.mean():.1f} mOhm")

print("\n=== THERMAL R_INT COMPARISON (K/W) ===")
print(f"  Analytical R_int,eff = R_th,jelly (2.42) + R_case (0.08) = {R_INT_CALC:.2f} K/W")
print(f"  Exp Cooldown R_tot = tau / (m*cp)       : 0.5C = {R_tot_05:.2f} K/W (R_ext={R_ext_05:.2f} K/W, Bi={Bi_05:.3f}) | 1.0C = {R_tot_10:.2f} K/W (R_ext={R_ext_10:.2f} K/W, Bi={Bi_10:.3f})")
print(f"  Note: R_int,eff accounts for {R_INT_CALC/R_tot_05*100:.1f}% (0.5C) to {R_INT_CALC/R_tot_10*100:.1f}% (1.0C) of total thermal resistance R_tot.")

# Plot Fig_Exp_Sim_Heatmap_BF.png (2 panels: Left = T_surf Error Heatmap, Right = Electrical R_int Comparison)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 4.9), dpi=300, gridspec_kw={"width_ratios": [1.35, 1.0]})

cmap_t = mcolors.LinearSegmentedColormap.from_list(
    "temp_err", [(0.0, "#196f3d"), (0.25, "#52be80"), (0.50, "#f7dc6f"), (0.80, "#e67e22"), (1.0, "#c0392b")]
)
im1 = ax1.imshow(rmse_mat, cmap=cmap_t, vmin=0.0, vmax=1.5, aspect="auto")
ax1.set_xticks(np.arange(len(comp_cols)))
ax1.set_xticklabels([c[0] for c in comp_cols], fontsize=7.8, fontweight="bold")
ax1.set_yticks(np.arange(len(sensor_rows)))
ax1.set_yticklabels([r[0] for r in sensor_rows], fontsize=8.8, fontweight="bold")
ax1.axvline(3.5, color="white", lw=2.8)
ax1.axvline(1.5, color="white", lw=1.2, ls="--")
ax1.axvline(5.5, color="white", lw=1.2, ls="--")

for i in range(rmse_mat.shape[0]):
    for j in range(rmse_mat.shape[1]):
        rv = rmse_mat[i, j]
        mv = mae_mat[i, j]
        tc = "white" if (rv <= 0.35 or rv >= 1.15) else "#111111"
        ax1.text(j, i, f"{rv:.2f}°C\n(MAE {mv:.2f})", ha="center", va="center", fontsize=7.1, fontweight="bold", color=tc)

cbar1 = plt.colorbar(im1, ax=ax1, fraction=0.032, pad=0.02)
cbar1.set_label(r"$T_{\mathrm{surf}}$ RMSE ($^\circ$C)", fontsize=8.8, fontweight="bold")
ax1.set_title(r"(a) Surface Temperature ($T_{\mathrm{surf}}$) Error Heatmap: Exp. vs. Simulink")

# Panel (b): Electrical Internal Resistance R_int(DOD) Comparison
ax2.plot(dod_grid, R_exp_diff_mOhm, color="#111111", lw=2.3, label=r"Exp. NCR18650B $\Delta V/\Delta I$ (0.5C vs 1C)")
ax2.plot(dod_grid, R0_sim05_mOhm, color="#1f77b4", lw=1.9, ls="--", label=r"Simulink NCR18650BF $R_0$ (0.5C)")
ax2.plot(dod_grid, R0_sim10_mOhm, color="#d62728", lw=1.9, ls="-.", label=r"Simulink NCR18650BF $R_0$ (1.0C)")
ax2.plot(dod_grid, Req_25_mOhm, color="#9467bd", lw=1.5, ls=":", label=r"Static $R_{\mathrm{eq}}(\mathrm{SOC}, 25^\circ\mathrm{C})$")
ax2.scatter([0.5, 0.5], [e05["r_dc_on"], e10["r_dc_on"]], color=["#1f77b4", "#d62728"], s=45, zorder=6,
            marker="D", label=r"Exp. Load-ON $R_{\mathrm{DC,1s}}$ (41–42 m$\Omega$)")
ax2.set_xlim(-2, 92)
ax2.set_ylim(20, 125)
ax2.set_xlabel("Normalized Depth of Discharge, DOD (%)")
ax2.set_ylabel(r"Internal Resistance, $R_{\mathrm{int}}$ (m$\Omega$)")
ax2.set_title(r"(b) Electrical Internal Resistance: Exp. NCR18650B vs. Simulink BF")
ax2.legend(loc="upper left", frameon=True, framealpha=0.95, fontsize=7.4)
ax2.grid(True, alpha=0.3)

plt.tight_layout()
p_exp = os.path.join(BF_DIR, "Fig_Exp_Sim_Heatmap_BF.png")
plt.savefig(p_exp, dpi=300, bbox_inches="tight", facecolor="white")
shutil.copy2(p_exp, "Fig_Exp_Sim_Heatmap_BF.png")
plt.close()
print("Generated Fig_Exp_Sim_Heatmap_BF.png cleanly!")
