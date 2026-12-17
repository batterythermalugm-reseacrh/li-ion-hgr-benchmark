import os
import shutil
import numpy as np
import pandas as pd
from scipy.signal import savgol_filter
from scipy.io import loadmat
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "font.size": 9.8,
    "axes.titlesize": 10.6,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.8,
    "xtick.labelsize": 8.8,
    "ytick.labelsize": 8.8,
    "legend.fontsize": 7.9,
})

BF_DIR = "DATA PENGUJIAN BF"
mat = loadmat(os.path.join(BF_DIR, "lookup_tables_BF.mat"))
soc_bp = mat["soc_bp"].ravel()
U25 = mat["U25"].ravel()
dudt_soc = mat["dudt_soc"].ravel()
dudt_val = mat["dudt_val"].ravel()
req_soc = mat["req_soc"].ravel()
req_val = mat["req_val"].ravel()
mcp = float(mat["mcp_bf"].ravel()[0])  # 41.85 J/K

A_eff = 3.80e-3
h_conv = 10.0
eps = 0.85
sigma_sb = 5.67e-8


def nrmse_pct(est, ref):
    return np.sqrt(np.mean((est - ref) ** 2)) / np.mean(ref) * 100.0


def rmse_val(est, ref):
    return np.sqrt(np.mean((est - ref) ** 2))


def compute_hgr_bs(I_arr, V_arr, Ts_C, soc_arr):
    # Exact Bernardi surface formulation using linear U(SOC, T) = U25 + dUdT*(T - 25)
    u25_i = np.interp(soc_arr, soc_bp, U25)
    dudt_i = np.interp(soc_arr, dudt_soc, dudt_val)
    U_surf = u25_i + dudt_i * (Ts_C - 25.0)
    Ts_K = Ts_C + 273.15
    return I_arr * (U_surf - V_arr) - I_arr * Ts_K * dudt_i


def compute_hgr_cal(Ts_C, Ta_C, dt=1.0, sg_win=None):
    if sg_win is None or sg_win <= 1:
        # Backward 1-s finite difference matching Simulink Unit Delay
        dTdt = np.zeros_like(Ts_C)
        dTdt[1:] = np.diff(Ts_C) / dt
        dTdt[0] = dTdt[1]
        Ts_used = Ts_C
    else:
        Ts_used = savgol_filter(Ts_C, sg_win, 2)
        dTdt = savgol_filter(Ts_C, sg_win, 2, deriv=1, delta=dt)
    Ts_K = Ts_used + 273.15
    Ta_K = Ta_C + 273.15
    UA_eff = h_conv * A_eff + eps * sigma_sb * A_eff * (Ts_K + Ta_K) * (Ts_K ** 2 + Ta_K ** 2)
    return mcp * dTdt + UA_eff * (Ts_used - Ta_C)


def compute_hgr_ecm(I_arr, soc_arr):
    req_i = np.interp(soc_arr, req_soc, req_val)
    return (I_arr ** 2) * req_i


# ---------------------------------------------------------------------------
# 1. Load Simulink Dynamic & Baseline CSVs (t >= 1 s)
# ---------------------------------------------------------------------------
df_A2 = pd.read_csv(os.path.join(BF_DIR, "sim_A2_1C_25C_BF.csv"))
df_A2 = df_A2[df_A2["Time_s"] >= 1].reset_index(drop=True)

df_B2 = pd.read_csv(os.path.join(BF_DIR, "sim_B2_1C_40C_BF.csv"))
df_B2 = df_B2[df_B2["Time_s"] >= 1].reset_index(drop=True)

df_D1 = pd.read_csv(os.path.join(BF_DIR, "sim_D1_Dynamic_BF.csv"))
df_D1 = df_D1[df_D1["Time_s"] >= 1].reset_index(drop=True)

df_D2 = pd.read_csv(os.path.join(BF_DIR, "sim_D2_Dynamic_BF.csv"))
df_D2 = df_D2[df_D2["Time_s"] >= 1].reset_index(drop=True)

lines = []
def log(s=""):
    print(s)
    lines.append(s)

log("====================================================================================================")
log("DYNAMIC PULSE BENCHMARK SUMMARY — PANASONIC NCR18650BF (Simulink R2024b, T_amb = 25 C, h = 10)")
log("====================================================================================================")
for name, df in [("D1 (0-3.5A Pulse)", df_D1), ("D2 (0-6.0A EV Pulse)", df_D2)]:
    qref = df["HGR_Ref_W"].values
    qirr = df["Qirr_Ref_W"].values
    qbs = df["HGR_BS_W"].values
    qcal = df["HGR_Cal_W"].values
    qecm = df["HGR_ECM_W"].values
    qecm_rev = qecm - df["I_A"].values * 298.15 * df["dUdT_VperK"].values
    dT = df["T_Cell_C"].values - df["T_Surf_C"].values
    log(f"{name:22s} | Dur={df['Time_s'].max():.0f} s | I_mean={df['I_A'].mean():.3f} A | "
        f"Tc_max={df['T_Cell_C'].max():.2f} C | dT_max={dT.max():.2f} K | "
        f"QRef_mean={qref.mean():.4f} W (Qirr={qirr.mean():.4f} W)")
    log(f"   HGR_BS      : RMSE={rmse_val(qbs, qref):.4f} W ({nrmse_pct(qbs, qref):.2f}%)")
    log(f"   HGR_Cal     : RMSE={rmse_val(qcal, qref):.4f} W ({nrmse_pct(qcal, qref):.2f}%)")
    log(f"   HGR_ECM(irr): RMSE={rmse_val(qecm, qirr):.4f} W ({nrmse_pct(qecm, qirr):.2f}%)")
    log(f"   HGR_ECM(tot): RMSE={rmse_val(qecm, qref):.4f} W ({nrmse_pct(qecm, qref):.2f}%)")
    log(f"   HGR_ECM+Rev : RMSE={rmse_val(qecm_rev, qref):.4f} W ({nrmse_pct(qecm_rev, qref):.2f}%)")

# ---------------------------------------------------------------------------
# 2. Monte Carlo Sensor-Noise Sensitivity Analysis (N = 100 trials)
# ---------------------------------------------------------------------------
rng = np.random.default_rng(2026)
N_MC = 100

# Realistic Benchtop/BMS Noise Spec:
#   sigma_T = 0.066 C (measured NTC noise from user benchtop ESP32 rig)
#   sigma_V = 3.0 mV  (calibrated INA voltage noise ~2.9 mV)
#   sigma_I = 10.0 mA (0.010 A shunt/Hall BMS sensor noise)
SIG_T_BENCH = 0.066
SIG_V_BENCH = 0.003
SIG_I_BENCH = 0.010

log("\n====================================================================================================")
log(f"MONTE CARLO SENSOR-NOISE SENSITIVITY (N={N_MC}, sigma_T={SIG_T_BENCH:.3f} C, sigma_V={SIG_V_BENCH*1e3:.1f} mV, sigma_I={SIG_I_BENCH*1e3:.0f} mA)")
log("====================================================================================================")

mc_summary = {}
for sc_name, df in [("A2 (1C CC, 25C)", df_A2), ("B2 (1C Shock, 40C)", df_B2), ("D1 (0-3.5A Pulse)", df_D1)]:
    I0 = df["I_A"].values
    V0 = df["V_bat_V"].values
    Ts0 = df["T_Surf_C"].values
    Ta0 = df["T_Amb_C"].values
    soc0 = df["SOC"].values
    qref = df["HGR_Ref_W"].values
    qirr = df["Qirr_Ref_W"].values
    N = len(I0)

    # Noise-free baselines
    nf_bs = nrmse_pct(df["HGR_BS_W"].values, qref)
    nf_cal = nrmse_pct(df["HGR_Cal_W"].values, qref)
    nf_ecm_tot = nrmse_pct(df["HGR_ECM_W"].values, qref)
    nf_ecm_irr = nrmse_pct(df["HGR_ECM_W"].values, qirr)

    res = {k: [] for k in ["BS", "Cal_raw", "Cal_SG31", "Cal_SG61", "Cal_SG101", "ECM_tot", "ECM_irr"]}
    for _ in range(N_MC):
        In = I0 + rng.normal(0.0, SIG_I_BENCH, N)
        Vn = V0 + rng.normal(0.0, SIG_V_BENCH, N)
        Tsn = Ts0 + rng.normal(0.0, SIG_T_BENCH, N)
        Tan = Ta0 + rng.normal(0.0, SIG_T_BENCH, N)

        q_bs_n = compute_hgr_bs(In, Vn, Tsn, soc0)
        q_cal_raw = compute_hgr_cal(Tsn, Tan, dt=1.0, sg_win=None)
        q_cal_31 = compute_hgr_cal(Tsn, Tan, dt=1.0, sg_win=31)
        q_cal_61 = compute_hgr_cal(Tsn, Tan, dt=1.0, sg_win=61)
        q_cal_101 = compute_hgr_cal(Tsn, Tan, dt=1.0, sg_win=101)
        q_ecm_n = compute_hgr_ecm(In, soc0)

        res["BS"].append(nrmse_pct(q_bs_n, qref))
        res["Cal_raw"].append(nrmse_pct(q_cal_raw, qref))
        res["Cal_SG31"].append(nrmse_pct(q_cal_31, qref))
        res["Cal_SG61"].append(nrmse_pct(q_cal_61, qref))
        res["Cal_SG101"].append(nrmse_pct(q_cal_101, qref))
        res["ECM_tot"].append(nrmse_pct(q_ecm_n, qref))
        res["ECM_irr"].append(nrmse_pct(q_ecm_n, qirr))

    mc_summary[sc_name] = {k: (np.mean(v), np.std(v)) for k, v in res.items()}
    mc_summary[sc_name]["NF"] = (nf_bs, nf_cal, nf_ecm_tot, nf_ecm_irr)

    log(f"\nScenario {sc_name}:")
    log(f"  Noise-free : BS={nf_bs:.2f}% | Cal={nf_cal:.2f}% | ECM(irr)={nf_ecm_irr:.2f}% | ECM(tot)={nf_ecm_tot:.2f}%")
    for k in ["BS", "Cal_raw", "Cal_SG31", "Cal_SG61", "Cal_SG101", "ECM_irr", "ECM_tot"]:
        m, s = mc_summary[sc_name][k]
        log(f"  Noisy {k:10s}: {m:7.2f}% ± {s:5.2f}%")

# ---------------------------------------------------------------------------
# 3. Parametric Noise Sweeps on A2 and D1 (for clean curve plots)
# ---------------------------------------------------------------------------
# Sweep A: Temperature noise sigma_T in [0, 0.01, 0.02, 0.04, 0.066, 0.10, 0.15, 0.20] C
sigT_grid = np.array([0.0, 0.01, 0.02, 0.04, 0.066, 0.10, 0.15, 0.20])
sweep_A2_SG61, sweep_A2_SG101, sweep_D1_SG31, sweep_D1_SG61, sweep_D1_SG101 = [], [], [], [], []
sweep_A2_BS_T, sweep_D1_BS_T = [], []

for st in sigT_grid:
    # Average over 30 trials per point
    vals = {k: [] for k in ["A2_61", "A2_101", "D1_31", "D1_61", "D1_101", "A2_BS", "D1_BS"]}
    for _ in range(30):
        # A2
        Tsn = df_A2["T_Surf_C"].values + rng.normal(0.0, st, len(df_A2))
        Tan = df_A2["T_Amb_C"].values + rng.normal(0.0, st, len(df_A2))
        qref = df_A2["HGR_Ref_W"].values
        vals["A2_61"].append(nrmse_pct(compute_hgr_cal(Tsn, Tan, 1.0, 61), qref))
        vals["A2_101"].append(nrmse_pct(compute_hgr_cal(Tsn, Tan, 1.0, 101), qref))
        vals["A2_BS"].append(nrmse_pct(compute_hgr_bs(df_A2["I_A"].values, df_A2["V_bat_V"].values, Tsn, df_A2["SOC"].values), qref))
        # D1
        TsnD = df_D1["T_Surf_C"].values + rng.normal(0.0, st, len(df_D1))
        TanD = df_D1["T_Amb_C"].values + rng.normal(0.0, st, len(df_D1))
        qrefD = df_D1["HGR_Ref_W"].values
        vals["D1_31"].append(nrmse_pct(compute_hgr_cal(TsnD, TanD, 1.0, 31), qrefD))
        vals["D1_61"].append(nrmse_pct(compute_hgr_cal(TsnD, TanD, 1.0, 61), qrefD))
        vals["D1_101"].append(nrmse_pct(compute_hgr_cal(TsnD, TanD, 1.0, 101), qrefD))
        vals["D1_BS"].append(nrmse_pct(compute_hgr_bs(df_D1["I_A"].values, df_D1["V_bat_V"].values, TsnD, df_D1["SOC"].values), qrefD))

    sweep_A2_SG61.append(np.mean(vals["A2_61"]))
    sweep_A2_SG101.append(np.mean(vals["A2_101"]))
    sweep_D1_SG31.append(np.mean(vals["D1_31"]))
    sweep_D1_SG61.append(np.mean(vals["D1_61"]))
    sweep_D1_SG101.append(np.mean(vals["D1_101"]))
    sweep_A2_BS_T.append(np.mean(vals["A2_BS"]))
    sweep_D1_BS_T.append(np.mean(vals["D1_BS"]))

# Sweep B: Voltage noise sigma_V in [0, 1, 2, 3, 5, 8, 10] mV on HGR_BS (A2 & D1)
sigV_mV_grid = np.array([0.0, 1.0, 2.0, 3.0, 5.0, 8.0, 10.0])
sweep_A2_BS_V, sweep_D1_BS_V = [], []
for sv_mv in sigV_mV_grid:
    sv = sv_mv * 1e-3
    vA, vD = [], []
    for _ in range(30):
        VnA = df_A2["V_bat_V"].values + rng.normal(0.0, sv, len(df_A2))
        vA.append(nrmse_pct(compute_hgr_bs(df_A2["I_A"].values, VnA, df_A2["T_Surf_C"].values, df_A2["SOC"].values), df_A2["HGR_Ref_W"].values))
        VnD = df_D1["V_bat_V"].values + rng.normal(0.0, sv, len(df_D1))
        vD.append(nrmse_pct(compute_hgr_bs(df_D1["I_A"].values, VnD, df_D1["T_Surf_C"].values, df_D1["SOC"].values), df_D1["HGR_Ref_W"].values))
    sweep_A2_BS_V.append(np.mean(vA))
    sweep_D1_BS_V.append(np.mean(vD))

log("\n--- Sweep Summary: HGR_BS vs Voltage Noise sigma_V (mV) ---")
for sv, eA, eD in zip(sigV_mV_grid, sweep_A2_BS_V, sweep_D1_BS_V):
    log(f"  sigma_V = {sv:4.1f} mV : A2 BS NRMSE = {eA:.2f}% | D1 BS NRMSE = {eD:.2f}%")

log("\n--- Sweep Summary: HGR_Cal vs Temperature Noise sigma_T (C) ---")
for st, a61, a101, d31, d61, d101 in zip(sigT_grid, sweep_A2_SG61, sweep_A2_SG101, sweep_D1_SG31, sweep_D1_SG61, sweep_D1_SG101):
    log(f"  sigma_T = {st:5.3f} C : A2(SG61)={a61:5.2f}%, A2(SG101)={a101:5.2f}% | D1(SG31)={d31:5.2f}%, D1(SG61)={d61:5.2f}%, D1(SG101)={d101:5.2f}%")

with open(os.path.join(BF_DIR, "summary_dynamic_noise_BF.txt"), "w", encoding="utf-8") as f:
    f.write("\n".join(lines) + "\n")

# ---------------------------------------------------------------------------
# 4. Generate 4-Panel Publication Figure: Fig_17_Dynamic_Noise_BF.png
# ---------------------------------------------------------------------------
fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.4), dpi=300)

# Panel (a): Dynamic Pulse Profile D1 — Zoomed 2-Cycle Window (1800–2160 s)
ax = axes[0, 0]
w_mask = (df_D1["Time_s"] >= 1800) & (df_D1["Time_s"] <= 2160)
tw = df_D1.loc[w_mask, "Time_s"].values
ax.plot(tw, df_D1.loc[w_mask, "HGR_Ref_W"], "k-", lw=2.4, label=r"$\mathrm{HGR_{Ref}}$ (True Plant)", zorder=5)
ax.plot(tw, df_D1.loc[w_mask, "HGR_BS_W"], color="#1f77b4", lw=1.9, ls="--", label=r"$\mathrm{HGR_{BS}}$ (0.56% NRMSE)", zorder=6)
ax.plot(tw, df_D1.loc[w_mask, "HGR_Cal_W"], color="#d62728", lw=2.0, ls="-.", label=r"$\mathrm{HGR_{Cal}}$ (15.59% — Radial Attenuation)", zorder=4)
ax.plot(tw, df_D1.loc[w_mask, "HGR_ECM_W"], color="#9467bd", lw=1.7, ls=":", label=r"$\mathrm{HGR_{ECM}}$ (33.05% Total / 17.72% Joule)", zorder=3)
ax.set_xlim(1800, 2160)
ax.set_ylim(-0.08, 1.28)
ax.set_xlabel("Time (s)")
ax.set_ylabel("Heat Generation Rate, HGR (W)")
ax.set_title("(a) Dynamic Multi-Step Pulse D1 (0–3.5 A): 2-Cycle Zoom")
ax.grid(True, alpha=0.3)

# Secondary axis showing pulse current waveform faintly
ax2 = ax.twinx()
ax2.fill_between(tw, 0, df_D1.loc[w_mask, "I_A"], color="#cccccc", alpha=0.28, step="post", label="Load Current $I(t)$")
ax2.set_ylabel("Current, $I$ (A)", color="#555555", fontsize=9.0)
ax2.set_ylim(0, 5.2)
ax2.tick_params(axis="y", labelcolor="#555555", labelsize=8.3)
ax.legend(loc="upper right", frameon=True, framealpha=0.95, fontsize=7.6)

# Panel (b): Full Dynamic Trajectory Comparison (D1 & D2 Bar Summary + Thermal Lag)
ax = axes[0, 1]
categories = ["D1: Pulse 0–3.5 A\n(Benchtop-Matched)", "D2: EV Pulse 0–6.0 A\n(High-Rate 2C)"]
x = np.arange(len(categories))
w_bar = 0.19
v_bs = [nrmse_pct(df_D1["HGR_BS_W"], df_D1["HGR_Ref_W"]), nrmse_pct(df_D2["HGR_BS_W"], df_D2["HGR_Ref_W"])]
v_cal = [nrmse_pct(df_D1["HGR_Cal_W"], df_D1["HGR_Ref_W"]), nrmse_pct(df_D2["HGR_Cal_W"], df_D2["HGR_Ref_W"])]
v_ecmi = [nrmse_pct(df_D1["HGR_ECM_W"], df_D1["Qirr_Ref_W"]), nrmse_pct(df_D2["HGR_ECM_W"], df_D2["Qirr_Ref_W"])]
v_ecmt = [nrmse_pct(df_D1["HGR_ECM_W"], df_D1["HGR_Ref_W"]), nrmse_pct(df_D2["HGR_ECM_W"], df_D2["HGR_Ref_W"])]

b1 = ax.bar(x - 1.5*w_bar, v_bs, w_bar, color="#1f77b4", label=r"$\mathrm{HGR_{BS}}$ (Surface-Driven)")
b2 = ax.bar(x - 0.5*w_bar, v_cal, w_bar, color="#d62728", label=r"$\mathrm{HGR_{Cal}}$ (Noise-Free)")
b3 = ax.bar(x + 0.5*w_bar, v_ecmi, w_bar, color="#b589d6", label=r"$\mathrm{HGR_{ECM}}$ vs. $\dot{Q}_{\mathrm{irr}}$")
b4 = ax.bar(x + 1.5*w_bar, v_ecmt, w_bar, color="#6c3483", label=r"$\mathrm{HGR_{ECM}}$ vs. $\dot{Q}_{\mathrm{Ref}}$")
ax.axhline(5.0, color="#1e8449", ls="--", lw=1.6, label="BMS Compliance Limit (5%)")
for bars in [b1, b2, b3, b4]:
    for bar in bars:
        h = bar.get_height()
        ax.text(bar.get_x() + bar.get_width()/2, h + 1.0, f"{h:.1f}%", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
ax.set_xticks(x)
ax.set_xticklabels(categories, fontsize=9.0)
ax.set_ylim(0, 62)
ax.set_ylabel("NRMSE (%)")
ax.set_title("(b) Noise-Free Dynamic Pulse Compliance Comparison")
ax.legend(loc="upper left", frameon=True, framealpha=0.95, fontsize=7.6)
ax.grid(True, axis="y", alpha=0.3)

# Panel (c): Temperature Noise Sweep — Calorimetric Noise-Bandwidth Deadlock
ax = axes[1, 0]
ax.plot(sigT_grid, sweep_A2_SG61, "o-", color="#e67e22", lw=1.8, ms=4.5, label=r"A2 (1C CC): $\mathrm{HGR_{Cal}}$ SG-61 s")
ax.plot(sigT_grid, sweep_A2_SG101, "s-", color="#2ca02c", lw=1.9, ms=4.5, label=r"A2 (1C CC): $\mathrm{HGR_{Cal}}$ SG-101 s")
ax.plot(sigT_grid, sweep_D1_SG31, "^--", color="#d62728", lw=1.8, ms=4.8, label=r"D1 (Pulse): $\mathrm{HGR_{Cal}}$ SG-31 s")
ax.plot(sigT_grid, sweep_D1_SG61, "v--", color="#922b21", lw=1.8, ms=4.8, label=r"D1 (Pulse): $\mathrm{HGR_{Cal}}$ SG-61 s")
ax.plot(sigT_grid, sweep_A2_BS_T, "d-", color="#1f77b4", lw=2.0, ms=4.5, label=r"A2 & D1: $\mathrm{HGR_{BS}}$ ($\sigma_T$-Invariant)")
ax.axvline(SIG_T_BENCH, color="#555555", ls=":", lw=1.4)
ax.text(SIG_T_BENCH + 0.004, 74.5, "Measured NTC\n" + r"$\sigma_T = 0.066^\circ\mathrm{C}$", fontsize=7.7, color="#333333", fontweight="bold")
ax.axhline(5.0, color="#1e8449", ls="--", lw=1.4)
ax.set_xlim(0, 0.205)
ax.set_ylim(0, 82)
ax.set_xlabel(r"Thermistor Noise Std. Dev., $\sigma_T$ ($^\circ$C)")
ax.set_ylabel("NRMSE (%)")
ax.set_title("(c) Thermistor Noise Sensitivity & Calorimetric Deadlock")
ax.legend(loc="center right", bbox_to_anchor=(0.99, 0.40), frameon=True, framealpha=0.95, fontsize=7.4)
ax.grid(True, alpha=0.3)

# Panel (d): Voltage Noise Sweep on HGR_BS + Combined Benchtop Noise Bar Inset
ax = axes[1, 1]
ax.plot(sigV_mV_grid, sweep_A2_BS_V, "o-", color="#1f77b4", lw=2.1, ms=5.0, label=r"$\mathrm{HGR_{BS}}$ on A2 (1C CC, 3.01 A)")
ax.plot(sigV_mV_grid, sweep_D1_BS_V, "s--", color="#0e6251", lw=2.1, ms=5.0, label=r"$\mathrm{HGR_{BS}}$ on D1 (Pulse, 0–3.5 A)")
ax.axhline(5.0, color="#1e8449", ls="--", lw=1.6, label="BMS Compliance Limit (5%)")
ax.axvline(SIG_V_BENCH * 1e3, color="#555555", ls=":", lw=1.4)
ax.text(SIG_V_BENCH * 1e3 + 0.25, 0.75, "Calibrated INA\n" + r"$\sigma_V \approx 3.0\,\mathrm{mV}$", fontsize=7.8, color="#333333", fontweight="bold")

# Annotate exact values at 3 mV and 10 mV
idx_3 = np.where(sigV_mV_grid == 3.0)[0][0]
idx_10 = np.where(sigV_mV_grid == 10.0)[0][0]
ax.annotate(f"A2: {sweep_A2_BS_V[idx_3]:.2f}%\nD1: {sweep_D1_BS_V[idx_3]:.2f}%",
            xy=(3.0, sweep_D1_BS_V[idx_3]), xytext=(3.8, 3.3),
            arrowprops=dict(arrowstyle="->", color="#333333", lw=1.1),
            fontsize=8.0, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#cccccc"))
ax.set_xlim(0, 10.5)
ax.set_ylim(0, 8.2)
ax.set_xlabel(r"Terminal Voltage Noise Std. Dev., $\sigma_V$ (mV)")
ax.set_ylabel(r"$\mathrm{HGR_{BS}}$ NRMSE (%)")
ax.set_title(r"(d) Voltage-Sensing Precision Bound for $\mathrm{HGR_{BS}}$")
ax.legend(loc="upper left", frameon=True, framealpha=0.95, fontsize=7.8)
ax.grid(True, alpha=0.3)

plt.tight_layout()
out1 = os.path.join(BF_DIR, "Fig_17_Dynamic_Noise_BF.png")
plt.savefig(out1, dpi=300, bbox_inches="tight", facecolor="white")
shutil.copy2(out1, "Fig_17_Dynamic_Noise_BF.png")
plt.close()
log("\nSaved Fig_17_Dynamic_Noise_BF.png cleanly!")
