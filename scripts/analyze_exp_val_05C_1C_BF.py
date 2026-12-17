import os
import shutil
import numpy as np
import pandas as pd
from scipy.signal import savgol_filter
from scipy.optimize import curve_fit
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "font.size": 9.5,
    "axes.titlesize": 10.3,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 7.4,
})

BF_DIR = "DATA PENGUJIAN BF"
R_WIRE = 0.140
MCP = 41.85
R_INT = 2.50
A_EFF = 3.80e-3
H_RAD = 5.45


def load_exp(fname):
    df = pd.read_csv(os.path.join(BF_DIR, fname))
    ts = pd.to_datetime(df["iso_timestamp"])
    t_abs = (ts - ts.iloc[0]).dt.total_seconds().values
    I_A = np.abs(df["ina.mA (mA)"].values.astype(float)) / 1000.0
    V_raw = df["ina.V (V)"].values.astype(float)
    V_true = V_raw + I_A * R_WIRE

    ntc0 = df["ntc[0] (°C)"].values.astype(float)  # Mid-body
    ntc1 = df["ntc[1] (°C)"].values.astype(float)  # Positive tab (+)
    ntc2 = df["ntc[2] (°C)"].values.astype(float)  # Negative base (-)
    T_mean = (ntc0 + ntc1 + ntc2) / 3.0
    T_min = np.minimum(np.minimum(ntc0, ntc1), ntc2)
    T_max = np.maximum(np.maximum(ntc0, ntc1), ntc2)
    Ta = df["dht.t1 (°C)"].values.astype(float)
    amg = df["amg.max"].values.astype(float)

    act = np.where(I_A >= 0.4)[0]
    i_on, i_off = act[0], act[-1]
    dis_all = np.arange(i_on, i_off + 1)
    below25 = dis_all[V_true[dis_all] <= 2.50]
    i_cut25 = below25[0] if len(below25) > 0 else i_off
    dis = np.arange(i_on, i_cut25 + 1)

    t_dis = t_abs[dis] - t_abs[i_on]
    dt_arr = np.diff(t_dis, prepend=t_dis[0])
    Q_cum = np.cumsum(I_A[dis] * dt_arr) / 3600.0
    Q_tot = Q_cum[-1]
    dod = Q_cum / Q_tot * 100.0  # 0..100%

    # Cooldown fit (after full cutoff + 10 s settle)
    cd = np.arange(i_off + 11, len(df))
    t_cd = t_abs[cd] - t_abs[cd[0]]
    dT_cd = T_mean[cd] - Ta[cd]
    popt, _ = curve_fit(lambda x, a, tau: a * np.exp(-x / tau), t_cd, dT_cd, p0=[dT_cd[0], 1100.0])
    dT_fit = popt[0] * np.exp(-t_cd / popt[1])
    r2_cd = 1.0 - np.sum((dT_cd - dT_fit) ** 2) / np.sum((dT_cd - dT_cd.mean()) ** 2)
    rmse_cd = np.sqrt(np.mean((dT_cd - dT_fit) ** 2))
    h_tot = 1.0 / ((popt[1] / MCP - R_INT) * A_EFF)
    h_conv = h_tot - H_RAD

    # Benchtop Savitzky-Golay Calorimetry on 3-NTC mean
    dt_med = np.median(np.diff(t_dis))
    Ts_sm = savgol_filter(T_mean[dis], 101, 2)
    dTdt = savgol_filter(T_mean[dis], 101, 2, deriv=1, delta=dt_med)
    UA_surf = h_tot * A_EFF
    q_cal = MCP * dTdt + UA_surf * (Ts_sm - Ta[dis])

    return {
        "t_dis": t_dis, "I": I_A[dis], "V": V_true[dis], "V_raw": V_raw[dis],
        "ntc0": ntc0[dis], "ntc1": ntc1[dis], "ntc2": ntc2[dis],
        "T_mean": T_mean[dis], "T_min": T_min[dis], "T_max": T_max[dis],
        "Ta": Ta[dis], "amg": amg[dis], "dod": dod, "Q_tot": Q_tot,
        "t_cd": t_cd, "dT_cd": dT_cd, "dT_fit": dT_fit,
        "tau": popt[1], "dT0_cd": popt[0], "r2_cd": r2_cd, "rmse_cd": rmse_cd,
        "h_tot": h_tot, "h_conv": h_conv, "q_cal": q_cal,
    }


def load_sim(fname):
    df = pd.read_csv(os.path.join(BF_DIR, fname))
    df = df[df["Time_s"] >= 1].reset_index(drop=True)
    df["DOD_pct"] = (df["SOC"].iloc[0] - df["SOC"]) / df["SOC"].iloc[0] * 100.0
    return df


exp05 = load_exp("exp_05C_raw_2026-12-03.csv")
exp10 = load_exp("exp_1C_raw_2026-12-03.csv")

s05_cal = load_sim("sim_EXP05_BF_h48.csv")
s05_h10 = load_sim("sim_EXP05_BF_h10.csv")
s10_cal = load_sim("sim_EXP10_BF_h56.csv")
s10_h10 = load_sim("sim_EXP10_BF_h10.csv")

lines = []
def log(s=""):
    print(s)
    lines.append(s)

log("=" * 105)
log("QUANTITATIVE MULTI-C-RATE VALIDATION ANALYSIS (0.5C & 1.0C, ZERO DROPOUTS, 3-NTC AXIAL ARRAY)")
log("=" * 105)

for tag, exp, s_cal, s_h10 in [
    ("0.5C (1.545 A)", exp05, s05_cal, s05_h10),
    ("1.0C (3.098 A)", exp10, s10_cal, s10_h10),
]:
    log(f"\n--- {tag} | Measured Q(to 2.5V)={exp['Q_tot']:.3f} Ah (dur={exp['t_dis'][-1]/60:.2f} min) | "
        f"Ta={exp['Ta'].mean():.2f} ± {exp['Ta'].std():.2f} C ---")
    spread = exp["T_max"] - exp["T_min"]
    d_pos = exp["ntc1"] - exp["ntc0"]  # +tab minus mid
    d_neg = exp["ntc2"] - exp["ntc0"]  # -base minus mid
    log(f"  3-NTC Axial Uniformity: mid(ntc0) max={exp['ntc0'].max():.2f} C | +tab(ntc1) max={exp['ntc1'].max():.2f} C ({d_pos.mean():+.2f} C avg) | "
        f"-base(ntc2) max={exp['ntc2'].max():.2f} C ({d_neg.mean():+.2f} C avg)")
    log(f"  Axial Spread (max-min): mean={spread.mean():.2f} C, max={spread.max():.2f} C")
    log(f"  Cooldown Fit          : tau={exp['tau']:.1f} s, R2={exp['r2_cd']:.4f}, RMSE={exp['rmse_cd']:.4f} K => h_conv_cal={exp['h_conv']:.2f} W/m2K")

    # Compare on overlapping Time window [0 .. s.Time_s.max()] AND on Normalized DOD [0 .. 95%]
    for snm, sim in [("Cooldown-Cal h_conv", s_cal), ("Baseline h=10.0", s_h10)]:
        t_max_ov = min(exp["t_dis"][-1], sim["Time_s"].max())
        m_ov = (exp["t_dis"] >= 1.0) & (exp["t_dis"] <= t_max_ov)
        t_ov = exp["t_dis"][m_ov]

        V_sim_t = np.interp(t_ov, sim["Time_s"], sim["V_bat_V"])
        T_sim_t = np.interp(t_ov, sim["Time_s"], sim["T_Surf_C"])
        T_sim_mid = T_sim_t

        # Time-domain metrics (entire Simulink duration 0..t_max_ov)
        v_rmse_t = np.sqrt(np.mean((V_sim_t - exp["V"][m_ov]) ** 2)) * 1e3
        t_mae_t = np.mean(np.abs(T_sim_t - exp["T_mean"][m_ov]))
        t_rmse_t = np.sqrt(np.mean((T_sim_t - exp["T_mean"][m_ov]) ** 2))
        t_rmse_mid = np.sqrt(np.mean((T_sim_t - exp["ntc0"][m_ov]) ** 2))
        dT_avg = np.mean(exp["T_mean"][m_ov] - exp["Ta"][m_ov])
        nrmse_dT_t = t_rmse_t / dT_avg * 100.0

        # Early-to-Mid Time window (first 75% of Simulink duration, before capacity-end knee)
        m_75 = (exp["t_dis"] >= 1.0) & (exp["t_dis"] <= 0.75 * t_max_ov)
        v_rmse_75 = np.sqrt(np.mean((np.interp(exp["t_dis"][m_75], sim["Time_s"], sim["V_bat_V"]) - exp["V"][m_75]) ** 2)) * 1e3
        t_rmse_75 = np.sqrt(np.mean((np.interp(exp["t_dis"][m_75], sim["Time_s"], sim["T_Surf_C"]) - exp["T_mean"][m_75]) ** 2))

        # Normalized DOD metrics [0..95%]
        m_dod = (exp["dod"] >= 0.5) & (exp["dod"] <= 94.5)
        V_sim_d = np.interp(exp["dod"][m_dod], sim["DOD_pct"], sim["V_bat_V"])
        T_sim_d = np.interp(exp["dod"][m_dod], sim["DOD_pct"], sim["T_Surf_C"])
        v_rmse_d = np.sqrt(np.mean((V_sim_d - exp["V"][m_dod]) ** 2)) * 1e3
        t_mae_d = np.mean(np.abs(T_sim_d - exp["T_mean"][m_dod]))
        t_rmse_d = np.sqrt(np.mean((T_sim_d - exp["T_mean"][m_dod]) ** 2))

        # Simulink HGR metrics & comparison to Benchtop HGR_Cal (trimmed 50 samples from ends)
        qref = sim["HGR_Ref_W"].values
        n_bs = np.sqrt(np.mean((sim["HGR_BS_W"] - qref) ** 2)) / qref.mean() * 100.0
        n_cal = np.sqrt(np.mean((sim["HGR_Cal_W"] - qref) ** 2)) / qref.mean() * 100.0
        n_ecm = np.sqrt(np.mean((sim["HGR_ECM_W"] - qref) ** 2)) / qref.mean() * 100.0

        sl = slice(50, -50)
        m_q = m_ov.copy()
        m_q[:50] = False
        m_q[np.where(m_ov)[0][-50:]] = False
        q_exp_m = exp["q_cal"][m_q].mean()
        q_sim_m = np.interp(exp["t_dis"][m_q], sim["Time_s"], sim["HGR_Ref_W"]).mean()
        q_rmse = np.sqrt(np.mean((exp["q_cal"][m_q] - np.interp(exp["t_dis"][m_q], sim["Time_s"], sim["HGR_Ref_W"])) ** 2))

        log(f"  [{snm:19s}] Sim T_surf_max={sim['T_Surf_C'].max():.2f} C | Sim NRMSE: BS={n_bs:.2f}%, Cal={n_cal:.2f}%, ECM={n_ecm:.1f}%")
        log(f"     Time-domain (0..{t_max_ov/60:.1f}m): V_RMSE={v_rmse_t:5.1f} mV (0-75%: {v_rmse_75:4.1f} mV) | "
            f"T_surf(3-NTC) MAE={t_mae_t:.3f} C, RMSE={t_rmse_t:.3f} C (NRMSE_dT={nrmse_dT_t:.2f}%, 0-75% RMSE={t_rmse_75:.3f} C, ntc0 RMSE={t_rmse_mid:.3f} C)")
        log(f"     DOD-domain  (0..94.5%): V_RMSE={v_rmse_d:5.1f} mV | T_surf(3-NTC) MAE={t_mae_d:.3f} C, RMSE={t_rmse_d:.3f} C")
        log(f"     Benchtop HGR_Cal vs Sim HGR_Ref: Exp mean={q_exp_m:.4f} W vs Sim mean={q_sim_m:.4f} W (ratio={q_exp_m/q_sim_m:.3f}, RMSE={q_rmse:.4f} W)")

# Check Rayleigh scaling & quadratic HGR scaling across 0.5C -> 1.0C
log("\n" + "=" * 105)
log("PHYSICAL SCALING CHECKS (0.5C -> 1.0C)")
log("=" * 105)
i_ratio = exp10["I"].mean() / exp05["I"].mean()
q_exp_05 = exp05["q_cal"][50:-50].mean()
q_exp_10 = exp10["q_cal"][50:-50].mean()
q_sim_05 = s05_cal["HGR_Ref_W"].mean()
q_sim_10 = s10_cal["HGR_Ref_W"].mean()
dT_05 = exp05["T_mean"].max() - exp05["Ta"].mean()
dT_10 = exp10["T_mean"].max() - exp10["Ta"].mean()
log(f"  Current ratio (1C / 0.5C)             : {i_ratio:.3f}x  (I^2 ratio = {i_ratio**2:.3f}x)")
log(f"  Measured HGR_Cal mean (0.5C -> 1.0C)  : {q_exp_05:.4f} W -> {q_exp_10:.4f} W  (ratio = {q_exp_10/q_exp_05:.2f}x)")
log(f"  Simulink HGR_Ref mean (0.5C -> 1.0C)  : {q_sim_05:.4f} W -> {q_sim_10:.4f} W  (ratio = {q_sim_10/q_sim_05:.2f}x)")
log(f"  Peak surface dT_max (0.5C -> 1.0C)    : {dT_05:.2f} K -> {dT_10:.2f} K  (ratio = {dT_10/dT_05:.2f}x)")
log(f"  Free-convection Rayleigh check        : h_conv(0.5C)={exp05['h_conv']:.2f} -> h_conv(1.0C)={exp10['h_conv']:.2f} W/m2K "
    f"(ratio={exp10['h_conv']/exp05['h_conv']:.3f} vs (dT0_1C/dT0_05C)^0.25={(exp10['dT0_cd']/exp05['dT0_cd'])**0.25:.3f})")

with open(os.path.join(BF_DIR, "summary_exp_validation_BF.txt"), "w", encoding="utf-8") as f:
    f.write("\n".join(lines) + "\n")

# ===========================================================================
# GENERATE NEW MULTI-C-RATE PUBLICATION FIGURE: Fig_16_Exp_Validation_BF.png
# ===========================================================================
fig, axes = plt.subplots(2, 2, figsize=(13.0, 8.6), dpi=300)

# --- Panel (a): Multi-C-Rate Terminal Voltage vs. Normalized DOD (%) ---
ax = axes[0, 0]
m05_d = (exp05["dod"] >= 0.5) & (exp05["dod"] <= 94.5)
m10_d = (exp10["dod"] >= 0.5) & (exp10["dod"] <= 94.5)
v05_rmse_d = np.sqrt(np.mean((np.interp(exp05["dod"][m05_d], s05_cal["DOD_pct"], s05_cal["V_bat_V"]) - exp05["V"][m05_d]) ** 2)) * 1e3
v10_rmse_d = np.sqrt(np.mean((np.interp(exp10["dod"][m10_d], s10_cal["DOD_pct"], s10_cal["V_bat_V"]) - exp10["V"][m10_d]) ** 2)) * 1e3

ax.plot(exp05["dod"], exp05["V"], color="#1f77b4", lw=2.3, label="Measured NCR18650B 0.5C (1.54 A)")
ax.plot(s05_cal["DOD_pct"], s05_cal["V_bat_V"], color="#1f77b4", lw=1.8, ls="--",
        label=f"Simulink NCR18650BF 0.5C (RMSE={v05_rmse_d:.1f} mV)")
ax.plot(exp10["dod"], exp10["V"], color="#d62728", lw=2.3, label="Measured NCR18650B 1.0C (3.10 A)")
ax.plot(s10_cal["DOD_pct"], s10_cal["V_bat_V"], color="#d62728", lw=1.8, ls="--",
        label=f"Simulink NCR18650BF 1.0C (RMSE={v10_rmse_d:.1f} mV)")
ax.set_xlim(0, 100)
ax.set_ylim(2.45, 4.22)
ax.set_xlabel("Normalized Depth of Discharge, DOD (%)")
ax.set_ylabel("Terminal Voltage, $V_{\\mathrm{terminal}}$ (V)")
ax.set_title("(a) Multi-C-Rate Terminal Voltage Cross-Validation (0 Dropouts)")
ax.legend(loc="lower left", frameon=True, framealpha=0.95)
ax.grid(True, alpha=0.3)

# --- Panel (b): Multi-C-Rate Surface Temperature & 3-NTC Axial Uniformity ---
ax = axes[0, 1]
# 1.0C curves
m10_ov = (exp10["t_dis"] >= 1.0) & (exp10["t_dis"] <= s10_cal["Time_s"].max())
t10_rmse_cal = np.sqrt(np.mean((np.interp(exp10["t_dis"][m10_ov], s10_cal["Time_s"], s10_cal["T_Surf_C"]) - exp10["T_mean"][m10_ov]) ** 2))
t10_rmse_10  = np.sqrt(np.mean((np.interp(exp10["t_dis"][m10_ov], s10_h10["Time_s"], s10_h10["T_Surf_C"]) - exp10["T_mean"][m10_ov]) ** 2))
# 0.5C curves
m05_ov = (exp05["t_dis"] >= 1.0) & (exp05["t_dis"] <= s05_cal["Time_s"].max())
t05_rmse_cal = np.sqrt(np.mean((np.interp(exp05["t_dis"][m05_ov], s05_cal["Time_s"], s05_cal["T_Surf_C"]) - exp05["T_mean"][m05_ov]) ** 2))
t05_rmse_10  = np.sqrt(np.mean((np.interp(exp05["t_dis"][m05_ov], s05_h10["Time_s"], s05_h10["T_Surf_C"]) - exp05["T_mean"][m05_ov]) ** 2))

ax.fill_between(exp10["t_dis"]/60, exp10["T_min"], exp10["T_max"], color="#d62728", alpha=0.22, label="1.0C 3-NTC Axial Band (+/mid/−, $\\Delta T_{\\mathrm{ax}} \\leq 1.08^\\circ$C)")
ax.plot(exp10["t_dis"]/60, exp10["T_mean"], color="#8b0000", lw=2.2, label="Measured 1.0C 3-NTC Mean")
ax.plot(s10_cal["Time_s"]/60, s10_cal["T_Surf_C"], color="#d62728", lw=1.9, ls="--",
        label=f"Simulink 1.0C ($h_{{cal}}=5.58$, RMSE={t10_rmse_cal:.2f}°C)")
ax.plot(s10_h10["Time_s"]/60, s10_h10["T_Surf_C"], color="#e67e22", lw=1.5, ls=":",
        label=f"Simulink 1.0C ($h=10.0$, RMSE={t10_rmse_10:.2f}°C)")

ax.fill_between(exp05["t_dis"]/60, exp05["T_min"], exp05["T_max"], color="#1f77b4", alpha=0.22, label="0.5C 3-NTC Axial Band (+/mid/−, $\\Delta T_{\\mathrm{ax}} \\leq 0.58^\\circ$C)")
ax.plot(exp05["t_dis"]/60, exp05["T_mean"], color="#0b3c5d", lw=2.2, label="Measured 0.5C 3-NTC Mean")
ax.plot(s05_cal["Time_s"]/60, s05_cal["T_Surf_C"], color="#1f77b4", lw=1.9, ls="--",
        label=f"Simulink 0.5C ($h_{{cal}}=4.79$, RMSE={t05_rmse_cal:.2f}°C)")
ax.plot(s05_h10["Time_s"]/60, s05_h10["T_Surf_C"], color="#2ca02c", lw=1.5, ls=":",
        label=f"Simulink 0.5C ($h=10.0$, RMSE={t05_rmse_10:.2f}°C)")

ax.set_xlim(0, 134)
ax.set_ylim(25.5, 43.2)
ax.set_xlabel("Discharge Time (min)")
ax.set_ylabel("Surface Temperature, $T_{\\mathrm{surf}}$ (°C)")
ax.set_title("(b) Surface Temperature & 3-NTC Axial Uniformity Validation")
ax.legend(loc="upper right", frameon=True, framealpha=0.95, fontsize=6.8)
ax.grid(True, alpha=0.3)

# --- Panel (c): Dual-Run Independent Chamber Cooldown Calibration ---
ax = axes[1, 0]
ax.plot(exp10["t_cd"]/60, exp10["dT_cd"], ".", color="#d62728", ms=2.6, alpha=0.55, label="Measured 1.0C Cooldown ($I=0$ A)")
ax.plot(exp10["t_cd"]/60, exp10["dT_fit"], "-", color="#8b0000", lw=2.1,
        label=f"1.0C Fit: $\\tau={exp10['tau']:.1f}$ s, $R^2={exp10['r2_cd']:.4f}$ ($h_{{cal}}={exp10['h_conv']:.2f}$)")
ax.plot(exp05["t_cd"]/60, exp05["dT_cd"], ".", color="#1f77b4", ms=2.6, alpha=0.55, label="Measured 0.5C Cooldown ($I=0$ A)")
ax.plot(exp05["t_cd"]/60, exp05["dT_fit"], "-", color="#0b3c5d", lw=2.1,
        label=f"0.5C Fit: $\\tau={exp05['tau']:.1f}$ s, $R^2={exp05['r2_cd']:.4f}$ ($h_{{cal}}={exp05['h_conv']:.2f}$)")
ax.set_xlim(0, 11.6)
ax.set_ylim(4.5, 16.5)
ax.set_xlabel("Post-Cutoff Relaxation Time (min)")
ax.set_ylabel("Surface Temp. Excess, $\\Delta T = T_{\\mathrm{surf}} - T_{\\mathrm{amb}}$ (K)")
ax.set_title("(c) Independent Dual-Run Chamber Cooldown Calibration")
ax.legend(loc="upper right", frameon=True, framealpha=0.95, fontsize=7.3)
ax.grid(True, alpha=0.3)

# --- Panel (d): Multi-C-Rate HGR Comparison (Normalized DOD %) ---
ax = axes[1, 1]
sl10 = slice(50, -50)
sl05 = slice(50, -50)
ax.plot(s10_cal["DOD_pct"], s10_cal["HGR_Ref_W"], color="#8b0000", lw=2.2, label="Simulink NCR18650BF 1.0C $\\mathrm{HGR_{Ref}}$")
ax.plot(s10_cal["DOD_pct"], s10_cal["HGR_ECM_W"], color="#9467bd", lw=1.5, ls=":", label="Simulink NCR18650BF 1.0C $\\mathrm{HGR_{ECM}}$")
ax.plot(exp10["dod"][sl10], exp10["q_cal"][sl10], color="#d62728", lw=1.7, ls="--", alpha=0.92,
        label=f"Exp Benchtop 1.0C $\\mathrm{{HGR}}_{{\\mathrm{{Cal}}}}$ (mean {q_exp_10:.2f} W)")

ax.plot(s05_cal["DOD_pct"], s05_cal["HGR_Ref_W"], color="#0b3c5d", lw=2.2, label="Simulink NCR18650BF 0.5C $\\mathrm{HGR_{Ref}}$")
ax.plot(s05_cal["DOD_pct"], s05_cal["HGR_ECM_W"], color="#2ca02c", lw=1.5, ls=":", label="Simulink NCR18650BF 0.5C $\\mathrm{HGR_{ECM}}$")
ax.plot(exp05["dod"][sl05], exp05["q_cal"][sl05], color="#1f77b4", lw=1.7, ls="--", alpha=0.92,
        label=f"Exp Benchtop 0.5C $\\mathrm{{HGR}}_{{\\mathrm{{Cal}}}}$ (mean {q_exp_05:.2f} W)")

ax.set_xlim(0, 96)
ax.set_ylim(0.0, 1.25)
ax.set_xlabel("Normalized Depth of Discharge, DOD (%)")
ax.set_ylabel("Heat Generation Rate, HGR (W)")
ax.set_title("(d) Multi-C-Rate HGR Scaling: Simulink vs. Benchtop Calorimetry")
ax.legend(loc="upper left", frameon=True, framealpha=0.95, fontsize=7.0)
ax.grid(True, alpha=0.3)

plt.tight_layout()
out1 = os.path.join(BF_DIR, "Fig_16_Exp_Validation_BF.png")
plt.savefig(out1, dpi=300, bbox_inches="tight", facecolor="white")
shutil.copy2(out1, "Fig_16_Exp_Validation_BF.png")
plt.close()
log("\nUpdated Fig_16_Exp_Validation_BF.png cleanly!")
