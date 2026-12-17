import os
import numpy as np
import pandas as pd
import scipy.io as sio
from scipy.signal import savgol_filter
from scipy.optimize import curve_fit
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "font.size": 9.8,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.8,
    "xtick.labelsize": 8.8,
    "ytick.labelsize": 8.8,
    "legend.fontsize": 8.2,
})

bf_dir = r"DATA PENGUJIAN BF"
mat = sio.loadmat(os.path.join(bf_dir, "lookup_tables_BF.mat"))
soc_bp = np.squeeze(mat["soc_bp"])
T_bp_C = np.squeeze(mat["T_bp_C"])
U25 = np.squeeze(mat["U25"])
U2D = np.squeeze(mat["U2D"])
R0_mat = np.squeeze(mat["R0_mat"])
dudt_soc = np.squeeze(mat["dudt_soc"])
dudt_val = np.squeeze(mat["dudt_val"])
req_soc = np.squeeze(mat["req_soc"])
req_val = np.squeeze(mat["req_val"])

# Load all 11 Simulink BF CSVs
files = {
    "A1": "sim_A1_05C_25C_BF.csv",
    "A2": "sim_A2_1C_25C_BF.csv",
    "A3": "sim_A3_2C_25C_BF.csv",
    "B1": "sim_B1_1C_10C_BF.csv",
    "B2": "sim_B2_1C_40C_BF.csv",
    "B3": "sim_B3_1C_60C_BF.csv",
    "E1": "sim_E1_1C_10C_eq_BF.csv",
    "E2": "sim_E2_1C_40C_eq_BF.csv",
    "E3": "sim_E3_1C_60C_eq_BF.csv",
    "EXP10": "sim_EXP_BF_h10.csv",
    "EXP74": "sim_EXP_BF_h74.csv",
}
dfs = {}
for k, fn in files.items():
    df = pd.read_csv(os.path.join(bf_dir, fn))
    dfs[k] = df[df["Time_s"] >= 1].reset_index(drop=True)

# Print exact detailed metrics for LaTeX tables
print("=== EXACT SIMULINK R2024b NCR18650BF METRICS (t >= 1s) ===")
for sc in ["A1", "A2", "A3", "B1", "B2", "B3", "E1", "E2", "E3"]:
    d = dfs[sc]
    qref = d["HGR_Ref_W"].values
    qirr = d["Qirr_Ref_W"].values
    qrev = d["Qrev_Ref_W"].values
    mref, mirr, mrev = qref.mean(), qirr.mean(), qrev.mean()

    u25_i = np.interp(d["SOC"].values, soc_bp, U25)
    dudt_i = np.interp(d["SOC"].values, dudt_soc, dudt_val)
    uh_i = u25_i - 298.15 * dudt_i
    qbs_uh = d["I_A"].values * (uh_i - d["V_bat_V"].values)
    # ECM + room-temp rev compensation
    qecm_rev = d["HGR_ECM_W"].values - d["I_A"].values * 298.15 * dudt_i

    def rm(est, ref):
        r = np.sqrt(np.mean((est - ref)**2))
        return r, r / ref.mean() * 100.0

    r_b, n_b = rm(d["HGR_B_W"].values, qref)
    r_bs, n_bs = rm(d["HGR_BS_W"].values, qref)
    r_uh, n_uh = rm(qbs_uh, qref)
    r_cal, n_cal = rm(d["HGR_Cal_W"].values, qref)
    r_eir, n_eir = rm(d["HGR_ECM_W"].values, qirr)
    r_eto, n_eto = rm(d["HGR_ECM_W"].values, qref)
    r_erev, n_erev = rm(qecm_rev, qref)

    dT = d["T_Cell_C"].values - d["T_Surf_C"].values
    dur = d["Time_s"].iloc[-1]
    print(f"{sc}: dur={dur:.0f}s | Qref={mref:.4f} (Qirr={mirr:.4f}, Qrev={mrev:.4f}) | TcMax={d['T_Cell_C'].max():.2f} TsMax={d['T_Surf_C'].max():.2f} dT=[{dT.min():.2f}, {dT.max():.2f}] mean={dT.mean():.3f}")
    print(f"    BS_CSV={r_bs:.4f} ({n_bs:.2f}%) | BS_UH={r_uh:.4f} ({n_uh:.2f}%) | Cal={r_cal:.4f} ({n_cal:.2f}%) | ECM_irr={r_eir:.4f} ({n_eir:.2f}%) | ECM_tot={r_eto:.4f} ({n_eto:.2f}%) | ECM+Rev={r_erev:.4f} ({n_erev:.2f}%)")

# ==============================================================================
# FIG 01 BF: OCV isotherms + U_H, Serik dU/dT, R0(SOC, T) for NCR18650BF
# ==============================================================================
fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0), dpi=300)

ax = axes[0]
idx25 = int(np.argmin(np.abs(T_bp_C - 25)))
idx60 = int(np.argmin(np.abs(T_bp_C - 60)))
dudt_101 = np.interp(soc_bp, dudt_soc, dudt_val)
U_H_101 = U25 - 298.15 * dudt_101
ax.plot(soc_bp*100, U2D[:, idx25], "b-", lw=2.0, label="$U(\\mathrm{SOC}, 25^\\circ\\mathrm{C})$")
ax.plot(soc_bp*100, U2D[:, idx60], "r--", lw=1.7, label="$U(\\mathrm{SOC}, 60^\\circ\\mathrm{C})$")
ax.plot(soc_bp*100, U_H_101, "k-.", lw=1.8, label="$U_H(\\mathrm{SOC}) = U - T\\,dU/dT$")
ax.set_xlabel("State of Charge, SOC (%)")
ax.set_ylabel("Potential (V)")
ax.set_title("(a) OCV Isotherms & Enthalpy Potential")
ax.set_xlim(0, 100)
ax.legend(loc="lower right", frameon=True)
ax.grid(True, alpha=0.3)

ax = axes[1]
ax.plot(soc_bp*100, dudt_101*1e3, "b-", lw=2.0, label="Serik et al. (2024) $dU/dT$")
ax.scatter(dudt_soc*100, dudt_val*1e3, color="#1f77b4", s=26, zorder=5)
ax.axhline(0, color="k", lw=1.0, ls="--")
ax.fill_between(soc_bp*100, 0, dudt_101*1e3, where=(dudt_101 >= 0), color="#2ca02c", alpha=0.16, label="Endothermic discharge ($\\dot{Q}_{rev}<0$)")
ax.fill_between(soc_bp*100, 0, dudt_101*1e3, where=(dudt_101 < 0), color="#d62728", alpha=0.18, label="Exothermic discharge ($\\dot{Q}_{rev}>0$)")
ax.set_xlabel("State of Charge, SOC (%)")
ax.set_ylabel("$dU/dT$ (mV K$^{-1}$)")
ax.set_title("(b) Experimental Entropic Coefficient")
ax.set_xlim(0, 100)
ax.set_ylim(-0.09, 0.24)
ax.legend(loc="upper left", frameon=True, fontsize=7.6)
ax.grid(True, alpha=0.3)

ax = axes[2]
cols = {0: "#1f77b4", 25: "#111111", 40: "#ff7f0e", 60: "#d62728"}
for T_c in [0, 25, 40, 60]:
    idx = int(np.argmin(np.abs(T_bp_C - T_c)))
    lw = 2.4 if T_c == 25 else 1.6
    lbl = f"{T_c}°C ($R_{{eq}}$ ref.)" if T_c == 25 else f"{T_c}°C"
    ax.plot(soc_bp*100, R0_mat[:, idx]*1e3, color=cols[T_c], lw=lw, label=lbl)
ax.set_xlabel("State of Charge, SOC (%)")
ax.set_ylabel("Internal Resistance, $R_0$ (m$\\Omega$)")
ax.set_title("(c) NCR18650BF Arrhenius $R_0(\\mathrm{SOC}, T)$")
ax.set_xlim(0, 100)
ax.legend(loc="upper right", frameon=True)
ax.grid(True, alpha=0.3)

plt.tight_layout()
plt.savefig(os.path.join(bf_dir, "Fig_01_BF.png"), dpi=300, bbox_inches="tight")
plt.close()

# ==============================================================================
# FIG 10 BF: Group A HGR Trajectories (A1, A2, A3)
# ==============================================================================
fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1), dpi=300)
for ax, (sc, title) in zip(axes, [("A1", "(a) 0.5C Discharge (1.504 A)"), ("A2", "(b) 1.0C Discharge (3.008 A)"), ("A3", "(c) 2.0C Discharge (6.016 A)")]):
    d = dfs[sc]
    t = d["Time_s"].values
    ax.plot(t, d["HGR_Ref_W"], "k-", lw=2.2, label="$\\mathrm{HGR}_{\\mathrm{Ref}}$ (Total)")
    ax.plot(t, d["Qirr_Ref_W"], color="#7f7f7f", lw=1.4, ls="--", label="$\\dot{Q}_{\\mathrm{irr,Ref}}$ (Joule)")
    ax.plot(t, d["HGR_BS_W"], color="#1f77b4", lw=1.7, ls="--", label="$\\mathrm{HGR}_{\\mathrm{BS}}$")
    ax.plot(t, d["HGR_Cal_W"], color="#d62728", lw=1.6, ls=":", label="$\\mathrm{HGR}_{\\mathrm{Cal}}$")
    ax.plot(t, d["HGR_ECM_W"], color="#9467bd", lw=1.6, ls="-.", label="$\\mathrm{HGR}_{\\mathrm{ECM}}$")
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Heat Generation Rate (W)")
    ax.set_title(title)
    ax.grid(True, alpha=0.3)
    if sc == "A1":
        ax.legend(loc="upper left", frameon=True, fontsize=7.8)
plt.tight_layout()
plt.savefig(os.path.join(bf_dir, "Fig_10_BF.png"), dpi=300, bbox_inches="tight")
plt.close()

# ==============================================================================
# FIG 11 BF: Group A Thermal Gradients (T_cell vs T_surf)
# ==============================================================================
fig, axes = plt.subplots(1, 3, figsize=(13.5, 3.9), dpi=300)
for ax, (sc, title) in zip(axes, [("A1", "(a) 0.5C ($25^\\circ$C)"), ("A2", "(b) 1.0C ($25^\\circ$C)"), ("A3", "(c) 2.0C ($25^\\circ$C)")]):
    d = dfs[sc]
    t = d["Time_s"].values
    dT = d["T_Cell_C"] - d["T_Surf_C"]
    ax.plot(t, d["T_Cell_C"], "r-", lw=2.0, label="$T_{\\mathrm{cell}}$ (Core)")
    ax.plot(t, d["T_Surf_C"], "b--", lw=1.8, label="$T_{\\mathrm{surf}}$ (Surface)")
    ax.fill_between(t, d["T_Surf_C"], d["T_Cell_C"], color="#ff9896", alpha=0.35, label=f"$\\Delta T_{{max}}={dT.max():.2f}$ K")
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Temperature (°C)")
    ax.set_title(title)
    ax.legend(loc="upper left", frameon=True, fontsize=8.0)
    ax.grid(True, alpha=0.3)
plt.tight_layout()
plt.savefig(os.path.join(bf_dir, "Fig_11_BF.png"), dpi=300, bbox_inches="tight")
plt.close()

# ==============================================================================
# FIG 12 BF: Zoomed Late-Discharge Phase at 1C (2600 - 3000 s)
# ==============================================================================
fig, ax = plt.subplots(figsize=(7.2, 4.4), dpi=300)
d = dfs["A2"]
sub = d[(d["Time_s"] >= 2600) & (d["Time_s"] <= 3000)]
ax.plot(sub["Time_s"], sub["HGR_B_W"], "k-", lw=2.5, label="$\\mathrm{HGR}_{\\mathrm{B}}$ (Core-Ref. Baseline)")
ax.plot(sub["Time_s"], sub["HGR_BS_W"], color="#1f77b4", lw=2.0, ls="--", label="$\\mathrm{HGR}_{\\mathrm{BS}}$ (Surface-Driven)")
ax.plot(sub["Time_s"], sub["HGR_Cal_W"], color="#d62728", lw=1.9, ls=":", label="$\\mathrm{HGR}_{\\mathrm{Cal}}$ (Calorimetric)")
ax.plot(sub["Time_s"], sub["HGR_ECM_W"], color="#9467bd", lw=1.8, ls="-.", label="$\\mathrm{HGR}_{\\mathrm{ECM}}$ (Static $25^\\circ$C ECM)")
ax.set_xlabel("Discharge Time (s)")
ax.set_ylabel("Heat Generation Rate (W)")
ax.set_title("Late-Discharge Zoomed Tracking at 1C, $25^\\circ$C (Panasonic NCR18650BF)")
ax.legend(loc="lower right", frameon=True, framealpha=0.95)
ax.grid(True, alpha=0.3)
plt.tight_layout()
plt.savefig(os.path.join(bf_dir, "Fig_12_BF.png"), dpi=300, bbox_inches="tight")
plt.close()

# ==============================================================================
# FIG 13 BF: Group B HGR Trajectories (B1, A2, B2, B3)
# ==============================================================================
fig, axes = plt.subplots(2, 2, figsize=(12.2, 7.2), dpi=300)
for ax, (sc, title) in zip(axes.ravel(), [
    ("B1", "(a) $10^\\circ$C Ambient (B1, $T_0=25^\\circ$C)"),
    ("A2", "(b) $25^\\circ$C Ambient (A2, $T_0=25^\\circ$C)"),
    ("B2", "(c) $40^\\circ$C Ambient (B2, $T_0=25^\\circ$C)"),
    ("B3", "(d) $60^\\circ$C Ambient (B3, $T_0=25^\\circ$C)"),
]):
    d = dfs[sc]
    t = d["Time_s"].values
    ax.plot(t, d["HGR_Ref_W"], "k-", lw=2.2, label="$\\mathrm{HGR}_{\\mathrm{Ref}}$")
    ax.plot(t, d["Qirr_Ref_W"], color="#7f7f7f", lw=1.3, ls="--", label="$\\dot{Q}_{\\mathrm{irr,Ref}}$")
    ax.plot(t, d["HGR_BS_W"], color="#1f77b4", lw=1.8, ls="--", label="$\\mathrm{HGR}_{\\mathrm{BS}}$")
    ax.plot(t, d["HGR_Cal_W"], color="#d62728", lw=1.7, ls=":", label="$\\mathrm{HGR}_{\\mathrm{Cal}}$")
    ax.plot(t, d["HGR_ECM_W"], color="#9467bd", lw=1.6, ls="-.", label="$\\mathrm{HGR}_{\\mathrm{ECM}}$")
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Heat Generation Rate (W)")
    ax.set_title(title)
    ax.grid(True, alpha=0.3)
    if sc == "B1":
        ax.legend(loc="upper left", ncol=2, frameon=True, fontsize=8.0)
plt.tight_layout()
plt.savefig(os.path.join(bf_dir, "Fig_13_BF.png"), dpi=300, bbox_inches="tight")
plt.close()

# ==============================================================================
# FIG 14 BF: Group B Thermal Gradients & Gradient Inversion (B1, A2, B2, B3)
# ==============================================================================
fig, axes = plt.subplots(2, 2, figsize=(12.2, 6.8), dpi=300)
for ax, (sc, title) in zip(axes.ravel(), [
    ("B1", "(a) $10^\\circ$C Ambient (B1)"),
    ("A2", "(b) $25^\\circ$C Ambient (A2)"),
    ("B2", "(c) $40^\\circ$C Ambient (B2 — Inversion)"),
    ("B3", "(d) $60^\\circ$C Ambient (B3 — Severe Inversion)"),
]):
    d = dfs[sc]
    t = d["Time_s"].values
    dT = d["T_Cell_C"] - d["T_Surf_C"]
    ax.plot(t, d["T_Cell_C"], "r-", lw=2.0, label="$T_{\\mathrm{cell}}$ (Core)")
    ax.plot(t, d["T_Surf_C"], "b--", lw=1.8, label="$T_{\\mathrm{surf}}$ (Surface)")
    ax.fill_between(t, d["T_Surf_C"], d["T_Cell_C"], where=(dT >= 0), color="#ff9896", alpha=0.32, label="$\\Delta T > 0$ (Outward)")
    ax.fill_between(t, d["T_Surf_C"], d["T_Cell_C"], where=(dT < 0), color="#6baed6", alpha=0.45, label=f"$\\Delta T_{{min}}={dT.min():.2f}$ K (Inward)")
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Temperature (°C)")
    ax.set_title(title)
    ax.legend(loc="lower right" if sc in ["B2", "B3"] else "upper left", frameon=True, fontsize=7.8)
    ax.grid(True, alpha=0.3)
plt.tight_layout()
plt.savefig(os.path.join(bf_dir, "Fig_14_BF.png"), dpi=300, bbox_inches="tight")
plt.close()

# ==============================================================================
# FIG 16 BF: Benchtop Experimental Cross-Validation (ESP32 NCR18650B vs Simulink NCR18650BF)
# ==============================================================================
exp = pd.read_csv(r"DATA PENGUJIAN v3\ori esp32_filtered_2026-12-01T07-58-45.csv")
ts = pd.to_datetime(exp["iso_timestamp"])
t_exp = (ts - ts.iloc[176]).dt.total_seconds().values
I_exp = exp["ina.mA (mA)"].values / 1000.0
V_exp = exp["ina.V (V)"].values
Ts_raw = exp["ntc[0] (°C)"].values
Ta_exp = exp["dht.t1 (°C)"].values
T_off = exp.loc[150:175, "ntc[0] (°C)"].mean() - exp.loc[150:175, "dht.t1 (°C)"].mean()
Ts_cor = Ts_raw - T_off

# Cooldown fit
cd = exp.iloc[2050:]
t_cd = t_exp[2050:] - t_exp[2050]
dT_cd = (cd["ntc[0] (°C)"].values - T_off) - cd["dht.t1 (°C)"].values
popt, _ = curve_fit(lambda x, a, tau: a*np.exp(-x/tau), t_cd, dT_cd, p0=[13.0, 950.0])
dT_cd_fit = popt[0] * np.exp(-t_cd / popt[1])
r2_cd = 1 - np.sum((dT_cd - dT_cd_fit)**2) / np.sum((dT_cd - dT_cd.mean())**2)

i1 = np.arange(176, 1641)
i2 = np.arange(1641, 2007)
i3 = np.arange(2007, 2035)
ic = np.concatenate([i1, i2, i3])

sim10 = dfs["EXP10"]
sim74 = dfs["EXP74"]

# Compute exact Simulink vs Exp metrics
V_s10 = np.interp(t_exp, sim10["Time_s"], sim10["V_bat_V"])
T_s10 = np.interp(t_exp, sim10["Time_s"], sim10["T_Surf_C"])
V_s74 = np.interp(t_exp, sim74["Time_s"], sim74["V_bat_V"])
T_s74 = np.interp(t_exp, sim74["Time_s"], sim74["T_Surf_C"])

print("\n=== EXACT SIMULINK R2024b NCR18650BF vs ESP32 EXPERIMENTAL NCR18650B ===")
for nm, Vs, Ts in [("Simulink EXP_BF_h10 (h=10.0)", V_s10, T_s10), ("Simulink EXP_BF_h74 (h=7.40)", V_s74, T_s74)]:
    print(f"  {nm}:")
    for sn, idx in [("Seg 1 (0..1482s)", i1), ("Seg 2 (2753..3121s)", i2), ("All intact (Seg 1+2+3)", ic)]:
        vr = np.sqrt(np.mean((Vs[idx] - V_exp[idx])**2))*1000
        tr_raw = np.sqrt(np.mean((Ts[idx] - Ts_raw[idx])**2))
        tm_raw = np.mean(np.abs(Ts[idx] - Ts_raw[idx]))
        tr_cor = np.sqrt(np.mean((Ts[idx] - Ts_cor[idx])**2))
        print(f"    {sn:24s}: V_RMSE={vr:5.1f} mV | T_raw RMSE={tr_raw:.3f} C (MAE={tm_raw:.3f} C, {tr_raw/Ts_raw[idx].mean()*100:.2f}%) | T_cor RMSE={tr_cor:.3f} C")

fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.2), dpi=300)

# (a) Terminal Voltage
ax = axes[0, 0]
ax.plot(t_exp[i1]/60, V_exp[i1], "k-", lw=2.3, label="Measured NCR18650B (3.09 A)")
ax.plot(t_exp[i2]/60, V_exp[i2], "k-", lw=2.3)
ax.plot(t_exp[i3]/60, V_exp[i3], "k-", lw=2.3)
ax.plot(sim74["Time_s"]/60, sim74["V_bat_V"], color="#1f77b4", lw=2.0, ls="--",
        label=f"Simulink NCR18650BF (Seg 1 RMSE={np.sqrt(np.mean((V_s74[i1]-V_exp[i1])**2))*1e3:.1f} mV)")
ax.axvspan(t_exp[i1[-1]]/60, t_exp[i2[0]]/60, color="#cccccc", alpha=0.35)
ax.axvspan(t_exp[i2[-1]]/60, t_exp[i3[0]]/60, color="#cccccc", alpha=0.35)
ax.text(35.0, 3.60, "Telemetry\nDropout 1\n(21.2 min)", ha="center", va="center", fontsize=8.0, color="#444444", style="italic",
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#bbbbbb"))
ax.set_xlim(0, 58)
ax.set_ylim(2.35, 4.08)
ax.set_xlabel("Discharge Time (min)")
ax.set_ylabel("Terminal Voltage, $V$ (V)")
ax.set_title("(a) Terminal Voltage Cross-Validation")
ax.legend(loc="lower left", frameon=True, framealpha=0.95)
ax.grid(True, alpha=0.3)

# (b) Surface Temperature
ax = axes[0, 1]
ax.plot(t_exp[i1]/60, Ts_raw[i1], "k-", lw=2.3, zorder=6, label="Measured NTC $T_{\\mathrm{surf}}$ (NCR18650B)")
ax.plot(t_exp[i2]/60, Ts_raw[i2], "k-", lw=2.3, zorder=6)
ax.plot(t_exp[i3]/60, Ts_raw[i3], "k-", lw=2.3, zorder=6)
ax.plot(t_exp[i1]/60, exp["amg.max"].values[i1], color="#7f7f7f", lw=1.2, ls=":", label="IR Camera `AMG8833` max ($r=0.9982$)")
ax.plot(t_exp[i2]/60, exp["amg.max"].values[i2], color="#7f7f7f", lw=1.2, ls=":")
ax.plot(sim74["Time_s"]/60, sim74["T_Surf_C"], color="#d62728", lw=2.1, ls="--",
        label=f"Simulink BF ($h_{{cal}}=7.4$ W/m$^2$K, RMSE={np.sqrt(np.mean((T_s74[ic]-Ts_raw[ic])**2)):.2f}°C)")
ax.plot(sim10["Time_s"]/60, sim10["T_Surf_C"], color="#2ca02c", lw=1.8, ls="-.",
        label=f"Simulink BF ($h=10.0$ W/m$^2$K, RMSE={np.sqrt(np.mean((T_s10[ic]-Ts_raw[ic])**2)):.2f}°C)")
ax.axvspan(t_exp[i1[-1]]/60, t_exp[i2[0]]/60, color="#cccccc", alpha=0.35)
ax.axvspan(t_exp[i2[-1]]/60, t_exp[i3[0]]/60, color="#cccccc", alpha=0.35)
ax.set_xlim(0, 58)
ax.set_ylim(25.0, 42.5)
ax.set_xlabel("Discharge Time (min)")
ax.set_ylabel("Surface Temperature, $T_{\\mathrm{surf}}$ (°C)")
ax.set_title("(b) Direct Surface Temperature Validation")
ax.legend(loc="upper left", frameon=True, framealpha=0.95, fontsize=7.8)
ax.grid(True, alpha=0.3)

# (c) Post-Discharge Natural Cooldown Calibration
ax = axes[1, 0]
ax.plot(t_cd/60, dT_cd, "k.", ms=3.0, alpha=0.75, label="Measured Cooldown $\\Delta T(t)$ ($I=0$ A)")
ax.plot(t_cd/60, dT_cd_fit, "r-", lw=2.2,
        label=f"Exponential Fit: $\\tau={popt[1]:.1f}$ s, $R^2={r2_cd:.4f}$\n($h_{{conv,cal}}=7.40$ W m$^{{-2}}$K$^{{-1}}$)")
ax.set_xlabel("Post-Cutoff Relaxation Time (min)")
ax.set_ylabel("Surface Temp. Excess, $\\Delta T$ (K)")
ax.set_title("(c) Independent Chamber Thermal Time-Constant Calibration")
ax.legend(loc="upper right", frameon=True, framealpha=0.95)
ax.grid(True, alpha=0.3)

# (d) Simulink BF HGR Estimators vs Exp Calorimetric HGR (h_cal = 7.40)
ax = axes[1, 1]
mc_p_bf = 41.85
UA_surf_bf = (7.40 + 5.43) * 3.80e-3
def exp_cal(idx, trim):
    t = t_exp[idx]
    dt_m = np.median(np.diff(t))
    Ts = Ts_cor[idx]
    Ta = Ta_exp[idx]
    win = min(101, len(t) if len(t) % 2 == 1 else len(t) - 1)
    Ts_sm = savgol_filter(Ts, win, 2)
    dTdt = savgol_filter(Ts, win, 2, deriv=1, delta=dt_m)
    sl = slice(trim, -trim)
    return t[sl]/60.0, (mc_p_bf * dTdt + UA_surf_bf * (Ts_sm - Ta))[sl]

t_c1, q_c1 = exp_cal(i1, 50)
t_c2, q_c2 = exp_cal(i2, 20)
ax.plot(sim74["Time_s"]/60, sim74["HGR_Ref_W"], "k-", lw=2.1, label="Simulink BF $\\mathrm{HGR}_{\\mathrm{Ref}}$")
ax.plot(sim74["Time_s"]/60, sim74["HGR_BS_W"], color="#1f77b4", lw=1.7, ls="--", label="Simulink BF $\\mathrm{HGR}_{\\mathrm{BS}}$ (0.47%)")
ax.plot(sim74["Time_s"]/60, sim74["HGR_Cal_W"], color="#2ca02c", lw=1.6, ls="-.", label="Simulink BF $\\mathrm{HGR}_{\\mathrm{Cal}}$ (4.09%)")
ax.plot(sim74["Time_s"]/60, sim74["HGR_ECM_W"], color="#9467bd", lw=1.6, ls=":", label="Simulink BF $\\mathrm{HGR}_{\\mathrm{ECM}}$ (36.33%)")
ax.plot(t_c1, q_c1, color="#d62728", lw=1.9, label="Exp Benchtop $\\mathrm{HGR}_{\\mathrm{Cal}}$ (NTC)")
ax.plot(t_c2, q_c2, color="#d62728", lw=1.9)
ax.axvspan(t_exp[i1[-1]]/60, t_exp[i2[0]]/60, color="#cccccc", alpha=0.35)
ax.set_xlim(0, 58)
ax.set_ylim(0.15, 1.35)
ax.set_xlabel("Discharge Time (min)")
ax.set_ylabel("Heat Generation Rate, HGR (W)")
ax.set_title("(d) Simulink HGR Benchmark vs. Benchtop Calorimetry")
ax.legend(loc="upper left", ncol=2, frameon=True, framealpha=0.95, fontsize=7.3)
ax.grid(True, alpha=0.3)

plt.tight_layout()
plt.savefig(os.path.join(bf_dir, "Fig_16_Exp_Validation_BF.png"), dpi=300, bbox_inches="tight")
plt.close()
print("\nAll BF publication figures generated successfully in DATA PENGUJIAN BF/")
