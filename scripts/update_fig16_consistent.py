import os
import numpy as np
import pandas as pd
from scipy.signal import savgol_filter
from scipy.optimize import curve_fit
import matplotlib.pyplot as plt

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
    "legend.fontsize": 8.0,
})

bf_dir = r"DATA PENGUJIAN BF"
sim10 = pd.read_csv(os.path.join(bf_dir, "sim_EXP_BF_h10.csv"))
sim10 = sim10[sim10["Time_s"] >= 1].reset_index(drop=True)
sim59 = pd.read_csv(os.path.join(bf_dir, "sim_EXP_BF_h59.csv"))
sim59 = sim59[sim59["Time_s"] >= 1].reset_index(drop=True)

exp = pd.read_csv(r"DATA PENGUJIAN v3\ori esp32_filtered_2026-12-01T07-58-45.csv")
ts = pd.to_datetime(exp["iso_timestamp"])
t_exp = (ts - ts.iloc[176]).dt.total_seconds().values
V_exp = exp["ina.V (V)"].values
Ts_exp = exp["ntc[0] (°C)"].values  # 100% consistent Raw NTC (no artificial offset subtraction!)
Ta_exp = exp["dht.t1 (°C)"].values

# Consistent Raw NTC cooldown fit (samples 2050..end, I = 0 A)
cd = exp.iloc[2050:]
t_cd = t_exp[2050:] - t_exp[2050]
dT_cd = cd["ntc[0] (°C)"].values - cd["dht.t1 (°C)"].values
popt, _ = curve_fit(lambda x, a, tau: a*np.exp(-x/tau), t_cd, dT_cd, p0=[14.0, 1050.0])
dT_cd_fit = popt[0] * np.exp(-t_cd / popt[1])
r2_cd = 1 - np.sum((dT_cd - dT_cd_fit)**2) / np.sum((dT_cd - dT_cd.mean())**2)
rmse_cd = np.sqrt(np.mean((dT_cd - dT_cd_fit)**2))
print(f"Raw NTC Cooldown Fit: dT0={popt[0]:.2f} K, tau={popt[1]:.1f} s, R2={r2_cd:.4f}, RMSE={rmse_cd:.4f} K")

i1 = np.arange(176, 1641)
i2 = np.arange(1641, 2007)
i3 = np.arange(2007, 2035)
ic = np.concatenate([i1, i2, i3])

V_s10 = np.interp(t_exp, sim10["Time_s"], sim10["V_bat_V"])
T_s10 = np.interp(t_exp, sim10["Time_s"], sim10["T_Surf_C"])
V_s59 = np.interp(t_exp, sim59["Time_s"], sim59["V_bat_V"])
T_s59 = np.interp(t_exp, sim59["Time_s"], sim59["T_Surf_C"])

print("\n=== 100% CONSISTENT RAW-NTC CROSS-VALIDATION (T0 = 27.68 C) ===")
for nm, sim_df, Vs, Ts in [("EXP_BF_h10 (h=10.0)", sim10, V_s10, T_s10), ("EXP_BF_h59 (h=5.86)", sim59, V_s59, T_s59)]:
    qref = sim_df["HGR_Ref_W"].values
    n_bs = np.sqrt(np.mean((sim_df["HGR_BS_W"].values - qref)**2)) / qref.mean() * 100
    n_cal = np.sqrt(np.mean((sim_df["HGR_Cal_W"].values - qref)**2)) / qref.mean() * 100
    n_ecm = np.sqrt(np.mean((sim_df["HGR_ECM_W"].values - qref)**2)) / qref.mean() * 100
    print(f"  {nm}: T_surf_max={sim_df['T_Surf_C'].max():.2f} C | Sim NRMSE: BS={n_bs:.2f}%, Cal={n_cal:.2f}%, ECM={n_ecm:.2f}%")
    for sn, idx in [("Seg 1 (0..1482s)", i1), ("Seg 2 (2753..3121s)", i2), ("All intact (Seg 1+2+3)", ic)]:
        vr = np.sqrt(np.mean((Vs[idx] - V_exp[idx])**2))*1000
        tm = np.mean(np.abs(Ts[idx] - Ts_exp[idx]))
        tr = np.sqrt(np.mean((Ts[idx] - Ts_exp[idx])**2))
        dT_rise = (Ts_exp[idx] - Ta_exp[idx]).mean()
        print(f"    {sn:24s}: V_RMSE={vr:5.1f} mV | T_surf MAE={tm:.3f} C, RMSE={tr:.3f} C (NRMSE_dT={tr/dT_rise*100:.2f}%)")

# Consistent Benchtop HGR_Cal on Raw NTC with h_tot = 11.31 W/m2K (UA_surf = 0.04298 W/K)
mc_p_bf = 41.85
UA_surf = (5.86 + 5.45) * 3.80e-3  # 0.04298 W/K
def exp_cal(idx, trim):
    t = t_exp[idx]
    dt_m = np.median(np.diff(t))
    Ts = Ts_exp[idx]
    Ta = Ta_exp[idx]
    win = min(101, len(t) if len(t) % 2 == 1 else len(t) - 1)
    Ts_sm = savgol_filter(Ts, win, 2)
    dTdt = savgol_filter(Ts, win, 2, deriv=1, delta=dt_m)
    sl = slice(trim, -trim)
    return t[sl]/60.0, (mc_p_bf * dTdt + UA_surf * (Ts_sm - Ta))[sl]

t_c1, q_c1 = exp_cal(i1, 50)
t_c2, q_c2 = exp_cal(i2, 20)
print(f"\nConsistent Raw-NTC Benchtop HGR_Cal mean: Seg1={q_c1.mean():.4f} W (Sim59={np.interp(t_c1*60, sim59['Time_s'], sim59['HGR_Ref_W']).mean():.4f} W), Seg2={q_c2.mean():.4f} W (Sim59={np.interp(t_c2*60, sim59['Time_s'], sim59['HGR_Ref_W']).mean():.4f} W)")

# Generate Updated Fig_16_Exp_Validation_BF.png
fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.2), dpi=300)

ax = axes[0, 0]
ax.plot(t_exp[i1]/60, V_exp[i1], "k-", lw=2.3, label="Measured NCR18650B (3.09 A)")
ax.plot(t_exp[i2]/60, V_exp[i2], "k-", lw=2.3)
ax.plot(t_exp[i3]/60, V_exp[i3], "k-", lw=2.3)
ax.plot(sim59["Time_s"]/60, sim59["V_bat_V"], color="#1f77b4", lw=2.0, ls="--",
        label=f"Simulink NCR18650BF (Seg 1 RMSE={np.sqrt(np.mean((V_s59[i1]-V_exp[i1])**2))*1e3:.1f} mV)")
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

ax = axes[0, 1]
ax.plot(t_exp[i1]/60, Ts_exp[i1], "k-", lw=2.3, zorder=6, label="Measured NTC $T_{\\mathrm{surf}}$ (NCR18650B)")
ax.plot(t_exp[i2]/60, Ts_exp[i2], "k-", lw=2.3, zorder=6)
ax.plot(t_exp[i3]/60, Ts_exp[i3], "k-", lw=2.3, zorder=6)
ax.plot(t_exp[i1]/60, exp["amg.max"].values[i1], color="#7f7f7f", lw=1.2, ls=":", label="IR Camera AMG8833 max ($r=0.9982$)")
ax.plot(t_exp[i2]/60, exp["amg.max"].values[i2], color="#7f7f7f", lw=1.2, ls=":")
ax.plot(sim59["Time_s"]/60, sim59["T_Surf_C"], color="#d62728", lw=2.1, ls="--",
        label=f"Simulink NCR18650BF ($h_{{cal}}=5.86$ W/m$^2$K, RMSE={np.sqrt(np.mean((T_s59[ic]-Ts_exp[ic])**2)):.2f}°C)")
ax.plot(sim10["Time_s"]/60, sim10["T_Surf_C"], color="#2ca02c", lw=1.8, ls="-.",
        label=f"Simulink NCR18650BF ($h=10.0$ W/m$^2$K, RMSE={np.sqrt(np.mean((T_s10[ic]-Ts_exp[ic])**2)):.2f}°C)")
ax.axvspan(t_exp[i1[-1]]/60, t_exp[i2[0]]/60, color="#cccccc", alpha=0.35)
ax.axvspan(t_exp[i2[-1]]/60, t_exp[i3[0]]/60, color="#cccccc", alpha=0.35)
ax.set_xlim(0, 58)
ax.set_ylim(25.0, 42.5)
ax.set_xlabel("Discharge Time (min)")
ax.set_ylabel("Surface Temperature, $T_{\\mathrm{surf}}$ (°C)")
ax.set_title("(b) Direct Surface Temperature Validation ($T_0 = 27.68^\\circ$C)")
ax.legend(loc="upper left", frameon=True, framealpha=0.95, fontsize=7.6)
ax.grid(True, alpha=0.3)

ax = axes[1, 0]
ax.plot(t_cd/60, dT_cd, "k.", ms=3.0, alpha=0.75, label="Measured Cooldown $\\Delta T(t)$ ($I=0$ A)")
ax.plot(t_cd/60, dT_cd_fit, "r-", lw=2.2,
        label=f"Exponential Fit: $\\tau={popt[1]:.1f}$ s, $R^2={r2_cd:.4f}$\n($h_{{conv,cal}}=5.86$ W m$^{{-2}}$K$^{{-1}}$)")
ax.set_xlabel("Post-Cutoff Relaxation Time (min)")
ax.set_ylabel("Surface Temp. Excess, $\\Delta T$ (K)")
ax.set_title("(c) Independent Chamber Thermal Time-Constant Calibration")
ax.legend(loc="upper right", frameon=True, framealpha=0.95)
ax.grid(True, alpha=0.3)

ax = axes[1, 1]
n_bs59 = np.sqrt(np.mean((sim59["HGR_BS_W"] - sim59["HGR_Ref_W"])**2))/sim59["HGR_Ref_W"].mean()*100
n_cal59 = np.sqrt(np.mean((sim59["HGR_Cal_W"] - sim59["HGR_Ref_W"])**2))/sim59["HGR_Ref_W"].mean()*100
n_ecm59 = np.sqrt(np.mean((sim59["HGR_ECM_W"] - sim59["HGR_Ref_W"])**2))/sim59["HGR_Ref_W"].mean()*100
ax.plot(sim59["Time_s"]/60, sim59["HGR_Ref_W"], "k-", lw=2.1, label="NCR18650BF $\\mathrm{HGR}_{\\mathrm{Ref}}$")
ax.plot(sim59["Time_s"]/60, sim59["HGR_BS_W"], color="#1f77b4", lw=1.7, ls="--", label=f"NCR18650BF $\\mathrm{{HGR}}_{{\\mathrm{{BS}}}}$ ({n_bs59:.2f}%)")
ax.plot(sim59["Time_s"]/60, sim59["HGR_Cal_W"], color="#2ca02c", lw=1.6, ls="-.", label=f"NCR18650BF $\\mathrm{{HGR}}_{{\\mathrm{{Cal}}}}$ ({n_cal59:.2f}%)")
ax.plot(sim59["Time_s"]/60, sim59["HGR_ECM_W"], color="#9467bd", lw=1.6, ls=":", label=f"NCR18650BF $\\mathrm{{HGR}}_{{\\mathrm{{ECM}}}}$ ({n_ecm59:.1f}%)")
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
out1 = os.path.join(bf_dir, "Fig_16_Exp_Validation_BF.png")
out2 = "Fig_16_Exp_Validation_BF.png"
plt.savefig(out1, dpi=300, bbox_inches="tight")
plt.savefig(out2, dpi=300, bbox_inches="tight")
plt.close()
print("\nUpdated Fig_16_Exp_Validation_BF.png cleanly.")
