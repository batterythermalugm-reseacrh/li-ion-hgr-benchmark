# Data Dictionary

This document specifies all column definitions, physical units, and acquisition notes for the open datasets included in this repository.

---

## 1. Benchtop Experimental Datasets (`exp_data/`)

Collected on a commercial **Panasonic NCR18650B** cell inside a **passive closed acrylic test chamber** (fan and heater strictly deactivated / OFF, ensuring quiescent natural convection) using an ESP32 logger at $\Delta t \approx 1.012\,\text{s}$ with **zero data dropouts**.

* `exp_05C_raw_2026-12-03.csv` — 0.5C galvanostatic discharge ($I = 1.545 \pm 0.002\,\text{A}$, $T_{\text{amb}} = 26.20 \pm 0.05\,^\circ\text{C}$, $131.50\,\text{min}$ discharge to $2.50\,\text{V}$, $Q = 3.385\,\text{Ah}$, plus $11.39\,\text{min}$ natural cooldown; 8,877 samples).
* `exp_1C_raw_2026-12-03.csv` — 1.0C galvanostatic discharge ($I = 3.098 \pm 0.022\,\text{A}$, $T_{\text{amb}} = 26.61 \pm 0.14\,^\circ\text{C}$, $63.84\,\text{min}$ discharge to $2.50\,\text{V}$, $Q = 3.297\,\text{Ah}$, plus $9.55\,\text{min}$ natural cooldown; 4,594 samples).

| Column Name | Unit | Description |
| :--- | :---: | :--- |
| `sample_id` | — | Sequential sample index (1-based) |
| `iso_timestamp` | ISO-8601 UTC | Logger timestamp |
| `elapsed_sec` | s | Elapsed time since test start ($\Delta t \approx 1.012\,\text{s}$) |
| `ntc[0] (°C)` | °C | Surface NTC thermistor at mid-body under Kapton tape (primary radial sensor) |
| `ntc[1] (°C)` | °C | Surface NTC thermistor near positive (+) tab |
| `ntc[2] (°C)` | °C | Surface NTC thermistor near negative (−) base |
| `amg.min`, `amg.max`, `amg.avg` | °C | Overhead AMG8833 ($8 \times 8$) infrared array statistics (qualitative spatial hot-spot observer only; not used as quantitative HGR input) |
| `ina.mA (mA)` | mA | Measured discharge current from INA current/voltage module |
| `ina.V (V)` | V | Raw terminal voltage measured at INA terminals prior to lead-resistance compensation |
| `ina.mW` | mW | Raw electrical power logged by INA module |
| `dht.t1 (°C)` | °C | Internal ambient air temperature inside the passive acrylic chamber |
| `dht.t2 (°C)` | °C | External laboratory room temperature outside the chamber |

> **Physical Ohmic Wire Compensation Note:**  
> True cell terminal voltage is reconstructed from `ina.V (V)` and `ina.mA (mA)` via:
> $$V_{\text{terminal}} = V_{\text{raw}} + I \cdot R_{\text{wire}}, \qquad R_{\text{wire}} = 0.140\,\Omega$$
> where $I = \text{ina.mA}/1000$ (in A). This removes the verified $140\,\text{m}\Omega$ series holder/lead resistance, yielding consistent load-on DC internal resistance $R_{\text{DC,1s}} = 41.8\,\text{m}\Omega$ (0.5C) and $41.0\,\text{m}\Omega$ (1.0C).

---

## 2. Simulink Simulation Outputs (`sim_csv/`)

All 15 simulation CSV files are sampled uniformly at $\Delta t = 1.0\,\text{s}$ from MATLAB/Simscape Battery R2024b (`ode15s`, $\text{RelTol} = \text{AbsTol} = 10^{-6}$) on the **Panasonic NCR18650BF** cell ($Q_{\text{nom}} = 3.008\,\text{Ah}$, $m c_p = 41.85\,\text{J K}^{-1}$, $R_{\text{int,eff}} = 2.50\,\text{K W}^{-1}$). Benchmark evaluation uses $t \ge 1\,\text{s}$ to exclude the initial $t = 0\,\text{s}$ derivative impulse in `HGR_Cal_W`.

| Column Name | Unit | Description |
| :--- | :---: | :--- |
| `Time_s` | s | Simulation time |
| `I_A` | A | Positive discharge current magnitude |
| `V_bat_V` | V | Simulated cell terminal voltage $V_{\text{terminal}}(t)$ |
| `OCV_V` | V | Core open-circuit voltage $U(\text{SOC}, T_{\text{cell}})$ |
| `SOC` | 0–1 | State of Charge |
| `T_Cell_C` | °C | Internal volume-averaged core temperature $T_{\text{cell}}(t)$ |
| `T_Surf_C` | °C | Synthesized outer surface temperature $T_{\text{surf}}(t)$ from Newton–Raphson boundary solver |
| `T_Amb_C` | °C | Ambient boundary temperature $T_{\text{amb}}$ |
| `dUdT_VperK` | V K⁻¹ | Entropic temperature coefficient $dU/dT(\text{SOC})$ from Serik et al. (2024) |
| `R0_used_Ohm` | Ω | Core temperature-dependent ohmic resistance $R_0(\text{SOC}, T_{\text{cell}})$ |
| `Req_ECM_Ohm` | Ω | Static $25\,^\circ\text{C}$ ECM resistance $R_{\text{eq}}(\text{SOC}) = R_0(\text{SOC}, 25\,^\circ\text{C})$ |
| `Qirr_Ref_W` | W | Exact irreversible Joule heat $\dot{Q}_{\text{irr,Ref}} = I^2 R_0(\text{SOC}, T_{\text{cell}})$ |
| `Qrev_Ref_W` | W | Exact reversible entropic heat $\dot{Q}_{\text{rev,Ref}} = -I T_{\text{cell,abs}} (dU/dT)$ |
| `HGR_Ref_W` | W | Reference plant total Heat Generation Rate ($\dot{Q}_{\text{irr,Ref}} + \dot{Q}_{\text{rev,Ref}}$) |
| `HGR_B_W` | W | Core-based Bernardi verification baseline ($\text{HGR}_{\text{B}}$) |
| `HGR_BS_W` | W | Non-invasive surface-temperature Bernardi estimator ($\text{HGR}_{\text{BS}}$) |
| `HGR_Cal_W` | W | Non-invasive boundary calorimetry estimator ($\text{HGR}_{\text{Cal}}$) |
| `HGR_ECM_W` | W | Non-invasive static $25\,^\circ\text{C}$ ECM estimator ($\text{HGR}_{\text{ECM}}$) |

---

## 3. Lookup Tables (`matlab/lookup_tables_BF.mat`)

| Variable | Dimensions / Value | Description |
| :--- | :---: | :--- |
| `AH_bf` | `3.008` Ah | Nominal effective 1C capacity (Panasonic NCR18650BF preset) |
| `mass_bf` | `0.0465` kg | Total cell mass |
| `mcp_bf` | `41.85` J K⁻¹ | Lumped thermal capacitance ($m \cdot c_p$) |
| `soc_bp` | `101 × 1` | SOC breakpoints ($0.00 \to 1.00$) |
| `T_bp_C`, `T_bp_K` | `6 × 1` | Temperature breakpoints ($[-20, -10, 0, 25, 40, 60]\,^\circ\text{C}$ and Kelvin) |
| `U25`, `U2D` | `101 × 1`, `101 × 6` | Room-temperature OCV and thermodynamically consistent 2D OCV table $U(\text{SOC}, T)$ |
| `R0_mat` | `101 × 6` | Temperature-dependent internal resistance $R_0(\text{SOC}, T)$ ($\Omega$) |
| `dudt_soc`, `dudt_val`, `dS_Serik` | `10 × 1` | Experimental potentiometric entropy profile $\Delta S$ and $dU/dT = \Delta S / F$ (Serik et al., 2024) |
| `req_soc`, `req_val` | `101 × 1` | Static $25\,^\circ\text{C}$ ECM resistance curve $R_{\text{eq}}(\text{SOC})$ ($\Omega$) |
