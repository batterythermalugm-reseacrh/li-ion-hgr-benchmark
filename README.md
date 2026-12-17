# Lithium-Ion Battery Heat Generation Rate (HGR) Benchmark: Open Data, Simulink Models, and Experimental Cross-Validation

[![License: MIT / CC-BY 4.0](https://img.shields.io/badge/License-MIT%20(Code)%20%7C%20CC--BY%204.0%20(Data)-blue.svg)](LICENSE)
[![MATLAB](https://img.shields.io/badge/MATLAB%2FSimscape-R2024b-orange.svg)](matlab/)
[![Python](https://img.shields.io/badge/Python-3.9%2B-green.svg)](scripts/)

Open-access datasets, coupled two-node MATLAB/Simscape R2024b models, simulation outputs, and analysis scripts accompanying the research manuscript:

> **Estimation Fidelity vs. Sensor Simplicity: A Comparative Benchmark with Experimental Cross-Validation for Lithium-Ion Battery Heat Generation Rate Tracking**  
> *Zaenal Arifin, Eka Firmansyah\*, and Adha Imam Cahyadi*  
> Department of Electrical and Information Engineering, Universitas Gadjah Mada, Yogyakarta, Indonesia  
> Department of Electrical Engineering, Universitas Dian Nuswantoro, Semarang, Indonesia

---

## 1. Repository Structure

```text
.
├── README.md                              # Project documentation & reproduction guide
├── LICENSE                                # MIT License (code/models) + CC-BY 4.0 (datasets)
├── .gitignore                             # Ignores MATLAB/Python build caches
│
├── exp_data/                              # Gap-free dual-rate benchtop experimental data (Panasonic NCR18650B)
│   ├── exp_05C_raw_2026-12-03.csv         # 0.5C (1.545 A) discharge + natural cooldown (8,877 rows, 0 dropouts)
│   ├── exp_1C_raw_2026-12-03.csv          # 1.0C (3.098 A) discharge + natural cooldown (4,594 rows, 0 dropouts)
│   └── DATA_DICTIONARY.md                 # Full schema, units, sensor specs, & 140 mOhm wire compensation
│
├── matlab/                                # MATLAB/Simscape R2024b models, lookup tables, & runners
│   ├── HGR_Benchmark_BF.slx               # Coupled two-node Panasonic NCR18650BF plant (Groups A, B, E, Exp)
│   ├── HGR_Benchmark_BF_Dyn.slx           # Dynamic multi-step pulse model (Group D: D1 & D2)
│   ├── lookup_tables_BF.mat               # Official NCR18650BF OCV/R0 tables + Serik et al. (2024) entropy
│   ├── export_simulink_csv.m                       # Helper function exporting Simulink SimulationOutput to CSV
│   ├── run_steady_scenarios_BF.m          # Standalone runner for all 9 steady scenarios (A1–A3, B1–B3, E1–E3)
│   ├── run_dynamic_BF.m                   # Runner for Group D dynamic multi-step pulse profiles (D1 & D2)
│   └── run_exp_val_05C_1C_BF.m            # Runner for paired dual-rate 0.5C & 1.0C validation simulations
│
├── sim_csv/                               # Pre-computed Simulink R2024b CSV datasets (15 runs + 3 summaries)
│   ├── sim_A1_05C_25C_BF.csv            # Group A: 0.5C, 25 °C (A1)
│   ├── sim_A2_1C_25C_BF.csv             # Group A/B: 1.0C, 25 °C (A2)
│   ├── sim_A3_2C_25C_BF.csv             # Group A: 2.0C, 25 °C (A3)
│   ├── sim_B1_1C_10C_BF.csv             # Group B: 1.0C non-eq. thermal shock, 10 °C (B1)
│   ├── sim_B2_1C_40C_BF.csv             # Group B: 1.0C non-eq. thermal shock, 40 °C (B2)
│   ├── sim_B3_1C_60C_BF.csv             # Group B: 1.0C non-eq. thermal shock, 60 °C (B3)
│   ├── sim_E1_1C_10C_eq_BF.csv          # Group E: 1.0C pre-equilibrated control, 10 °C (E1)
│   ├── sim_E2_1C_40C_eq_BF.csv          # Group E: 1.0C pre-equilibrated control, 40 °C (E2)
│   ├── sim_E3_1C_60C_eq_BF.csv          # Group E: 1.0C pre-equilibrated control, 60 °C (E3)
│   ├── sim_D1_Dynamic_BF.csv            # Group D: Dynamic pulse 0–3.5 A (D1, 5540 s)
│   ├── sim_D2_Dynamic_BF.csv            # Group D: High-rate EV pulse 0–6.0 A (D2, 3118 s)
│   ├── sim_EXP05_BF_h48.csv             # Paired 0.5C validation (cooldown-calibrated h = 4.79 W/m²K)
│   ├── sim_EXP05_BF_h10.csv             # Paired 0.5C validation (baseline h = 10.0 W/m²K)
│   ├── sim_EXP10_BF_h56.csv             # Paired 1.0C validation (cooldown-calibrated h = 5.58 W/m²K)
│   ├── sim_EXP10_BF_h10.csv             # Paired 1.0C validation (baseline h = 10.0 W/m²K)
│   ├── ringkasan_sim_BF.txt             # Summary table of steady-state NRMSE metrics
│   ├── summary_dynamic_noise_BF.txt     # Summary table of dynamic pulses & 100-trial Monte Carlo noise
│   └── summary_exp_validation_BF.txt   # Summary table of dual-rate experimental cross-validation
│
├── schematics/                            # Publication-grade Simscape & estimator architecture schematics (300 DPI)
│   ├── Fig_Methodology_Workflow_BF.png    # End-to-end 5-stage benchmarking & cross-validation workflow
│   ├── Fig_02_BF.png                      # Cylindrical NCR18650BF cross-sectional thermal resistance network
│   ├── Fig_03_BF.png                      # Two-node lumped thermal plant & Newton–Raphson skin solver
│   ├── Fig_04_BF.png                      # Reference plant (HGR_Ref) bidirectional electro-thermal coupling
│   ├── Fig_05_BF.png                      # Core-based Bernardi baseline (HGR_B) block diagram
│   ├── Fig_06_BF.png                      # Non-invasive surface Bernardi (HGR_BS) block diagram
│   ├── Fig_07_BF.png                      # Non-invasive boundary calorimetry (HGR_Cal) block diagram
│   ├── Fig_08_BF.png                      # Zero-state ECM electrical topology (Req(SOC))
│   └── Fig_09_BF.png                      # Static 25 °C ECM (HGR_ECM) computational block diagram
│
└── scripts/                               # Python post-processing, Monte Carlo noise, & plotting scripts
    ├── analyze_dynamic_and_noise_BF.py    # 100-trial Monte Carlo noise & Savitzky–Golay analysis (Fig. 18)
    ├── analyze_exp_val_05C_1C_BF.py       # Dual-rate cooldown regression & validation analytics
    ├── generate_bf_all_figs.py            # Main simulation time-series plots (Figs. 11–16)
    ├── generate_bf_schematics.py          # Generator script for all Simscape/model schematics (300 DPI)
    ├── generate_heatmaps_and_rint_analysis.py # 11-scenario NRMSE & exp/sim R_int heatmaps (Figs. 17 & 20)
    ├── update_fig16_consistent.py         # Dual-rate experimental validation figure (Fig. 19)
    └── requirements.txt                   # Python package dependencies
```

---

## 2. Overview of Included Benchmarks

![Two-Node Electro-Thermal Plant & Newton-Raphson Boundary Architecture](schematics/Fig_03_BF.png)

1. **Four Evaluated HGR Formulations (State-Leakage-Free BMS Isolation Barrier):**
   * **$\text{HGR}_{\text{B}}$:** Core-based Bernardi baseline (exact numerical verification, $0.00\%$ NRMSE).
   * **$\text{HGR}_{\text{BS}}$:** Non-invasive surface-temperature Bernardi estimator ($0.26\%\text{--}0.93\%$ across all 11 scenarios; $1.82\%\text{--}2.20\%$ under benchtop Monte Carlo noise).
   * **$\text{HGR}_{\text{Cal}}$:** Non-invasive boundary calorimetry ($\le 4.69\%$ pre-equilibrated CC, $25.33\%$ under $60\,^\circ\text{C}$ thermal shock, $50.2\%\text{--}90.4\%$ Savitzky–Golay filtered on dynamic pulses).
   * **$\text{HGR}_{\text{ECM}}$:** Sensor-lean static $25\,^\circ\text{C}$ Equivalent Circuit Model ($4.79\%\text{--}4.92\%$ Joule near $25\,^\circ\text{C}$, up to $79.71\%$ off-design).
2. **Dual-Rate Benchtop Experimental Cross-Validation (Panasonic NCR18650B):**
   * Continuous, dropout-free 0.5C (`1.545 A`) and 1.0C (`3.098 A`) discharge + natural cooldown trajectories logged inside a **passive acrylic enclosure** (fan and heater deactivated) with an axial **3-NTC surface array**, dual ambient DHT sensors, calibrated INA current/voltage telemetry ($140\,\text{m}\Omega$ ohmic wire compensation), and a qualitative AMG8833 spatial observer.
   * Independent cooldown calibration confirms natural-convection Rayleigh scaling within $2.0\%$ ($h_{\text{conv,cal}} = 4.79 \to 5.58\,\text{W m}^{-2}\text{K}^{-1}$), surface temperature $\text{RMSE} = 0.162\,^\circ\text{C}$ (0.5C) and $0.514\,^\circ\text{C}$ (1.0C DOD domain), and differential internal resistance agreement within $3.1\%$ ($55.7$ vs.\ $54.0\,\text{m}\Omega$).

See [`exp_data/DATA_DICTIONARY.md`](exp_data/DATA_DICTIONARY.md) for complete variable definitions and units.

---

## 3. Quick Start: Reproducing Results

### A. MATLAB / Simulink (R2024b or newer with Simscape & Simscape Battery)
Open MATLAB, navigate to the `matlab/` directory, and run:
```matlab
run_steady_scenarios_BF     % Reproduces Groups A, B, E (9 CSVs in ../sim_csv/)
run_dynamic_BF              % Reproduces Group D dynamic pulses D1 & D2
run_exp_val_05C_1C_BF       % Reproduces paired dual-rate 0.5C & 1.0C validation runs
```

### B. Python Analysis & Plotting (Works directly on `exp_data/` and `sim_csv/` without MATLAB)
Install dependencies:
```bash
pip install -r scripts/requirements.txt
```
*(Note: The Python scripts were originally executed from the parent working directory expecting `DATA PENGUJIAN BF/`; update `BF_DIR` at the top of each script to point to `../sim_csv` and `../exp_data` if re-running locally.)*

---

## 4. Citation & License

* **Code & Simulink Models (`matlab/`, `scripts/`):** Released under the [MIT License](LICENSE).
* **Experimental & Simulation Datasets (`exp_data/`, `sim_csv/`):** Released under [Creative Commons Attribution 4.0 International (CC-BY 4.0)](https://creativecommons.org/licenses/by/4.0/).

If you use these datasets, Simulink models, or scripts in your research, please cite this repository (citation details will be updated with the official DOI upon manuscript publication):
```bibtex
@misc{arifin2026hgrbenchmark,
  author       = {Arifin, Zaenal and Firmansyah, Eka and Cahyadi, Adha Imam},
  title        = {Estimation Fidelity vs. Sensor Simplicity: A Comparative Benchmark with Experimental Cross-Validation for Lithium-Ion Battery Heat Generation Rate Tracking (Open Data and Models)},
  year         = {2026},
  howpublished = {GitHub Repository},
  url          = {https://github.com/batterythermalugm-research/li-ion-hgr-benchmark},
  note         = {Associated manuscript currently under peer review}
}
```

## 5. Contact & Funding
* **Corresponding Author:** Eka Firmansyah (`eka.firmansyah@ugm.ac.id`)
* **First Author:** Zaenal Arifin (`zaenalarifin.z@mail.ugm.ac.id`)
* **Funding:** Domestic Postgraduate Education Scholarship Program for Indonesian Lecturers (PDDI), PPAPT, Ministry of Higher Education, Science, and Technology of the Republic of Indonesia (Decree No. 000180/PPAPT.1.2/BPI.06/08/2025).
