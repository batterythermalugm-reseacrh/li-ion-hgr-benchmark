import os
import shutil
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.patches import FancyBboxPatch, Circle, Rectangle

mpl.rcParams.update({
    "font.family": "DejaVu Sans",
    "mathtext.fontset": "stix",
    "figure.dpi": 300,
    "savefig.dpi": 300,
})

BF_DIR = "DATA PENGUJIAN BF"
os.makedirs(BF_DIR, exist_ok=True)


def save_both(fig, filename):
    p_bf = os.path.join(BF_DIR, filename)
    fig.savefig(p_bf, dpi=300, bbox_inches="tight", facecolor="white")
    shutil.copy2(p_bf, filename)
    plt.close(fig)
    print(f"Saved {filename}")


def add_rounded_box(ax, x, y, w, h, fc, ec, lw=1.4, r=0.12, ls="-", zorder=2):
    patch = FancyBboxPatch(
        (x, y), w, h,
        boxstyle=f"round,pad=0.02,rounding_size={r}",
        facecolor=fc, edgecolor=ec, linewidth=lw, linestyle=ls, zorder=zorder
    )
    ax.add_patch(patch)
    return patch


def add_header_box(ax, x, y, w, h, header_h, header_text, h_fc, b_fc, ec, r=0.14):
    # Outer container
    add_rounded_box(ax, x, y, w, h, b_fc, ec, lw=1.5, r=r, zorder=2)
    # Header strip
    add_rounded_box(ax, x, y + h - header_h, w, header_h, h_fc, ec, lw=1.2, r=r * 0.75, zorder=3)
    # Flatten bottom corners of header strip visually
    rect = Rectangle((x + 0.02, y + h - header_h), w - 0.04, header_h * 0.35,
                     facecolor=h_fc, edgecolor="none", zorder=3)
    ax.add_patch(rect)
    ax.text(x + w / 2, y + h - header_h / 2, header_text,
            ha="center", va="center", color="white", fontsize=9.8, fontweight="bold", zorder=4)


# ---------------------------------------------------------------------------
# 1. Fig_Methodology_Workflow_BF.png
# ---------------------------------------------------------------------------
def make_fig_workflow():
    fig, ax = plt.subplots(figsize=(11.5, 9.2))
    ax.set_xlim(0, 12.0)
    ax.set_ylim(0, 10.6)
    ax.axis("off")

    # Stage 1
    add_header_box(ax, 0.4, 9.05, 11.2, 1.30, 0.38,
                   "STAGE 1: CELL CHARACTERIZATION & PHYSICAL PARAMETERIZATION",
                   "#1b4f72", "#eef5fb", "#2471a3", r=0.14)
    ax.text(6.0, 9.73,
            r"NCR18650BF Baseline: NCA/Graphite Chemistry ($3.008\,\mathrm{Ah}$, $3.60\,\mathrm{V}$, $46.5\,\mathrm{g}$)",
            ha="center", va="center", fontsize=9.2, fontweight="bold", color="#1a252f", zorder=4)
    ax.text(6.0, 9.33,
            r"Parameter Sets: Lumped Thermal Mass ($m c_p = 41.85\,\mathrm{J\,K^{-1}}$, $R_{\mathrm{int,eff}} = 2.50\,\mathrm{K\,W^{-1}}$)  •  Thermodynamic Lookups ($U$, $\partial U/\partial T$)",
            ha="center", va="center", fontsize=8.8, color="#2c3e50", zorder=4)

    ax.annotate("", xy=(6.0, 8.68), xytext=(6.0, 9.04),
                arrowprops=dict(arrowstyle="-|>", color="#1b4f72", lw=1.8))
    ax.text(6.18, 8.86, "Physical Model Baseline", ha="left", va="center",
            fontsize=8.3, fontweight="bold", color="#1b4f72")

    # Stage 2
    add_header_box(ax, 0.4, 6.95, 11.2, 1.70, 0.38,
                   "STAGE 2: COUPLED REFERENCE PLANT & BOUNDARY RECONSTRUCTION",
                   "#0e6251", "#eafaf1", "#148f77", r=0.14)
    add_rounded_box(ax, 0.72, 7.12, 4.65, 1.00, "#ffffff", "#1abc9c", lw=1.1, r=0.10, zorder=3)
    ax.text(3.045, 7.88, "Simscape Electro-Thermal Plant", ha="center", va="center",
            fontsize=9.1, fontweight="bold", color="#0e6251", zorder=4)
    ax.text(3.045, 7.58, r"Joule & Entropic Heat Generation ($\dot{Q}_{\mathrm{Ref}}$)",
            ha="center", va="center", fontsize=8.4, color="#117864", zorder=4)
    ax.text(3.045, 7.29, r"Internal Core State & Feedback: $T_{\mathrm{cell}}(t) \rightarrow [R_0,\, U]$",
            ha="center", va="center", fontsize=8.2, color="#444444", zorder=4)

    add_rounded_box(ax, 6.63, 7.12, 4.65, 1.00, "#ffffff", "#1abc9c", lw=1.1, r=0.10, zorder=3)
    ax.text(8.955, 7.88, "Newton-Raphson Boundary Solver", ha="center", va="center",
            fontsize=9.1, fontweight="bold", color="#0e6251", zorder=4)
    ax.text(8.955, 7.58, r"Non-linear Skin Balance: $\dot{Q}_{\mathrm{cond}} = \dot{Q}_{\mathrm{conv}} + \dot{Q}_{\mathrm{rad}}$",
            ha="center", va="center", fontsize=8.4, color="#117864", zorder=4)
    ax.text(8.955, 7.29, r"Reconstructs Surface Skin Telemetry: $T_{\mathrm{surf}}(t)$",
            ha="center", va="center", fontsize=8.2, color="#444444", zorder=4)

    ax.annotate("", xy=(6.55, 7.62), xytext=(5.45, 7.62),
                arrowprops=dict(arrowstyle="<->", color="#0e6251", lw=1.8))
    ax.text(6.0, 7.82, r"$\dot{Q}_{\mathrm{rad}},\,\dot{Q}_{\mathrm{conv}}$",
            ha="center", va="center", fontsize=8.3, color="#0e6251", fontweight="bold")

    ax.annotate("", xy=(6.0, 6.56), xytext=(6.0, 6.94),
                arrowprops=dict(arrowstyle="-|>", color="#0e6251", lw=1.8))
    ax.text(6.18, 6.75, "Dynamic States", ha="left", va="center",
            fontsize=8.3, fontweight="bold", color="#0e6251")

    # Stage 3
    add_header_box(ax, 0.4, 4.92, 11.2, 1.62, 0.38,
                   "STAGE 3: OPERATIONAL BENCHMARKING SCENARIO MATRIX",
                   "#7d6608", "#fef9e7", "#b7950b", r=0.14)
    ax.text(2.35, 5.84, "Group A (C-Rate Sensitivity):", ha="center", va="center",
            fontsize=8.8, fontweight="bold", color="#7d6608", zorder=4)
    ax.text(2.35, 5.42, "0.5C (1.50 A), 1.0C (3.01 A),\n2.0C (6.02 A) at 25 °C",
            ha="center", va="center", fontsize=8.2, color="#333333", zorder=4)

    ax.plot([4.20, 4.20], [5.05, 6.06], color="#b7950b", ls=":", lw=1.1, zorder=3)
    ax.text(6.05, 5.84, "Groups B & E (Ambient Stress):", ha="center", va="center",
            fontsize=8.8, fontweight="bold", color="#7d6608", zorder=4)
    ax.text(6.05, 5.42, "10, 25, 40, 60 °C at 1.0C\n(Thermal Shock & Pre-Equil.)",
            ha="center", va="center", fontsize=8.2, color="#333333", zorder=4)

    ax.plot([7.90, 7.90], [5.05, 6.06], color="#b7950b", ls=":", lw=1.1, zorder=3)
    ax.text(9.72, 5.84, "Dynamic, Noise & Benchtop:", ha="center", va="center",
            fontsize=8.8, fontweight="bold", color="#7d6608", zorder=4)
    ax.text(9.72, 5.42, "Pulse (0–3.5 A), Sensor Noise,\n& NCR18650B Chamber Data",
            ha="center", va="center", fontsize=8.2, color="#333333", zorder=4)

    # Telemetry Routing & Embedded BMS Barrier
    ax.plot([0.2, 11.8], [4.16, 4.16], color="#c0392b", ls="--", lw=1.5, zorder=2)
    add_rounded_box(ax, 1.35, 3.96, 9.3, 0.40, "#fdedec", "#c0392b", lw=1.3, r=0.06, zorder=3)
    ax.text(4.85, 4.16, "EMBEDDED BMS BOUNDARY: STRICT CORE SENSOR INACCESSIBILITY",
            ha="center", va="center", fontsize=8.3, fontweight="bold", color="#922b21", zorder=4)

    # Left Core State arrow (verification baseline only)
    ax.annotate("", xy=(1.85, 3.55), xytext=(1.85, 4.92),
                arrowprops=dict(arrowstyle="-|>", color="#7f8c8d", lw=1.8), zorder=5)
    add_rounded_box(ax, 0.52, 4.46, 2.66, 0.28, "#f8f9f9", "#7f8c8d", lw=1.0, r=0.04, zorder=6)
    ax.text(1.85, 4.60, r"Core State: $T_{\mathrm{cell}}(t)$ [Baseline]",
            ha="center", va="center", fontsize=7.8, color="#424949", fontweight="bold", zorder=7)

    # Right Non-Invasive Telemetry arrow (placed cleanly right of banner text)
    ax.annotate("", xy=(8.65, 3.55), xytext=(8.65, 4.92),
                arrowprops=dict(arrowstyle="-|>", color="#1e8449", lw=2.0), zorder=5)
    add_rounded_box(ax, 6.15, 4.46, 5.00, 0.28, "#eafaf1", "#1e8449", lw=1.1, r=0.04, zorder=6)
    ax.text(8.65, 4.60, r"Non-Invasive Telemetry: $\mathbf{y}(t) = [I(t),\, V(t),\, T_{\mathrm{surf}}(t),\, T_{\mathrm{amb}}(t)]^T$",
            ha="center", va="center", fontsize=7.8, color="#145a32", fontweight="bold", zorder=7)

    # Stage 4
    add_header_box(ax, 0.4, 2.02, 11.2, 1.52, 0.36,
                   "STAGE 4: PARALLEL HGR TRACKING FORMULATIONS & TELEMETRY ROUTING",
                   "#1c2833", "#f4f6f7", "#2c3e50", r=0.14)

    cards = [
        (0.62, r"$\mathrm{HGR_B}$", "Core-Referenced", "Bernardi Formulation", "(Verification Baseline)", "#ffffff", "#95a5a6", "#566573"),
        (3.38, r"$\mathrm{HGR_{BS}}$", "Surface-Driven", "Thermodynamic Model", "(Physics-Based Approach)", "#e9f7ef", "#27ae60", "#145a32"),
        (6.14, r"$\mathrm{HGR_{Cal}}$", "Boundary Calorimetry", "Energy Balance", "(Heat Dissipation Approach)", "#fef5e7", "#e67e22", "#935116"),
        (8.90, r"$\mathrm{HGR_{ECM}}$", "Empirical ECM", r"Ohmic Loss ($I^2 R_{\mathrm{eq}}$)", "(Electro-Thermal Approach)", "#f4ecf7", "#8e44ad", "#5b2c6f"),
    ]
    for cx, title, sub1, sub2, sub3, fc, ec, tc in cards:
        add_rounded_box(ax, cx, 2.16, 2.48, 0.92, fc, ec, lw=1.3, r=0.08, zorder=3)
        ax.text(cx + 1.24, 2.91, title, ha="center", va="center", fontsize=9.8, fontweight="bold", color=tc, zorder=4)
        ax.text(cx + 1.24, 2.71, sub1, ha="center", va="center", fontsize=7.6, color="#555555", zorder=4)
        ax.plot([cx + 0.18, cx + 2.30], [2.60, 2.60], color=ec, lw=0.6, alpha=0.5, zorder=4)
        ax.text(cx + 1.24, 2.45, sub2, ha="center", va="center", fontsize=7.9, color="#222222", zorder=4)
        ax.text(cx + 1.24, 2.27, sub3, ha="center", va="center", fontsize=7.5, fontweight="bold", color=tc, zorder=4)
        # Arrow down to Stage 5
        ax.annotate("", xy=(cx + 1.24, 1.66), xytext=(cx + 1.24, 2.01),
                    arrowprops=dict(arrowstyle="-|>", color="#2c3e50", lw=1.5))

    # Stage 5
    add_header_box(ax, 0.4, 0.18, 11.2, 1.46, 0.36,
                   "STAGE 5: BENCHMARK PERFORMANCE ANALYTICS & TRADE-OFF SYNTHESIS",
                   "#154360", "#eaf2f8", "#1f618d", r=0.14)
    s5_cards = [
        (0.66, "Accuracy & Compliance", "Metrics: RMSE & NRMSE", "BMS Pass Limit: NRMSE ≤ 5%", "#a93226"),
        (4.28, "Physical Dynamics & Noise", r"Radial Lag ($\Delta T$), Gradient Inversion,", "Dynamic Pulse & Sensor Noise", "#1b4f72"),
        (7.90, "Engineering Trade-Off Matrix", "Fidelity vs. Sensor Overhead", "Selection Rules & Hybrid Roadmap", "#1b4f72"),
    ]
    for sx, t1, t2, t3, c3 in s5_cards:
        add_rounded_box(ax, sx, 0.30, 3.44, 0.88, "#ffffff", "#aed6f1", lw=1.1, r=0.08, zorder=3)
        ax.text(sx + 1.72, 1.00, t1, ha="center", va="center", fontsize=8.8, fontweight="bold", color="#154360", zorder=4)
        ax.plot([sx + 0.2, sx + 3.24], [0.86, 0.86], color="#d6eaf8", lw=0.8, zorder=4)
        ax.text(sx + 1.72, 0.68, t2, ha="center", va="center", fontsize=7.9, color="#333333", zorder=4)
        ax.text(sx + 1.72, 0.45, t3, ha="center", va="center", fontsize=7.9, fontweight="bold", color=c3, zorder=4)

    save_both(fig, "Fig_Methodology_Workflow_BF.png")


# ---------------------------------------------------------------------------
# 2. Fig_02_BF.png (Cylindrical 18650 Cross Section — r_out = 9.12 mm)
# ---------------------------------------------------------------------------
def make_fig02():
    fig, ax = plt.subplots(figsize=(9.2, 6.6))
    ax.set_aspect("equal")
    ax.set_xlim(-10.5, 18.6)
    ax.set_ylim(-10.6, 10.6)
    ax.axis("off")

    r_in = 3.30
    r_jelly = 8.60
    r_can = 8.95
    r_out = 9.35  # visual outer sleeve radius (represents 9.12 mm)

    # Outer PVC Sleeve (orange)
    ax.add_patch(Circle((0, 0), r_out, facecolor="#e67e22", edgecolor="#a04000", lw=1.6, zorder=1))
    # Steel can (slate gray)
    ax.add_patch(Circle((0, 0), r_can, facecolor="#95a5a6", edgecolor="#566573", lw=1.0, zorder=2))
    # Active Jelly-Roll (light gray-blue)
    ax.add_patch(Circle((0, 0), r_jelly, facecolor="#dce2e6", edgecolor="#7f8c8d", lw=1.0, zorder=3))

    # Concentric jelly-roll spiral layers
    for r_ring in np.linspace(r_in + 0.48, r_jelly - 0.35, 11):
        ax.add_patch(Circle((0, 0), r_ring, facecolor="none", edgecolor="#99a3a4", lw=0.7, alpha=0.85, zorder=4))

    # Inner hollow mandrel / core node
    ax.add_patch(Circle((0, 0), r_in, facecolor="#ffffff", edgecolor="#111111", lw=2.0, zorder=5))
    ax.scatter([0], [0], s=42, color="#111111", zorder=7)
    ax.text(0, -1.35, r"$T_{\mathrm{cell}}$ (Core)", ha="center", va="center",
            fontsize=13.5, fontweight="bold", color="#111111", zorder=7)

    # Volumetric heat arrow q_dot
    ax.annotate("", xy=(3.05, 0), xytext=(0.15, 0),
                arrowprops=dict(arrowstyle="-|>", color="#c0392b", lw=2.2), zorder=7)
    ax.text(1.65, 0.72, r"$\dot{q}$", ha="center", va="center", fontsize=14.5, color="#c0392b", fontweight="bold", zorder=7)

    # r_out dashed radius line (135 deg)
    ang_out = np.deg2rad(135)
    ax.plot([0, r_out * np.cos(ang_out)], [0, r_out * np.sin(ang_out)],
            color="#111111", ls="--", lw=1.4, zorder=6)
    ax.text(-3.75, 4.35, r"$r_{\mathrm{out}} = 9.12\ \mathrm{mm}$", ha="center", va="center",
            rotation=-45, fontsize=11.0, color="#111111",
            bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="none", alpha=0.90), zorder=8)

    # r_in dashed radius line (45 deg)
    ang_in = np.deg2rad(45)
    ax.plot([0, r_in * np.cos(ang_in)], [0, r_in * np.sin(ang_in)],
            color="#111111", ls="--", lw=1.4, zorder=6)
    ax.text(1.25, 2.35, r"$r_{\mathrm{in}} = 3.30\ \mathrm{mm}$", ha="center", va="center",
            rotation=45, fontsize=10.5, color="#111111",
            bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.90), zorder=8)

    # R_th,jelly double-headed arrow across jelly-roll
    ax.annotate("", xy=(r_jelly, 3.05), xytext=(r_in + 0.15, 3.05),
                arrowprops=dict(arrowstyle="<->", color="#0033cc", lw=2.3), zorder=8)
    ax.text(6.0, 3.92, r"$R_{\mathrm{th,jelly}} \approx 2.42\ \mathrm{K\,W^{-1}}$",
            ha="center", va="center", fontsize=11.2, fontweight="bold", color="#0033cc",
            bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.88), zorder=9)

    # Casing legend callout (top right)
    add_rounded_box(ax, 9.6, 7.2, 8.6, 2.8, "#ffffff", "#222222", lw=1.3, r=0.24, zorder=8)
    ax.text(10.0, 8.60,
            "Steel Can ($t = 0.20\\ \\mathrm{mm}$)\nPVC Sleeve ($t = 0.05\\ \\mathrm{mm}$)\n"
            r"$R_{\mathrm{case}} \approx 0.08\ \mathrm{K\,W^{-1}}$" + "\n"
            r"$R_{\mathrm{int,eff}} = 2.50\ \mathrm{K\,W^{-1}}$",
            ha="left", va="center", fontsize=9.2, color="#111111", zorder=9)
    # Dotted connector to outer casing
    ang_c = np.deg2rad(62)
    ax.plot([r_out * np.cos(ang_c), 9.6], [r_out * np.sin(ang_c), 8.60],
            color="#555555", ls=":", lw=1.7, zorder=7)

    # Surface node T_surf and boundary dissipation arrows
    ang_s = np.deg2rad(-16)
    xs, ys = r_out * np.cos(ang_s), r_out * np.sin(ang_s)
    ax.scatter([xs], [ys], s=70, color="#0033cc", zorder=9)
    ax.text(xs - 0.1, ys + 1.12, r"$T_{\mathrm{surf}}$", ha="center", va="center",
            fontsize=13.5, fontweight="bold", color="#0033cc",
            bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.90), zorder=10)

    # Convection arrow
    ax.annotate("", xy=(xs + 3.8, ys + 1.8), xytext=(xs + 0.12, ys + 0.06),
                arrowprops=dict(arrowstyle="-|>", color="#d35400", lw=2.2), zorder=8)
    ax.text(xs + 3.6, ys + 2.35, r"$h \cdot A \cdot (T_{\mathrm{surf}} - T_{\mathrm{amb}})$",
            ha="center", va="center", rotation=25, fontsize=11.0, color="#d35400", fontweight="bold", zorder=9)

    # Radiation arrow
    ax.annotate("", xy=(xs + 3.8, ys - 1.8), xytext=(xs + 0.12, ys - 0.06),
                arrowprops=dict(arrowstyle="-|>", color="#6c3483", lw=2.2), zorder=8)
    ax.text(xs + 3.55, ys - 2.45, r"$\varepsilon \sigma A \left(T_{\mathrm{surf}}^4 - T_{\mathrm{amb}}^4\right)$",
            ha="center", va="center", rotation=-25, fontsize=11.0, color="#6c3483", fontweight="bold", zorder=9)

    ax.text(0, -10.0, "Panasonic NCR18650BF ($D = 18.24\\ \\mathrm{mm}$, $L = 65.10\\ \\mathrm{mm}$, $m = 46.5\\ \\mathrm{g}$)",
            ha="center", va="center", fontsize=9.8, style="italic", color="#444444")

    save_both(fig, "Fig_02_BF.png")


# ---------------------------------------------------------------------------
# 3. Fig_03_BF.png (Lumped Thermal Plant & Newton-Raphson Solver — NCR18650BF)
# ---------------------------------------------------------------------------
def make_fig03():
    fig, ax = plt.subplots(figsize=(11.2, 6.2))
    ax.set_xlim(0, 12.2)
    ax.set_ylim(0, 6.8)
    ax.axis("off")

    # Outer dashed box: Virtual Plant Model
    add_rounded_box(ax, 0.35, 0.65, 8.20, 5.85, "#fafbfc", "#607d8b", lw=1.6, r=0.22, ls="--", zorder=1)
    ax.text(0.62, 6.24, "Virtual Plant Model (Simulation Testbed)", ha="left", va="center",
            fontsize=10.5, fontweight="bold", color="#1a252f", zorder=2)

    # NCR18650BF Core
    add_rounded_box(ax, 0.78, 4.75, 1.95, 1.00, "#eaf2f8", "#1f618d", lw=1.6, r=0.14, zorder=3)
    ax.text(1.755, 5.42, "NCR18650BF", ha="center", va="center", fontsize=10.5, fontweight="bold", color="#154360", zorder=4)
    ax.text(1.755, 5.05, "Simscape Core", ha="center", va="center", fontsize=8.8, color="#2c3e50", zorder=4)

    # R_int,eff
    add_rounded_box(ax, 3.55, 4.75, 1.90, 1.00, "#eafaf1", "#1e8449", lw=1.6, r=0.14, zorder=3)
    ax.text(4.50, 5.42, r"$R_{\mathrm{int,eff}}$ ($2.50\,\mathrm{K\,W^{-1}}$)", ha="center", va="center",
            fontsize=9.6, fontweight="bold", color="#145a32", zorder=4)
    ax.text(4.50, 5.05, "Radial Conduction", ha="center", va="center", fontsize=8.8, color="#2c3e50", zorder=4)

    # T_surf Node
    add_rounded_box(ax, 6.20, 4.75, 1.95, 1.00, "#fef5e7", "#d35400", lw=1.6, r=0.14, zorder=3)
    ax.text(7.175, 5.42, r"$T_{\mathrm{surf}}$ Node", ha="center", va="center", fontsize=10.5, fontweight="bold", color="#a04000", zorder=4)
    ax.text(7.175, 5.05, "Surface Boundary", ha="center", va="center", fontsize=8.8, color="#2c3e50", zorder=4)

    # Newton-Raphson Solver
    add_rounded_box(ax, 2.35, 1.95, 2.95, 1.05, "#f5eef8", "#7d3c98", lw=1.6, r=0.14, zorder=3)
    ax.text(3.825, 2.66, "Newton-Raphson Solver", ha="center", va="center", fontsize=10.0, fontweight="bold", color="#512e5f", zorder=4)
    ax.text(3.825, 2.28, r"Computes $T_{\mathrm{surf}}$ Iteratively", ha="center", va="center", fontsize=8.8, color="#333333", zorder=4)

    # Radiation
    add_rounded_box(ax, 9.35, 5.38, 2.25, 0.96, "#fef9e7", "#d35400", lw=1.5, r=0.14, zorder=3)
    ax.text(10.475, 6.04, "Radiation", ha="center", va="center", fontsize=10.0, fontweight="bold", color="#a04000", zorder=4)
    ax.text(10.475, 5.66, r"$\varepsilon = 0.85,\ \sigma = 5.67 \times 10^{-8}$", ha="center", va="center", fontsize=8.5, color="#333333", zorder=4)

    # Convection
    add_rounded_box(ax, 9.35, 3.92, 2.25, 0.96, "#fef9e7", "#d35400", lw=1.5, r=0.14, zorder=3)
    ax.text(10.475, 4.58, "Convection", ha="center", va="center", fontsize=10.0, fontweight="bold", color="#a04000", zorder=4)
    ax.text(10.475, 4.20, r"$h = 10.0\ \mathrm{W\,m^{-2}K^{-1}}$", ha="center", va="center", fontsize=8.5, color="#333333", zorder=4)

    # T_amb Source
    add_rounded_box(ax, 9.42, 1.95, 2.15, 1.05, "#eaf2f8", "#1f618d", lw=1.5, r=0.14, zorder=3)
    ax.text(10.495, 2.66, r"$T_{\mathrm{amb}}$ Source", ha="center", va="center", fontsize=10.0, fontweight="bold", color="#154360", zorder=4)
    ax.text(10.495, 2.28, "Environment Node", ha="center", va="center", fontsize=8.8, color="#333333", zorder=4)

    # HGR_BS Formulation
    add_rounded_box(ax, 9.32, 0.42, 2.38, 1.05, "#e8f8f5", "#0e6251", lw=1.6, r=0.14, zorder=3)
    ax.text(10.51, 1.13, r"$\mathrm{HGR_{BS}}$ Formulation", ha="center", va="center", fontsize=9.6, fontweight="bold", color="#0b5345", zorder=4)
    ax.text(10.51, 0.74, r"Surface-Driven Bernardi ($T_{\mathrm{surf}}$)", ha="center", va="center", fontsize=7.5, color="#333333", zorder=4)

    # Arrows
    ax.annotate("", xy=(3.52, 5.25), xytext=(2.75, 5.25),
                arrowprops=dict(arrowstyle="-|>", color="#1f618d", lw=2.0))
    ax.text(3.14, 5.56, r"$\dot{Q}_{\mathrm{gen}}$", ha="center", va="center", fontsize=10.0, color="#1f618d", fontweight="bold")

    ax.annotate("", xy=(6.18, 5.25), xytext=(5.48, 5.25),
                arrowprops=dict(arrowstyle="-|>", color="#1e8449", lw=2.0))

    # T_surf to Radiation & Convection
    ax.annotate("", xy=(9.32, 5.82), xytext=(8.18, 5.42),
                arrowprops=dict(arrowstyle="-|>", color="#d35400", lw=1.9))
    ax.annotate("", xy=(9.32, 4.44), xytext=(8.18, 5.02),
                arrowprops=dict(arrowstyle="-|>", color="#d35400", lw=1.9))

    # Convection -> T_amb
    ax.annotate("", xy=(10.495, 3.03), xytext=(10.495, 3.90),
                arrowprops=dict(arrowstyle="-|>", color="#d35400", lw=1.9))

    # Radiation -> T_amb (right detour)
    ax.plot([11.62, 11.98, 11.98], [5.86, 5.86, 2.48], color="#d35400", lw=1.9)
    ax.annotate("", xy=(11.58, 2.48), xytext=(11.98, 2.48),
                arrowprops=dict(arrowstyle="-|>", color="#d35400", lw=1.9))

    # Core -> NR Solver (dashed purple)
    ax.plot([1.755, 1.755], [4.72, 2.48], color="#7d3c98", ls="--", lw=1.8)
    ax.annotate("", xy=(2.33, 2.48), xytext=(1.755, 2.48),
                arrowprops=dict(arrowstyle="-|>", color="#7d3c98", ls="--", lw=1.8))
    ax.text(1.62, 3.65, r"$T_{\mathrm{cell}}$ signal", ha="right", va="center", fontsize=9.0, color="#7d3c98", fontweight="bold")

    # T_amb -> NR Solver (dashed purple)
    ax.annotate("", xy=(5.32, 2.48), xytext=(9.40, 2.48),
                arrowprops=dict(arrowstyle="-|>", color="#7d3c98", ls="--", lw=1.8))
    ax.text(6.25, 2.74, r"$T_{\mathrm{amb}}$ connection", ha="center", va="center", fontsize=9.0, color="#7d3c98", fontweight="bold")

    # NR Solver -> T_surf node (solid purple)
    ax.plot([4.50, 4.50, 7.175], [3.02, 3.88, 3.88], color="#7d3c98", lw=1.9)
    ax.annotate("", xy=(7.175, 4.72), xytext=(7.175, 3.88),
                arrowprops=dict(arrowstyle="-|>", color="#7d3c98", lw=1.9))
    ax.text(5.82, 4.14, r"Generated $T_{\mathrm{surf}}$", ha="center", va="center", fontsize=9.2, color="#7d3c98", fontweight="bold")

    # Green split node -> HGR_BS (dashed dark green)
    ax.scatter([7.175], [3.88], s=55, color="#1e8449", zorder=8)
    ax.plot([7.175, 7.175], [3.88, 0.94], color="#145a32", ls="--", lw=1.8)
    ax.annotate("", xy=(9.40, 0.94), xytext=(7.175, 0.94),
                arrowprops=dict(arrowstyle="-|>", color="#145a32", ls="--", lw=1.8))
    ax.text(7.02, 1.62, "Synthetic $T_{\\mathrm{surf}}$ Telemetry Signal\n(Boundary Input)",
            ha="right", va="center", fontsize=8.8, color="#145a32", fontweight="bold")

    save_both(fig, "Fig_03_BF.png")


# ---------------------------------------------------------------------------
# 4. Fig_04_BF.png (HGR_Ref Reference Plant Architecture)
# ---------------------------------------------------------------------------
def make_fig04():
    fig, ax = plt.subplots(figsize=(10.6, 2.8))
    ax.set_xlim(0, 12.0)
    ax.set_ylim(0, 3.1)
    ax.axis("off")

    add_rounded_box(ax, 0.15, 1.62, 2.85, 1.22, "#f4f6f7", "#5d6d7e", lw=1.3, r=0.10)
    ax.text(1.575, 2.42, "Cell Operational Excitations", ha="center", va="center", fontsize=8.5, fontweight="bold", color="#2c3e50")
    ax.text(1.575, 2.00, r"$I(t),\ \mathrm{SOC}(t)$", ha="center", va="center", fontsize=9.0, color="#333333")

    add_rounded_box(ax, 3.60, 1.62, 3.90, 1.22, "#d6eaf8", "#2e86c1", lw=1.4, r=0.14)
    ax.text(5.55, 2.54, "2-D Interpolation Lookup Tables", ha="center", va="center", fontsize=8.8, fontweight="bold", color="#1b4f72")
    ax.text(5.55, 2.20, r"$U(\mathrm{SOC}, T_{\mathrm{cell}})$ and $R_0(\mathrm{SOC}, T_{\mathrm{cell}})$", ha="center", va="center", fontsize=8.7, color="#1a252f")
    ax.text(5.55, 1.86, "Non-linear multi-dimensional state mapping", ha="center", va="center", fontsize=7.6, color="#34495e")

    add_rounded_box(ax, 8.10, 1.62, 3.70, 1.22, "#fdebd0", "#d68910", lw=1.4, r=0.14)
    ax.text(9.95, 2.42, "Volumetric Heat Generation", ha="center", va="center", fontsize=8.8, fontweight="bold", color="#7e5109")
    ax.text(9.95, 2.00, "Joule overpotential + reversible entropic flux", ha="center", va="center", fontsize=7.8, color="#333333")

    add_rounded_box(ax, 8.10, 0.16, 3.70, 1.08, "#d4efdf", "#229954", lw=1.4, r=0.14)
    ax.text(9.95, 0.96, "Reference Plant Output", ha="center", va="center", fontsize=8.8, fontweight="bold", color="#145a32")
    ax.text(9.95, 0.65, r"$\dot{Q}_{\mathrm{Ref}}(t)\ [\mathrm{W}]$", ha="center", va="center", fontsize=9.2, color="#145a32")
    ax.text(9.95, 0.36, "Simscape NCR18650BF baseline", ha="center", va="center", fontsize=7.8, color="#2c3e50")

    ax.annotate("", xy=(3.58, 2.23), xytext=(3.02, 2.23), arrowprops=dict(arrowstyle="-|>", color="#111111", lw=1.6))
    ax.annotate("", xy=(8.08, 2.23), xytext=(7.52, 2.23), arrowprops=dict(arrowstyle="-|>", color="#111111", lw=1.6))
    ax.annotate("", xy=(9.95, 1.26), xytext=(9.95, 1.60), arrowprops=dict(arrowstyle="-|>", color="#111111", lw=1.6))

    # Dashed thermal feedback loop
    ax.plot([8.08, 4.95], [0.72, 0.72], color="#2e86c1", ls="--", lw=1.5)
    ax.annotate("", xy=(4.95, 1.60), xytext=(4.95, 0.72),
                arrowprops=dict(arrowstyle="-|>", color="#2e86c1", ls="--", lw=1.5))
    ax.text(6.35, 0.45, r"Thermal integration ($m c_p = 41.85\,\mathrm{J\,K^{-1}}$)", ha="center", va="center", fontsize=7.9, fontweight="bold", color="#1b4f72")
    ax.text(6.35, 0.18, r"$T_{\mathrm{cell}}(t)$ feedback", ha="center", va="center", fontsize=7.9, fontweight="bold", color="#1b4f72")

    save_both(fig, "Fig_04_BF.png")


# ---------------------------------------------------------------------------
# 5. Fig_05_BF.png (HGR_B Core-Referenced Bernardi Baseline)
# ---------------------------------------------------------------------------
def make_fig05():
    fig, ax = plt.subplots(figsize=(10.4, 2.6))
    ax.set_xlim(0, 11.6)
    ax.set_ylim(0, 2.8)
    ax.axis("off")

    add_rounded_box(ax, 0.15, 1.62, 2.25, 1.05, "#fadbd8", "#c0392b", lw=1.4, r=0.08)
    ax.text(1.275, 2.38, "Core Thermal Telemetry", ha="center", va="center", fontsize=8.1, fontweight="bold", color="#78281f")
    ax.text(1.275, 2.09, "Internal state", ha="center", va="center", fontsize=8.4, color="#444444")
    ax.text(1.275, 1.82, r"$T_{\mathrm{cell}}(t)$", ha="center", va="center", fontsize=9.5, color="#78281f")

    add_rounded_box(ax, 0.15, 0.16, 2.25, 1.05, "#f4f6f7", "#5d6d7e", lw=1.3, r=0.08)
    ax.text(1.275, 0.85, "Electrical Telemetry", ha="center", va="center", fontsize=9.1, fontweight="bold", color="#2c3e50")
    ax.text(1.275, 0.48, r"$I(t),\ V_{\mathrm{terminal}}(t),\ \mathrm{SOC}$", ha="center", va="center", fontsize=8.7, color="#333333")

    add_rounded_box(ax, 3.05, 1.62, 3.65, 1.05, "#d6eaf8", "#2e86c1", lw=1.4, r=0.14)
    ax.text(4.875, 2.34, "Irreversible Joule Term", ha="center", va="center", fontsize=9.4, fontweight="bold", color="#1b4f72")
    ax.text(4.875, 1.94, r"$I(t) \cdot \left[U(\mathrm{SOC}, T_{\mathrm{cell}}) - V_{\mathrm{terminal}}(t)\right]$", ha="center", va="center", fontsize=9.0, color="#1a252f")

    add_rounded_box(ax, 3.05, 0.16, 3.65, 1.05, "#d6eaf8", "#2e86c1", lw=1.4, r=0.14)
    ax.text(4.875, 0.88, "Reversible Entropic Term", ha="center", va="center", fontsize=9.4, fontweight="bold", color="#1b4f72")
    ax.text(4.875, 0.48, r"$-I(t) \cdot T_{\mathrm{cell,abs}}(t) \cdot \frac{\partial U}{\partial T}(\mathrm{SOC})$", ha="center", va="center", fontsize=9.3, color="#1a252f")

    add_rounded_box(ax, 7.25, 0.90, 1.75, 1.02, "#fdebd0", "#d68910", lw=1.4, r=0.14)
    ax.text(8.125, 1.41, "Linear\nSummation", ha="center", va="center", fontsize=9.3, fontweight="bold", color="#7e5109")

    add_rounded_box(ax, 9.45, 0.90, 2.00, 1.02, "#d4efdf", "#229954", lw=1.4, r=0.14)
    ax.text(10.45, 1.62, "Core-Referenced\nBaseline Output", ha="center", va="center", fontsize=8.9, fontweight="bold", color="#145a32")
    ax.text(10.45, 1.15, r"$\dot{Q}_{\mathrm{B}}(t)\ [\mathrm{W}]$", ha="center", va="center", fontsize=9.6, color="#145a32")

    ax.annotate("", xy=(3.03, 2.15), xytext=(2.42, 2.15), arrowprops=dict(arrowstyle="-|>", color="#111111", lw=1.5))
    ax.annotate("", xy=(3.03, 0.68), xytext=(2.42, 0.68), arrowprops=dict(arrowstyle="-|>", color="#111111", lw=1.5))
    # Route Electrical Telemetry to Joule Term as well (dashed branch)
    ax.plot([2.72, 2.72], [0.68, 1.92], color="#555555", ls=":", lw=1.2)
    ax.annotate("", xy=(3.03, 1.92), xytext=(2.72, 1.92), arrowprops=dict(arrowstyle="-|>", color="#555555", lw=1.2))
    # Route Core Telemetry to Entropic Term (dashed branch)
    ax.plot([2.60, 2.60], [2.15, 0.92], color="#c0392b", ls=":", lw=1.2)
    ax.annotate("", xy=(3.03, 0.92), xytext=(2.60, 0.92), arrowprops=dict(arrowstyle="-|>", color="#c0392b", lw=1.2))

    # Outputs to Linear Summation
    ax.plot([6.72, 8.125], [2.15, 2.15], color="#111111", lw=1.5)
    ax.annotate("", xy=(8.125, 1.94), xytext=(8.125, 2.15), arrowprops=dict(arrowstyle="-|>", color="#111111", lw=1.5))
    ax.plot([6.72, 8.125], [0.68, 0.68], color="#111111", lw=1.5)
    ax.annotate("", xy=(8.125, 0.88), xytext=(8.125, 0.68), arrowprops=dict(arrowstyle="-|>", color="#111111", lw=1.5))
    ax.annotate("", xy=(9.43, 1.41), xytext=(9.02, 1.41), arrowprops=dict(arrowstyle="-|>", color="#111111", lw=1.5))

    save_both(fig, "Fig_05_BF.png")


# ---------------------------------------------------------------------------
# 6. Fig_06_BF.png (HGR_BS Surface-Temperature-Driven Bernardi)
# ---------------------------------------------------------------------------
def make_fig06():
    fig, ax = plt.subplots(figsize=(10.4, 2.6))
    ax.set_xlim(0, 11.6)
    ax.set_ylim(0, 2.8)
    ax.axis("off")

    add_rounded_box(ax, 0.15, 1.62, 2.25, 1.05, "#ebdef0", "#8e44ad", lw=1.4, r=0.08)
    ax.text(1.275, 2.34, "Boundary Telemetry", ha="center", va="center", fontsize=9.2, fontweight="bold", color="#512e5f")
    ax.text(1.275, 1.94, r"$T_{\mathrm{surf}}(t)$ (Non-Invasive)", ha="center", va="center", fontsize=8.8, color="#512e5f")

    add_rounded_box(ax, 0.15, 0.16, 2.25, 1.05, "#f4f6f7", "#5d6d7e", lw=1.3, r=0.08)
    ax.text(1.275, 0.85, "Electrical Telemetry", ha="center", va="center", fontsize=9.1, fontweight="bold", color="#2c3e50")
    ax.text(1.275, 0.48, r"$I(t),\ V_{\mathrm{terminal}}(t),\ \mathrm{SOC}$", ha="center", va="center", fontsize=8.7, color="#333333")

    add_rounded_box(ax, 3.05, 1.62, 3.65, 1.05, "#d6eaf8", "#2e86c1", lw=1.4, r=0.14)
    ax.text(4.875, 2.34, "Irreversible Joule Term", ha="center", va="center", fontsize=9.4, fontweight="bold", color="#1b4f72")
    ax.text(4.875, 1.94, r"$I(t) \cdot \left[U(\mathrm{SOC}, T_{\mathrm{surf}}) - V_{\mathrm{terminal}}(t)\right]$", ha="center", va="center", fontsize=9.0, color="#1a252f")

    add_rounded_box(ax, 3.05, 0.16, 3.65, 1.05, "#d6eaf8", "#2e86c1", lw=1.4, r=0.14)
    ax.text(4.875, 0.88, "Reversible Entropic Term", ha="center", va="center", fontsize=9.4, fontweight="bold", color="#1b4f72")
    ax.text(4.875, 0.48, r"$-I(t) \cdot T_{\mathrm{surf,abs}}(t) \cdot \frac{\partial U}{\partial T}(\mathrm{SOC})$", ha="center", va="center", fontsize=9.3, color="#1a252f")

    add_rounded_box(ax, 7.25, 0.90, 1.75, 1.02, "#fdebd0", "#d68910", lw=1.4, r=0.14)
    ax.text(8.125, 1.41, "Linear\nSummation", ha="center", va="center", fontsize=9.3, fontweight="bold", color="#7e5109")

    add_rounded_box(ax, 9.45, 0.90, 2.00, 1.02, "#d4efdf", "#229954", lw=1.4, r=0.14)
    ax.text(10.45, 1.62, "Surface-Driven\nHGR Output", ha="center", va="center", fontsize=9.0, fontweight="bold", color="#145a32")
    ax.text(10.45, 1.15, r"$\dot{Q}_{\mathrm{BS}}(t)\ [\mathrm{W}]$", ha="center", va="center", fontsize=9.6, color="#145a32")

    ax.annotate("", xy=(3.03, 2.15), xytext=(2.42, 2.15), arrowprops=dict(arrowstyle="-|>", color="#111111", lw=1.5))
    ax.annotate("", xy=(3.03, 0.68), xytext=(2.42, 0.68), arrowprops=dict(arrowstyle="-|>", color="#111111", lw=1.5))
    ax.plot([2.72, 2.72], [0.68, 1.92], color="#555555", ls=":", lw=1.2)
    ax.annotate("", xy=(3.03, 1.92), xytext=(2.72, 1.92), arrowprops=dict(arrowstyle="-|>", color="#555555", lw=1.2))
    ax.plot([2.60, 2.60], [2.15, 0.92], color="#8e44ad", ls=":", lw=1.2)
    ax.annotate("", xy=(3.03, 0.92), xytext=(2.60, 0.92), arrowprops=dict(arrowstyle="-|>", color="#8e44ad", lw=1.2))

    ax.plot([6.72, 8.125], [2.15, 2.15], color="#111111", lw=1.5)
    ax.annotate("", xy=(8.125, 1.94), xytext=(8.125, 2.15), arrowprops=dict(arrowstyle="-|>", color="#111111", lw=1.5))
    ax.plot([6.72, 8.125], [0.68, 0.68], color="#111111", lw=1.5)
    ax.annotate("", xy=(8.125, 0.88), xytext=(8.125, 0.68), arrowprops=dict(arrowstyle="-|>", color="#111111", lw=1.5))
    ax.annotate("", xy=(9.43, 1.41), xytext=(9.02, 1.41), arrowprops=dict(arrowstyle="-|>", color="#111111", lw=1.5))

    save_both(fig, "Fig_06_BF.png")


# ---------------------------------------------------------------------------
# 7. Fig_07_BF.png (HGR_Cal Boundary Calorimetric Energy Balance — m*cp = 41.85 J/K)
# ---------------------------------------------------------------------------
def make_fig07():
    fig, ax = plt.subplots(figsize=(10.6, 3.6))
    ax.set_xlim(0, 11.8)
    ax.set_ylim(0, 4.0)
    ax.axis("off")

    # Left input box
    add_rounded_box(ax, 0.15, 1.42, 2.85, 1.18, "#ebdef0", "#8e44ad", lw=1.4, r=0.08)
    ax.text(1.575, 2.34, "Boundary Telemetry & Params", ha="center", va="center", fontsize=7.9, fontweight="bold", color="#512e5f")
    ax.text(1.575, 2.00, r"$T_{\mathrm{surf}}(t),\ T_{\mathrm{amb}}(t)$", ha="center", va="center", fontsize=9.0, color="#2c3e50")
    ax.text(1.575, 1.66, r"$m \cdot c_p = 41.85\,\mathrm{J\,K^{-1}}$", ha="center", va="center", fontsize=9.0, fontweight="bold", color="#512e5f")

    # Top branch: Sensible Heat Storage
    add_rounded_box(ax, 3.55, 2.88, 3.15, 0.96, "#d6eaf8", "#2e86c1", lw=1.4, r=0.14)
    ax.text(5.125, 3.56, "Sensible Heat Storage", ha="center", va="center", fontsize=9.3, fontweight="bold", color="#1b4f72")
    ax.text(5.125, 3.18, r"$m \cdot c_p \cdot \left(\frac{dT_{\mathrm{surf}}}{dt}\right)$", ha="center", va="center", fontsize=9.5, color="#1a252f")

    # Middle branch: UA_eff Computation
    add_rounded_box(ax, 3.55, 1.42, 3.15, 1.18, "#fef9e7", "#d4ac0d", lw=1.4, r=0.14)
    ax.text(5.125, 2.36, r"$UA_{\mathrm{eff}}$ Computation", ha="center", va="center", fontsize=9.3, fontweight="bold", color="#7d6608")
    ax.text(5.125, 2.01, r"$h A + \varepsilon \sigma A (T_{\mathrm{surf,abs}} + T_{\mathrm{amb,abs}})$", ha="center", va="center", fontsize=8.5, color="#222222")
    ax.text(5.125, 1.68, r"$\times (T_{\mathrm{surf,abs}}^2 + T_{\mathrm{amb,abs}}^2)$", ha="center", va="center", fontsize=8.5, color="#222222")

    # Bottom branch: Boundary Dissipation Flux
    add_rounded_box(ax, 3.55, 0.14, 3.15, 0.96, "#d6eaf8", "#2e86c1", lw=1.4, r=0.14)
    ax.text(5.125, 0.82, "Boundary Dissipation Flux", ha="center", va="center", fontsize=9.3, fontweight="bold", color="#1b4f72")
    ax.text(5.125, 0.44, r"$UA_{\mathrm{eff}}(t) \cdot \left[T_{\mathrm{surf}}(t) - T_{\mathrm{amb}}(t)\right]$", ha="center", va="center", fontsize=9.0, color="#1a252f")

    # Linear Summation
    add_rounded_box(ax, 7.25, 1.50, 1.75, 1.02, "#fdebd0", "#d68910", lw=1.4, r=0.14)
    ax.text(8.125, 2.01, "Linear\nSummation", ha="center", va="center", fontsize=9.3, fontweight="bold", color="#7e5109")

    # Output box
    add_rounded_box(ax, 9.40, 1.50, 2.25, 1.02, "#d4efdf", "#229954", lw=1.4, r=0.14)
    ax.text(10.525, 2.22, "Boundary Calorimetric\nOutput", ha="center", va="center", fontsize=8.2, fontweight="bold", color="#145a32")
    ax.text(10.525, 1.74, r"$\dot{Q}_{\mathrm{Cal}}(t)\ [\mathrm{W}]$", ha="center", va="center", fontsize=9.6, color="#145a32")

    # Connections
    ax.plot([1.575, 1.575], [2.62, 3.36], color="#111111", lw=1.5)
    ax.annotate("", xy=(3.53, 3.36), xytext=(1.575, 3.36), arrowprops=dict(arrowstyle="-|>", color="#111111", lw=1.5))
    ax.annotate("", xy=(3.53, 2.01), xytext=(3.02, 2.01), arrowprops=dict(arrowstyle="-|>", color="#111111", lw=1.5))
    ax.plot([1.575, 1.575], [1.40, 0.62], color="#111111", lw=1.5)
    ax.annotate("", xy=(3.53, 0.62), xytext=(1.575, 0.62), arrowprops=dict(arrowstyle="-|>", color="#111111", lw=1.5))

    ax.annotate("", xy=(5.125, 1.12), xytext=(5.125, 1.40), arrowprops=dict(arrowstyle="-|>", color="#111111", lw=1.5))

    ax.plot([6.72, 8.125], [3.36, 3.36], color="#111111", lw=1.5)
    ax.annotate("", xy=(8.125, 2.54), xytext=(8.125, 3.36), arrowprops=dict(arrowstyle="-|>", color="#111111", lw=1.5))
    ax.plot([6.72, 8.125], [0.62, 0.62], color="#111111", lw=1.5)
    ax.annotate("", xy=(8.125, 1.48), xytext=(8.125, 0.62), arrowprops=dict(arrowstyle="-|>", color="#111111", lw=1.5))
    ax.annotate("", xy=(9.38, 2.01), xytext=(9.02, 2.01), arrowprops=dict(arrowstyle="-|>", color="#111111", lw=1.5))

    save_both(fig, "Fig_07_BF.png")


# ---------------------------------------------------------------------------
# 8. Fig_08_BF.png (Zero-State ECM Topology — Req in [28.4, 162.9] mOhm)
# ---------------------------------------------------------------------------
def make_fig08():
    with mpl.rc_context({"font.family": "serif", "font.serif": ["Times New Roman", "DejaVu Serif"], "mathtext.fontset": "stix"}):
        fig, ax = plt.subplots(figsize=(8.2, 4.3))
        ax.set_xlim(0, 10.2)
        ax.set_ylim(0, 5.2)
        ax.axis("off")

        box = FancyBboxPatch((0.35, 0.25), 6.95, 4.75, boxstyle="round,pad=0.15,rounding_size=0.2",
                             facecolor="#f5f8fc", edgecolor="#1e6bb8", linestyle="--", linewidth=1.8)
        ax.add_patch(box)
        ax.text(0.65, 4.72, "Cell Boundary (Zero-State ECM Topology — NCR18650BF)", fontsize=10.8, color="#1e6bb8", fontweight="bold")

        circle = plt.Circle((1.85, 2.3), 0.52, facecolor="white", edgecolor="black", linewidth=2.0, zorder=3)
        ax.add_patch(circle)
        ax.text(1.85, 2.50, "+", fontsize=13, ha="center", va="center", color="#1e6bb8", fontweight="bold")
        ax.text(1.85, 2.10, "−", fontsize=13, ha="center", va="center", color="#1e6bb8", fontweight="bold")
        ax.text(1.85, 0.72, "Thermodynamic\nOpen-Circuit Potential\n" + r"$U(\mathrm{SOC}, T_{\mathrm{cell}})$",
                fontsize=9.5, ha="center", va="center")

        ax.plot([1.85, 1.85], [2.82, 3.45], color="black", linewidth=2.0)
        ax.plot([1.85, 3.75], [3.45, 3.45], color="black", linewidth=2.0)
        ax.plot([1.85, 1.85], [1.78, 1.35], color="black", linewidth=2.0)
        ax.plot([1.85, 7.45], [1.35, 1.35], color="black", linewidth=2.0)

        ax.annotate("", xy=(3.35, 3.45), xytext=(2.35, 3.45),
                    arrowprops=dict(arrowstyle="->", color="#d62728", lw=2.5))
        ax.text(2.85, 3.82, "Load Current\n" + r"$I(t) > 0$", fontsize=10, color="#d62728", ha="center")

        rx = [3.75, 3.95, 4.15, 4.35, 4.55, 4.75, 4.95, 5.15, 5.35]
        ry = [3.45, 3.75, 3.15, 3.75, 3.15, 3.75, 3.15, 3.45, 3.45]
        ax.plot(rx, ry, color="#1e6bb8", linewidth=2.6)
        ax.plot([5.35, 7.45], [3.45, 3.45], color="black", linewidth=2.0)

        ax.text(4.55, 4.18, "Internal Ohmic Resistance\n" + r"$R_0(\mathrm{SOC}, T_{\mathrm{cell}})$",
                fontsize=10.5, ha="center", va="center", fontweight="bold")
        ax.text(4.55, 2.75, r"($R_{\mathrm{eq}}(\mathrm{SOC}) \in [28.4,\, 162.9]\,\mathrm{m}\Omega$ in $\mathrm{HGR_{ECM}}$)",
                fontsize=9.3, ha="center", va="center", color="#333333")
        ax.annotate("", xy=(3.95, 2.40), xytext=(5.15, 2.40),
                    arrowprops=dict(arrowstyle="->", color="#6a1b9a", lw=1.8))
        ax.text(4.55, 2.08, r"$\Delta V_{\mathrm{ohm}} = I(t)\cdot R_0$", fontsize=10, color="#6a1b9a", ha="center")

        ax.scatter([7.45, 7.45], [3.45, 1.35], s=55, facecolor="white", edgecolor="black", linewidth=2.0, zorder=4)
        ax.text(7.70, 3.45, "+", fontsize=13, va="center", fontweight="bold")
        ax.text(7.70, 1.35, "−", fontsize=13, va="center", fontweight="bold")

        ax.annotate("", xy=(8.20, 3.40), xytext=(8.20, 1.40),
                    arrowprops=dict(arrowstyle="<->", color="#00695c", lw=2.0))
        ax.text(8.42, 2.40, "Terminal Voltage\n" + r"$V_{\mathrm{terminal}}(t) = U - I \cdot R_0$",
                fontsize=10.3, color="#00695c", va="center")

        save_both(fig, "Fig_08_BF.png")


# ---------------------------------------------------------------------------
# 9. Fig_09_BF.png (Empirical ECM Flowchart — [28.4–162.9 mOhm])
# ---------------------------------------------------------------------------
def make_fig09():
    with mpl.rc_context({"font.family": "serif", "font.serif": ["Times New Roman", "DejaVu Serif"], "mathtext.fontset": "stix"}):
        fig, ax = plt.subplots(figsize=(8.6, 1.7))
        ax.set_xlim(0, 10.4)
        ax.set_ylim(0, 2.0)
        ax.axis("off")

        b1 = FancyBboxPatch((0.18, 0.32), 2.55, 1.35, boxstyle="round,pad=0.1,rounding_size=0.12",
                            facecolor="#f7f9f7", edgecolor="#555555", linewidth=1.2)
        b2 = FancyBboxPatch((3.42, 0.32), 3.65, 1.35, boxstyle="round,pad=0.1,rounding_size=0.18",
                            facecolor="#fff6db", edgecolor="#c8a44b", linewidth=1.3)
        b3 = FancyBboxPatch((7.75, 0.32), 2.45, 1.35, boxstyle="round,pad=0.1,rounding_size=0.18",
                            facecolor="#dff0df", edgecolor="#71a871", linewidth=1.3)
        ax.add_patch(b1)
        ax.add_patch(b2)
        ax.add_patch(b3)

        ax.text(1.455, 1.0, "Electrical Telemetry\n" + r"Load current $I(t)$, $\mathrm{SOC}(t)$",
                ha="center", va="center", fontsize=10, fontweight="bold", color="#333333")
        ax.text(5.245, 1.0,
                "Temperature-Invariant Joule Scaling\n"
                + r"$I(t)^2 \cdot R_{\mathrm{eq}}(\mathrm{SOC})$ $[28.4\mathrm{–}162.9\,\mathrm{m}\Omega]$"
                + "\n" + r"($\partial U/\partial T$ and Arrhenius $T$-shift omitted)",
                ha="center", va="center", fontsize=9.4, fontweight="bold", color="#222222")
        ax.text(8.975, 1.0, "Empirical ECM Output\n" + r"$\dot{Q}_{\mathrm{ECM}}(t)$ [W]" + "\n(Direct Joule estimate)",
                ha="center", va="center", fontsize=10, fontweight="bold", color="#1b4d1b")

        ax.annotate("", xy=(3.38, 1.0), xytext=(2.76, 1.0),
                    arrowprops=dict(arrowstyle="-|>", color="black", lw=1.4))
        ax.annotate("", xy=(7.71, 1.0), xytext=(7.11, 1.0),
                    arrowprops=dict(arrowstyle="-|>", color="black", lw=1.4))

        save_both(fig, "Fig_09_BF.png")


if __name__ == "__main__":
    make_fig_workflow()
    make_fig02()
    make_fig03()
    make_fig04()
    make_fig05()
    make_fig06()
    make_fig07()
    make_fig08()
    make_fig09()
    print("All 9 NCR18650BF schematic figures generated cleanly!")
