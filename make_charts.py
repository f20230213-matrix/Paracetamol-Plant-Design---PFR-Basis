"""Generate publication-grade engineering diagnostic charts for the PCTM Plant Manual."""
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

OUT_DIR = r"C:\Users\inbox\.gemini\antigravity\brain\347b71d3-3f22-4d53-8359-ea347678f39b"
R_GAS = 8.314

# Data
GR_T = np.array([0.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0])
GR_C = np.array([7.21, 8.21, 9.44, 10.97, 12.78, 14.90, 17.39])
HO_T = np.array([0.0, 5.0, 10.0, 15.0, 20.0])
HO_C = np.array([8.21, 9.44, 10.97, 12.78, 14.90])

PAP_T = np.array([0, 10, 20, 30, 40, 60, 80, 100], dtype=float)
PAP_C = np.array([11.0, 12.83, 15.75, 18.65, 22.48, 34.75, 73.22, 270.1], dtype=float)

b_gr, a_gr = np.polyfit(GR_T, np.log(GR_C), 1)
b_vh, a_vh = np.polyfit(1.0 / (GR_T + 273.15), np.log(GR_C), 1)
b_ho, a_ho = np.polyfit(HO_T, np.log(HO_C), 1)

# Kurnianto fit
KUR_T = np.array([86.0, 90.0, 108.0])
KUR_K = np.array([0.080, 0.177, 1.414])
SLOPE_K, LNA_K = np.polyfit(1.0 / (KUR_T + 273.15), np.log(KUR_K), 1)
k_kur = lambda T: math.exp(LNA_K + SLOPE_K / (T + 273.15))
kh_ac2o = lambda T: 0.158 * math.exp(-43000.0 / R_GAS * (1.0 / (T + 273.15) - 1.0 / 298.15))

plt.rcParams.update({
    "figure.facecolor": "#0f172a",
    "axes.facecolor": "#111c33",
    "axes.edgecolor": "#334155",
    "axes.labelcolor": "#e2e8f0",
    "text.color": "#e2e8f0",
    "xtick.color": "#94a3b8",
    "ytick.color": "#94a3b8",
    "grid.color": "#1e293b",
    "grid.linewidth": 0.8,
    "font.size": 10,
})

fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8), dpi=160)
fig.subplots_adjust(wspace=0.28, left=0.06, right=0.98, top=0.84, bottom=0.14)
fig.suptitle("PCTM Process Engineering Audit: Key Findings & Redesign Impact",
             fontsize=13.5, fontweight="bold", color="#f8fafc", y=0.95)

# Panel 1: Solubility audit + PAP ceiling
ax = axes[0]
T_grid = np.linspace(0, 100, 200)
ax.plot(T_grid, np.exp(a_ho + b_ho * T_grid), "--", color="#f87171", lw=1.8, label="Handoff extrap. (-5 °C shift)")
ax.plot(T_grid, np.exp(a_gr + b_gr * T_grid), "-", color="#38bdf8", lw=2.0, label="Corr. log-linear (0-30 °C)")
ax.plot(T_grid, np.exp(a_vh + b_vh / (T_grid + 273.15)), ":", color="#a78bfa", lw=2.0, label="Corr. van 't Hoff (ΔH=20.3 kJ/mol)")
ax.scatter(HO_T, HO_C, color="#f87171", marker="x", s=45, zorder=5, label="Handoff pts (shifted)")
ax.scatter(GR_T, GR_C, color="#38bdf8", s=36, zorder=6, label="True G&R 1999 pts")
ax.plot(PAP_T, PAP_C, "-^", color="#fbbf24", lw=1.8, ms=4.5, label="PAP in water (CRC)")
ax.axhline(100, color="#34d399", ls="-.", lw=1.1, alpha=0.8)
ax.text(3, 107, "Case B target c_feed = 100 g/kg", color="#34d399", fontsize=8.2)
ax.set_ylim(0, 190)
ax.set_xlim(0, 102)
ax.set_xlabel("Temperature (°C)")
ax.set_ylabel("Solubility (g / kg water)")
ax.set_title("1. Solubility Audit & PAP Ceiling", fontsize=11, fontweight="bold")
ax.grid(True, alpha=0.6)
ax.legend(fontsize=7.1, loc="upper left", facecolor="#0f172a", edgecolor="#334155")

# Panel 2: Coupled PFR conversion vs T (acetylation + Ac2O hydrolysis)
ax = axes[1]
Ts = np.linspace(86, 120, 40)
for cA0, col, lbl in [
    (0.228, "#f87171", "cA0 = 0.23 M (Case A* dilute)"),
    (0.714, "#38bdf8", "cA0 = 0.71 M (Case B design)"),
    (1.200, "#34d399", "cA0 = 1.20 M (high-conc.)"),
]:
    Xs = []
    for T in Ts:
        k1, kh = k_kur(T), kh_ac2o(T)
        sol = solve_ivp(lambda t, y: [-k1*max(y[0],0)*max(y[1],0), -k1*max(y[0],0)*max(y[1],0)-kh*max(y[1],0)],
                        [0, 15.0], [cA0, 1.25*cA0], rtol=1e-8, atol=1e-11)
        Xs.append((1.0 - sol.y[0, -1]/cA0)*100)
    ax.plot(Ts, Xs, color=col, lw=2.2, label=lbl)
ax.axhline(90, color="#fbbf24", ls="--", lw=1.2)
ax.text(87, 92, "Assumed X = 90% (no hydrolysis)", color="#fbbf24", fontsize=8)
ax.set_ylim(0, 102)
ax.set_xlim(86, 120)
ax.set_xlabel("Reactor Temperature (°C)")
ax.set_ylabel("Max PAP Conversion, X (%)")
ax.set_title("2. Coupled PFR w/ Ac₂O Hydrolysis (M=1.25)", fontsize=11, fontweight="bold")
ax.grid(True, alpha=0.6)
ax.legend(fontsize=7.6, loc="center left", facecolor="#0f172a", edgecolor="#334155")

# Panel 3: Solvent & Evaporation impact
ax = axes[2]
labels = ["Case A\n(Handoff)", "Case A*\n(Corr. G&R99)", "Case B\n(Conc. Hot Aq.)"]
x = np.arange(len(labels))
w = 0.35
water_th = [55.93, 65.21, 20.68]
evap_th  = [50.16, 58.51, 18.48]
b1 = ax.bar(x - w/2, water_th, width=w, color="#38bdf8", label="Total Water Flow (t/h)")
b2 = ax.bar(x + w/2, evap_th, width=w, color="#fb923c", label="MVR Evaporated (t/h)")
for bars in (b1, b2):
    for rect in bars:
        h = rect.get_height()
        ax.text(rect.get_x() + rect.get_width()/2, h + 1.2, f"{h:.1f}", ha="center", va="bottom", fontsize=8.3, color="#f8fafc")
ax.annotate("−68% water\n−68% evap", xy=(2, 21.5), xytext=(1.35, 45),
            arrowprops=dict(arrowstyle="->", color="#34d399", lw=1.4),
            color="#34d399", fontsize=8.3, fontweight="bold", ha="center")
ax.set_xticks(x)
ax.set_xticklabels(labels)
ax.set_ylim(0, 76)
ax.set_ylabel("Flow Rate (t/h)")
ax.set_title("3. Solvent Loop Reduction (2 t/h PCTM)", fontsize=11, fontweight="bold")
ax.grid(True, axis="y", alpha=0.6)
ax.legend(fontsize=7.8, loc="upper right", facecolor="#0f172a", edgecolor="#334155")

fig.savefig(f"{OUT_DIR}\\audit_diagnostics.png", dpi=160)
print("Saved audit_diagnostics.png")
