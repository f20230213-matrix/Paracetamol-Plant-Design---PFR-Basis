"""Engineering audit script: quantifies every error/seam in the handoff document
and evaluates the coupled PFR (acetylation + Ac2O hydrolysis), corrected solubility,
density, heat of reaction, and MVR/crystallizer energy balance.
"""
import math
import numpy as np
from scipy.integrate import solve_ivp
from massbalance import MW, BASE, solve as mb_solve
import solvent_balance as sb

R = 8.314  # J/mol/K

# 1. CORRECTED Granberg & Rasmuson 1999 Table 2 (g PCTM / kg water)
# Handoff had shifted T down by 5 C and discarded 30 C = 17.39!
GR_T = np.array([0.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0])
GR_C = np.array([7.21, 8.21, 9.44, 10.97, 12.78, 14.90, 17.39])
b_gr, a_gr = np.polyfit(GR_T, np.log(GR_C), 1)
# Also van 't Hoff fit: ln(c) = A - B/T(K)
b_vh, a_vh = np.polyfit(1.0 / (GR_T + 273.15), np.log(GR_C), 1)
dH_sol_kJ = -b_vh * R / 1000.0

print("=== 1. SOLUBILITY AUDIT: Granberg & Rasmuson (1999) ===")
print(f"Handoff log-linear fit (0-20 C, SHIFTED -5C): slope = {sb.B_SOL:.5f} /C")
print(f"Corrected log-linear fit (0-30 C):            slope = {b_gr:.5f} /C, R2 = {1 - np.var(np.log(GR_C)-(a_gr+b_gr*GR_T))/np.var(np.log(GR_C)):.6f}")
print(f"Corrected van 't Hoff fit (0-30 C):           dH_sol = {dH_sol_kJ:.2f} kJ/mol, R2 = {1 - np.var(np.log(GR_C)-(a_vh+b_vh/(GR_T+273.15)))/np.var(np.log(GR_C)):.6f}")
for T_ex in [5, 10, 15, 20, 25, 30, 50, 60, 70, 80, 90, 100]:
    c_ll = math.exp(a_gr + b_gr * T_ex)
    c_vh = math.exp(a_vh + b_vh / (T_ex + 273.15))
    c_ho = math.exp(sb.A_SOL + sb.B_SOL * T_ex)
    print(f"  T={T_ex:3d} C | Handoff extrap={c_ho:6.2f} | Corr log-lin={c_ll:6.2f} | Corr van't Hoff={c_vh:6.2f} g/kg")

print("\n=== 1B. IMPACT OF -5 C SHIFT AT T_exit = 20 C, R1 = 60%, R2 = 90% ===")
pctm_made = 2000.0 / 0.96
c_ho_20 = 14.90
c_corr_20 = 12.78
c_corr_5 = 8.21
for label, cs, R1 in [
    ("Handoff (wrong 20 C=14.90), R1=60%", c_ho_20, 0.60),
    ("Corrected (true 20 C=12.78), R1=60%", c_corr_20, 0.60),
    ("Corrected (true 5 C=8.21), R1=60%", c_corr_5, 0.60),
    ("Corrected (true 25 C=14.90), R1=60%", 14.90, 0.60),
]:
    c_feed = cs / (1 - R1)
    W = pctm_made * 1000 / c_feed
    lost = pctm_made * (1 - R1) * (1 - 0.90)
    evap = W - lost * 1000 / cs
    t_vh = 1.0 / ((math.log(c_feed) - a_vh) / b_vh) - 273.15
    t_ll = (math.log(c_feed) - a_gr) / b_gr
    print(f"  {label:38s} | c_feed={c_feed:5.2f} | W={W/1000:5.2f} t/h | evap={evap/1000:5.2f} t/h | T_min(ll/vH)={t_ll:4.1f}/{t_vh:4.1f} C")

# 2. PAP SOLUBILITY IN WATER (CRC / chemister.ru)
PAP_T = np.array([0, 10, 20, 30, 40, 60, 80, 100], dtype=float)
PAP_C = np.array([11.0, 12.83, 15.75, 18.65, 22.48, 34.75, 73.22, 270.1], dtype=float)
print("\n=== 2. PAP SOLUBILITY CHECK ===")
print("  PAP at 80 C = 73.22 g/kg (0.671 mol/kg); at 100 C = 270.1 g/kg (2.475 mol/kg)")
print(f"  To achieve c_feed_PCTM = 100 g/kg (assuming S=0.98, X=0.90): PAP_in needed = {100/151.16/(0.90*0.98)*109.13:.1f} g/kg -> OK > 83 C")
print(f"  To achieve c_feed_PCTM = 120 g/kg (assuming S=0.98, X=0.90): PAP_in needed = {120/151.16/(0.90*0.98)*109.13:.1f} g/kg -> needs ~88-90 C")

# 3. COUPLING BUG IN SOLVENT_BALANCE.PY
print("\n=== 3. R1 / overall_rec DECOUPLING BUG IN HANDOFF ===")
for R1 in [0.50, 0.60, 0.70, 0.80, 0.88]:
    R2 = 0.90
    rec_true = 1 - (1 - R1) * (1 - R2)
    pctm_ho = 2000.0 / 0.96
    pctm_true = 2000.0 / rec_true
    print(f"  R1={R1*100:4.0f}% | rec_true={rec_true*100:5.2f}% | Handoff pctm={pctm_ho:7.2f} kg/h | Coupled pctm={pctm_true:7.2f} kg/h | delta={pctm_true-pctm_ho:+6.2f} kg/h")

# 4. KINETICS AUDIT: KURNIANTO + Ac2O HYDROLYSIS
# Kurnianto 2021 (L/mol/min)
k1_fit = sb.k_kur
def kh_lit(T_C, kh25=0.158, Ea_kJ=43.0):
    """Pseudo-first-order hydrolysis rate constant of Ac2O in excess water (min-1).
    Benchmark: Levenspiel / Rivett & Sidgwick: kh(25 C) = 0.158 min-1; Ea = 43 kJ/mol.
    """
    return kh25 * math.exp(-Ea_kJ * 1000 / R * (1 / (T_C + 273.15) - 1 / 298.15))

# Also check Jiang & Ni (2018) pseudo-first-order in AcOH/water (min-1)
JN_T = np.array([323.0, 333.0, 343.0, 353.0])
JN_K = np.array([0.61, 0.94, 1.41, 1.99])
b_jn, a_jn = np.polyfit(1.0 / JN_T, np.log(JN_K), 1)
print("\n=== 4. KINETICS & COUPLED ACETYLATION VS HYDROLYSIS AUDIT ===")
print(f"Kurnianto fit: Ea = {sb.EA_FIT:.2f} kJ/mol; A = {math.exp(sb.LNA_K):.3e} L/mol/min (paper misprint: 7.7e9)")
print(f"Kurnianto k(90 C): fit={k1_fit(90):.4f} vs paper=0.177 (err={(k1_fit(90)/0.177-1)*100:+.1f}%)")
print(f"Jiang & Ni fit (AcOH/water, <=5 min): Ea = {-b_jn*R/1000:.2f} kJ/mol; k(80 C)={JN_K[-1]:.2f} /min")
print("\nRate ratio r_acetyl / r_hyd = (k1 * c_PAP) / kh at c_PAP = 0.28 mol/L (handoff) vs 1.0 mol/L (conc.):")
print(f"{'T C':>5} {'k1(L/m/min)':>12} {'kh(1/min)':>11} {'Ratio@0.28M':>12} {'Ratio@0.8M':>12} {'Ratio@1.2M':>12} {'P_sat(bar)':>11}")
for T in [86, 90, 100, 108, 115, 120]:
    k1 = k1_fit(T)
    kh = kh_lit(T)
    # Antoine for pure water (mmHg -> bar)
    Psat_bar = 10**(8.07131 - 1730.63 / (233.426 + T)) * 1.33322e-3 if T <= 100 else 10**(8.14019 - 1810.94 / (244.485 + T)) * 1.33322e-3
    print(f"{T:5d} {k1:12.4f} {kh:11.3f} {k1*0.28/kh:12.3f} {k1*0.80/kh:12.3f} {k1*1.20/kh:12.3f} {Psat_bar:11.2f}")

def run_coupled_pfr(T_C, cA0, M, tau_min=None, target_X=0.90, kh25=0.158, Ea_h=43.0, side_frac=0.02):
    """Coupled isothermal PFR:
      PAP + Ac2O -> PCTM + AcOH       (r1 = k1 * cA * cB)
      Ac2O + H2O -> 2 AcOH            (r2 = kh * cB)
    Returns final X_PAP, X_Ac2O, pctm_yield, hyd_frac_of_Ac2O_fed, tau_min.
    """
    k1 = k1_fit(T_C)
    kh = kh_lit(T_C, kh25, Ea_h)
    def rhs(t, y):
        cA, cB, cP, cH = y
        r1 = k1 * max(cA, 0) * max(cB, 0)
        r2 = kh * max(cB, 0)
        return [-r1, -r1 - r2, (1 - side_frac) * r1, r1 + 2 * r2]
    y0 = [cA0, M * cA0, 0.0, 0.0]
    t_end = tau_min if tau_min is not None else 60.0
    sol = solve_ivp(rhs, [0, t_end], y0, max_step=min(0.05, t_end/200), rtol=1e-9, atol=1e-12)
    cA, cB, cP, cH = sol.y[:, -1]
    X_A = 1 - cA / cA0
    X_B = 1 - cB / (M * cA0)
    ac2o_hyd = (M * cA0 - cB - (cA0 - cA)) / (M * cA0)
    return dict(X_A=X_A, X_B=X_B, cP=cP, cH=cH, ac2o_hyd=ac2o_hyd, t_end=t_end,
                t_arr=sol.t, X_arr=1 - sol.y[0]/cA0)

print("\n=== 5. COUPLED PFR RESULTS (single-inlet Ac2O, aqueous) ===")
cases = [
    ("Handoff base 90 C, cA0=0.28, M=1.2", 90, 0.28, 1.2, 107.1),
    ("Handoff base 108 C, cA0=0.28, M=1.2", 108, 0.28, 1.2, 11.3),
    ("Handoff 108 C, cA0=0.28, M=5.0", 108, 0.28, 5.0, 1.5),
    ("Conc. 108 C, cA0=0.80, M=1.5", 108, 0.80, 1.5, 5.0),
    ("Conc. 108 C, cA0=0.80, M=2.5", 108, 0.80, 2.5, 2.0),
    ("Conc. 108 C, cA0=1.00, M=2.0", 108, 1.00, 2.0, 2.0),
    ("Conc. 115 C, cA0=0.80, M=1.5", 115, 0.80, 1.5, 2.0),
    ("Conc. 115 C, cA0=0.80, M=2.0", 115, 0.80, 2.0, 2.0),
    ("Conc. 115 C, cA0=1.00, M=1.8", 115, 1.00, 1.8, 2.0),
    ("Conc. 120 C, cA0=0.80, M=1.5", 120, 0.80, 1.5, 1.5),
    ("Conc. 120 C, cA0=1.00, M=1.5", 120, 1.00, 1.5, 1.5),
]
print(f"{'Case':38s} {'X_PAP':>7} {'X_Ac2O':>7} {'Hyd/Fed':>8} {'Ac2O/PAP_rxn':>13}")
for name, T, cA0, M, tau in cases:
    res = run_coupled_pfr(T, cA0, M, tau_min=tau)
    print(f"{name:38s} {res['X_A']:7.3f} {res['X_B']:7.3f} {res['ac2o_hyd']:8.3f} {res['X_B']*M/max(res['X_A'],1e-9):13.2f}")

# Check sensitivity to kh25 (0.06 to 0.17 min-1 reported range)
print("\n=== 5B. SENSITIVITY TO kh(25 C) RANGE (0.06 - 0.17 min-1) at 108 C, cA0=0.80, M=2.0, tau=3 min ===")
for kh25 in [0.06, 0.10, 0.158, 0.17]:
    res = run_coupled_pfr(108, 0.80, 2.0, tau_min=3.0, kh25=kh25)
    print(f"  kh25={kh25:.3f} -> kh(108 C)={kh_lit(108, kh25):.2f} /min | X_PAP={res['X_A']:.3f} | Hyd/Fed={res['ac2o_hyd']:.3f}")

# 6. HEAT OF REACTION & ADIABATIC TEMP RISE
dH_acet = (-410.4 + -483.52) - (-190.6 + -625.0)  # kJ/mol, solid/liq std state (NIST/lit)
dH_hyd = 2 * (-483.52) - (-625.0 + -285.83)        # kJ/mol, liq std state (NIST)
print("\n=== 6. THERMOCHEMISTRY & ADIABATIC TEMP RISE ===")
print(f"  dH_acetylation (NIST/lit cr I, liq): {dH_acet:.2f} kJ/mol")
print(f"  dH_hydrolysis  (NIST liq):           {dH_hyd:.2f} kJ/mol (flow calorimetry: -60.8 kJ/mol)")
# Handoff dilute case (W = 55928 kg/h, PAP_in = 15.626 kmol/h, X=0.9, M=1.2)
Cp_w = 4.184  # kJ/kg/K
Q_acet_ho = 15.626 * 0.90 * (-dH_acet) * 1000 / 3600  # kW
Q_hyd_ho = 15.626 * (1.2 - 0.90) * 60.8 * 1000 / 3600
dT_ad_ho = (Q_acet_ho + Q_hyd_ho) * 3600 / (55928 * Cp_w)
print(f"  Handoff dilute (55.9 t/h): Q_acet={Q_acet_ho:.0f} kW, Q_hyd(leftover)={Q_hyd_ho:.0f} kW, dT_ad={dT_ad_ho:.1f} C")
# Concentrated case (cA0=0.8 mol/L, ~19.5 t/h water)
W_conc = 15.626 / 0.80 * 1000 * 0.955  # kg/h rough
Q_acet_c = 15.626 * 0.90 * (-dH_acet) * 1000 / 3600
Q_hyd_c = 15.626 * 0.50 * 60.8 * 1000 / 3600
dT_ad_c = (Q_acet_c + Q_hyd_c) * 3600 / (W_conc * Cp_w)
print(f"  Conc. (cA0=0.8, M=1.4, ~18.7 t/h): Q_acet={Q_acet_c:.0f} kW, Q_hyd={Q_hyd_c:.0f} kW, dT_ad={dT_ad_c:.1f} C")
# DENSITY CHECK
print("\n=== 7. LIQUID WATER DENSITY CORRECTION ===")
for T_C, rho in [(20, 0.9982), (50, 0.9881), (86, 0.9680), (90, 0.9653), (100, 0.9584), (108, 0.9524), (115, 0.9469)]:
    print(f"  T={T_C:3d} C: rho={rho:.4f} kg/L -> Q increase vs rho=1.0: {(1/rho-1)*100:+.2f}%")
