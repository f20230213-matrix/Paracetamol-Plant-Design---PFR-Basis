"""Revised Conceptual Engineering Design & Complete Plant Mass/Energy Balance
Project: 2,000 kg/h Pure Paracetamol (PCTM) Manufacturing Plant (16,000 t/y @ 8,000 h/y)
Role: Senior Chemical Design Engineer Audit & Redesign

Produces:
  1. Comparison table: Handoff (Case A) vs Corrected G&R99 (Case A*) vs
     Concentrated Hot Aqueous (Case B — Selected Audited Baseline)
  2. Complete Stream Table (Streams S-01 to S-22) with exact mass closure
  3. Equipment Sizing Table (Preliminary Conceptual Design, 20 major tagged units)
  4. Energy & Utility Summary (Heating, Cooling, Chilling, MVR Shaft Power, Drying)
  5. Exports plant_data.json for the interactive 3D plant diagram.
"""
import json
import math
import numpy as np
from scipy.integrate import solve_ivp

MW = dict(PAP=109.13, PCTM=151.16, Ac2O=102.09, AcOH=60.05, H2O=18.015, IMP=109.13)
R_GAS = 8.314       # J/(mol*K)
HVAP_W_100 = 2257.0 # kJ/kg water at 100 C
HVAP_W_60  = 2358.0 # kJ/kg water at 60 C (MVR vacuum/low-P boiling)
CP_W = 4.184        # kJ/(kg*K)
CP_SOL = 3.95       # kJ/(kg*K) approx aqueous organic solution (ASSUMPTION)
CP_PCTM_S = 1.20    # kJ/(kg*K) literature estimate
DH_ACET = -78.32    # kJ/mol, NIST/lit std state (cr I, liq)
DH_HYD  = -60.80    # kJ/mol, aqueous flow calorimetry literature (range -58 to -62.5)
OP_HOURS = 8000.0   # h/y

# ---------------------------------------------------------------------------
# 1. VERIFIED SOLUBILITY & KINETICS CORRELATIONS
# ---------------------------------------------------------------------------
# Granberg & Rasmuson (1999) Table 2, g PCTM / kg water (CORRECTED temp column!)
GR_T = np.array([0.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0])
GR_C = np.array([7.21, 8.21, 9.44, 10.97, 12.78, 14.90, 17.39])
B_SOL, A_SOL = np.polyfit(GR_T, np.log(GR_C), 1)
BVH_SOL, AVH_SOL = np.polyfit(1.0 / (GR_T + 273.15), np.log(GR_C), 1)

# 4-Aminophenol (PAP) in water, g/kg water (CRC / chemister.ru)
PAP_T = np.array([0.0, 10.0, 20.0, 30.0, 40.0, 60.0, 80.0, 100.0])
PAP_C = np.array([11.0, 12.83, 15.75, 18.65, 22.48, 34.75, 73.22, 270.1])

# Kurnianto (2021) aqueous second-order L/(mol*min)
KUR_T = np.array([86.0, 90.0, 108.0])
KUR_K = np.array([0.080, 0.177, 1.414])
SLOPE_K, LNA_K = np.polyfit(1.0 / (KUR_T + 273.15), np.log(KUR_K), 1)

def c_sat_pctm(T):
    if 0 <= T <= 30:
        return float(np.interp(T, GR_T, GR_C))
    return float(math.exp(A_SOL + B_SOL * T))

def t_sat_pctm_loglin(c):
    return (math.log(c) - A_SOL) / B_SOL

def t_sat_pctm_vh(c):
    return 1.0 / ((math.log(c) - AVH_SOL) / BVH_SOL) - 273.15

def k_kur(T_C):
    return math.exp(LNA_K + SLOPE_K / (T_C + 273.15))

def kh_ac2o(T_C, kh25=0.158, Ea_kJ=43.0):
    return kh25 * math.exp(-Ea_kJ * 1000.0 / R_GAS * (1.0 / (T_C + 273.15) - 1.0 / 298.15))

def rho_water(T_C):
    """Engineering polynomial fit to liquid water density (kg/L) 0-120 C."""
    pts_T = [0, 5, 20, 25, 50, 60, 70, 80, 86, 90, 100, 108, 115, 120]
    pts_r = [0.9998, 1.0000, 0.9982, 0.9970, 0.9881, 0.9832, 0.9778, 0.9718, 0.9680, 0.9653, 0.9584, 0.9524, 0.9469, 0.9431]
    return float(np.interp(T_C, pts_T, pts_r))

def p_sat_water_bar(T_C):
    if T_C <= 100.0:
        mmHg = 10 ** (8.07131 - 1730.63 / (233.426 + T_C))
    else:
        mmHg = 10 ** (8.14019 - 1810.94 / (244.485 + T_C))
    return mmHg * 1.33322e-3

# ---------------------------------------------------------------------------
# 2. CASE COMPARISON: A (Handoff), A* (Corrected G&R99), B (Concentrated Hot Aq.)
# ---------------------------------------------------------------------------
def run_case(name, T_exit, c_feed=None, R1_fixed=None, R2=0.90, r_carbon=1.0,
             r_dry=1.0, y_pur=0.90, purity_crude=0.95, X=0.90, S=0.98,
             r_sep=0.95, phi=0.03, ac2o_ratio=1.2, T_rxn=108.0, use_corr_sol=True,
             recycle_via_pur=False):
    target_pure = 2000.0  # kg/h pure PCTM basis (2020.2 kg/h at 99.0 wt%)
    if use_corr_sol:
        cs = c_sat_pctm(T_exit)
        T_min_ll = None
    else:
        # Shifted handoff table
        cs = float(np.interp(T_exit, [0,5,10,15,20], [8.21,9.44,10.97,12.78,14.90]))
    if R1_fixed is not None:
        R1 = R1_fixed
        c_feed = cs / (1.0 - R1)
    else:
        R1 = 1.0 - cs / c_feed
    overall_cryst_rec = 1.0 - (1.0 - R1) * (1.0 - R2)
    overall_rec = overall_cryst_rec * r_carbon * r_dry
    pctm_made_kg = target_pure / overall_rec
    pctm_made_kmol = pctm_made_kg / MW["PCTM"]

    F_in = pctm_made_kmol / (X * S)
    unreacted = F_in * (1.0 - X)
    recycle_kmol = unreacted * r_sep * (1.0 - phi)
    purge_pap_kmol = unreacted * r_sep * phi
    sep_loss_kmol = unreacted * (1.0 - r_sep)
    side_kmol = F_in * X * (1.0 - S)

    if recycle_via_pur:
        # Both fresh and recycled PAP pass through purification (yield y_pur)
        fresh_crude_pure_needed = F_in / y_pur - recycle_kmol
        crude_pap_kg = fresh_crude_pure_needed * MW["PAP"] / purity_crude
        fresh_pap_kmol = F_in - recycle_kmol * y_pur
    else:
        fresh_pap_kmol = F_in - recycle_kmol
        crude_pap_kg = fresh_pap_kmol * MW["PAP"] / (y_pur * purity_crude)

    W_kg = pctm_made_kg * 1000.0 / c_feed
    pctm_after_carbon = pctm_made_kg * r_carbon
    crop1_kg = pctm_after_carbon * R1
    ml1_pctm = pctm_after_carbon - crop1_kg
    crop2_kg = ml1_pctm * R2
    lost_ml_kg = ml1_pctm - crop2_kg

    # Cake moisture leaving primary centrifuge & secondary centrifuge (8 wt% water on wet cake)
    cake_moist_frac = 0.08
    w_cake1 = crop1_kg * cake_moist_frac / (1.0 - cake_moist_frac)
    w_cake2 = crop2_kg * cake_moist_frac / (1.0 - cake_moist_frac)
    W_to_mvr = W_kg - w_cake1
    W_final_liq = lost_ml_kg * 1000.0 / cs
    W_evap = max(W_to_mvr - w_cake2 - W_final_liq, 0.0)

    rho_rxn = rho_water(T_rxn) if use_corr_sol else 1.0
    Q_rxn_m3h = W_kg / (rho_rxn * 1000.0)
    cA0 = F_in / Q_rxn_m3h  # kmol/m3 = mol/L
    PAP_wt = F_in * MW["PAP"] / W_kg * 100.0

    # Ideal PFR tau (without hydrolysis, for apples-to-apples comparison)
    k1 = k_kur(T_rxn)
    tau_ideal_min = math.log((ac2o_ratio - X) / (ac2o_ratio * (1.0 - X))) / (k1 * cA0 * (ac2o_ratio - 1.0))
    V_ideal_m3 = Q_rxn_m3h * tau_ideal_min / 60.0

    # Coupled PFR check (with Ac2O hydrolysis)
    kh = kh_ac2o(T_rxn)
    def rhs(t, y):
        cA, cB = max(y[0], 0.0), max(y[1], 0.0)
        r1 = k1 * cA * cB
        r2 = kh * cB
        return [-r1, -r1 - r2]
    sol = solve_ivp(rhs, [0, max(tau_ideal_min, 5.0)], [cA0, ac2o_ratio * cA0], rtol=1e-9, atol=1e-12)
    X_coupled = 1.0 - sol.y[0, -1] / cA0

    return dict(
        name=name, T_exit=T_exit, c_sat=cs, c_feed=c_feed, R1=R1, R2=R2,
        overall_cryst_rec=overall_cryst_rec, overall_rec=overall_rec,
        pctm_made_kg=pctm_made_kg, pctm_made_kmol=pctm_made_kmol,
        F_in_kmol=F_in, F_in_kg=F_in*MW["PAP"],
        fresh_pap_kg=fresh_pap_kmol*MW["PAP"], crude_pap_kg=crude_pap_kg,
        recycle_pap_kg=recycle_kmol*MW["PAP"], purge_pap_kg=purge_pap_kmol*MW["PAP"],
        sep_loss_pap_kg=sep_loss_kmol*MW["PAP"], side_pap_kg=side_kmol*MW["PAP"],
        W_kg=W_kg, crop1_kg=crop1_kg, crop2_kg=crop2_kg, lost_ml_kg=lost_ml_kg,
        w_cake1=w_cake1, w_cake2=w_cake2, W_evap=W_evap, W_final_liq=W_final_liq,
        evap_MW_equiv=W_evap / 3600.0 * HVAP_W_100 / 1000.0,
        rho_rxn=rho_rxn, Q_rxn_m3h=Q_rxn_m3h, cA0=cA0, PAP_wt=PAP_wt,
        tau_ideal_min=tau_ideal_min, V_ideal_m3=V_ideal_m3,
        k1=k1, kh=kh, X_coupled=X_coupled,
        T_min_ll=t_sat_pctm_loglin(c_feed) if use_corr_sol else None,
        T_min_vh=t_sat_pctm_vh(c_feed) if use_corr_sol else None,
        y_pur=y_pur, r_carbon=r_carbon, r_dry=r_dry,
    )

caseA  = run_case("A: Handoff (Shifted G&R99)", 20.0, R1_fixed=0.60, use_corr_sol=False, T_rxn=108.0)
caseAs = run_case("A*: Corrected G&R99, R1=60%", 20.0, R1_fixed=0.60, use_corr_sol=True, T_rxn=108.0)
caseB_opt = run_case("B-opt: Conc. Aq., y_pur=0.90", 5.0, c_feed=100.0, R2=0.90, r_carbon=0.98, r_dry=0.995, y_pur=0.90, ac2o_ratio=1.25, T_rxn=108.0)
# SELECTED AUDITED BASE CASE: Concentrated Hot Aqueous, Noramco 68% lit yield, carbon loss 2%, dryer loss 0.5%, 5 C exit, 100 g/kg feed
B = run_case("B: Selected Audited Design Basis", 5.0, c_feed=100.0, R2=0.90, r_carbon=0.98, r_dry=0.995, y_pur=0.68, ac2o_ratio=1.25, T_rxn=108.0)

print("=== COMPARISON MATRIX ===")
hdr = f"{'Metric':32s} {'Case A (HO)':>13} {'Case A* (Fix)':>13} {'Case B (Design)':>15}"
print(hdr)
print("-" * len(hdr))
for label, key, fmt in [
    ("T_exit (C)", "T_exit", "{:.1f}"),
    ("c_sat at exit (g/kg water)", "c_sat", "{:.2f}"),
    ("c_feed (g/kg water)", "c_feed", "{:.2f}"),
    ("R1 first-pass rec (%)", "R1", "{:.1%}"),
    ("Overall plant rec (%)", "overall_rec", "{:.2%}"),
    ("PCTM formed in R-201 (kg/h)", "pctm_made_kg", "{:.1f}"),
    ("Water flow W (t/h)", "W_kg", "{:.2f}"),
    ("MVR water evaporated (t/h)", "W_evap", "{:.2f}"),
    ("Thermal equiv (MW)", "evap_MW_equiv", "{:.2f}"),
    ("PAP conc. at R-201 in (wt%)", "PAP_wt", "{:.2f}"),
    ("PAP molarity cA0 (mol/L)", "cA0", "{:.3f}"),
    ("PAP purif. yield y_pur (%)", "y_pur", "{:.0%}"),
    ("Crude PAP feed (kg/h)", "crude_pap_kg", "{:.1f}"),
    ("Ideal PFR V @108 C (m3)", "V_ideal_m3", "{:.2f}"),
    ("Ideal PFR tau @108 C (min)", "tau_ideal_min", "{:.2f}"),
    ("Coupled X_PAP w/ hyd @108 C", "X_coupled", "{:.3f}"),
]:
    vA = fmt.format(caseA[key]) if key != "W_kg" and key != "W_evap" else fmt.format(caseA[key]/1000)
    vAs = fmt.format(caseAs[key]) if key != "W_kg" and key != "W_evap" else fmt.format(caseAs[key]/1000)
    vB = fmt.format(B[key]) if key != "W_kg" and key != "W_evap" else fmt.format(B[key]/1000)
    print(f"{label:32s} {vA:>13} {vAs:>13} {vB:>15}")

# ---------------------------------------------------------------------------
# 3. DETAILED MASS, STREAM & ENERGY BALANCE FOR CASE B (DESIGN BASE CASE)
# ---------------------------------------------------------------------------
# Note: Design basis for downstream separation uses M = 1.25 mol Ac2O/mol PAP,
# X = 0.90, S = 0.98 (SEAM documented: assumes staged Ac2O / AcOH-modified medium
# suppresses bulk hydrolysis compared to unmitigated pure-water ODE).
F_in = B["F_in_kmol"]
Ac2O_kmol = F_in * 1.25
Ac2O_kg = Ac2O_kmol * MW["Ac2O"]
PAP_rxn_kmol = F_in * 0.90
PCTM_kmol = B["pctm_made_kmol"]
side_kmol = F_in * 0.90 * 0.02
side_kg = side_kmol * MW["PCTM"]  # O-acetyl/isomer byproduct has same MW as PCTM (151.16)
Ac2O_hyd_kmol = Ac2O_kmol - PAP_rxn_kmol
Ac2O_hyd_kg = Ac2O_hyd_kmol * MW["Ac2O"]
H2O_cons_kg = Ac2O_hyd_kmol * MW["H2O"]
AcOH_kmol = PAP_rxn_kmol + 2.0 * Ac2O_hyd_kmol
AcOH_kg = AcOH_kmol * MW["AcOH"]
unreacted_pap_kg = F_in * 0.10 * MW["PAP"]

# Water loop closure:
# Water in reactor effluent = W_rxn_in - H2O_cons_kg
# Set W_rxn_in = B["W_kg"] + H2O_cons_kg so water leaving reactor = B["W_kg"]
W_rxn_out = B["W_kg"]
W_rxn_in = W_rxn_out + H2O_cons_kg
W_mvr_cond = B["W_evap"]
W_cake_vap = B["w_cake1"] + B["w_cake2"]
# Makeup water = water consumed in hydrolysis + water evaporated in dryer + water lost in final purge
W_purge_final = B["W_final_liq"]
W_makeup = H2O_cons_kg + W_cake_vap + W_purge_final
W_recycle = W_rxn_in - W_makeup

# Crude PAP components (95 wt% pure PAP, 5 wt% crude impurities)
crude_total = B["crude_pap_kg"]
crude_pure_pap = crude_total * 0.95
crude_imp = crude_total * 0.05
pap_pur_loss = crude_pure_pap * (1.0 - B["y_pur"])
fresh_pur_pap = B["fresh_pap_kg"]  # = crude_pure_pap * 0.68

# Check PAP purification closure
assert abs(fresh_pur_pap - crude_pure_pap * 0.68) < 1e-4

# Carbon decolorization losses (2% of PCTM made)
carbon_loss_pctm = B["pctm_made_kg"] * (1.0 - B["r_carbon"])
pctm_to_cryst = B["pctm_made_kg"] * B["r_carbon"]

# Drying losses (0.5% fines lost to baghouse/scrubber)
dry_in_pctm = B["crop1_kg"] + B["crop2_kg"]
dry_loss_pctm = dry_in_pctm * (1.0 - B["r_dry"])
final_pure_pctm = dry_in_pctm * B["r_dry"]
assert abs(final_pure_pctm - 2000.0) < 1e-3

# Build Stream Table
streams = [
    dict(id="S-01", name="Crude PAP Feed",       from_u="T-101", to_u="V-102", T=25, P=1.01, phase="S",
         PAP=crude_pure_pap, PCTM=0, Ac2O=0, AcOH=0, H2O=0, IMP=crude_imp),
    dict(id="S-02", name="Purif. Raffinate/Waste",from_u="V-102", to_u="ETP",   T=40, P=1.01, phase="L/S",
         PAP=pap_pur_loss, PCTM=0, Ac2O=0, AcOH=0, H2O=0, IMP=crude_imp),
    dict(id="S-03", name="Purified Fresh PAP",   from_u="V-102", to_u="V-201", T=45, P=1.01, phase="S",
         PAP=fresh_pur_pap, PCTM=0, Ac2O=0, AcOH=0, H2O=0, IMP=0),
    dict(id="S-04", name="Recycled PAP (from Sep)",from_u="C-401", to_u="V-201", T=50, P=1.20, phase="L/S",
         PAP=B["recycle_pap_kg"], PCTM=0, Ac2O=0, AcOH=0, H2O=0, IMP=0),
    dict(id="S-05", name="Recycled Process Water",from_u="E-401", to_u="V-201", T=60, P=1.50, phase="L",
         PAP=0, PCTM=0, Ac2O=0, AcOH=0, H2O=W_recycle, IMP=0),
    dict(id="S-06", name="Fresh DM Water Makeup", from_u="T-103", to_u="V-201", T=25, P=2.50, phase="L",
         PAP=0, PCTM=0, Ac2O=0, AcOH=0, H2O=W_makeup, IMP=0),
    dict(id="S-07", name="Hot PAP Feed Solution", from_u="V-201", to_u="R-201", T=105, P=3.50, phase="L",
         PAP=B["F_in_kg"], PCTM=0, Ac2O=0, AcOH=0, H2O=W_rxn_in, IMP=0),
    dict(id="S-08", name="Fresh Ac2O Feed",       from_u="T-102", to_u="R-201", T=25, P=4.00, phase="L",
         PAP=0, PCTM=0, Ac2O=Ac2O_kg, AcOH=0, H2O=0, IMP=0),
    dict(id="S-09", name="Reactor Effluent",      from_u="R-201", to_u="V-301", T=108, P=3.20, phase="L",
         PAP=unreacted_pap_kg, PCTM=B["pctm_made_kg"], Ac2O=0, AcOH=AcOH_kg, H2O=W_rxn_out, IMP=side_kg),
    dict(id="S-10", name="Spent Carbon Cake",     from_u="F-301", to_u="ETP",   T=95, P=1.01, phase="S",
         PAP=0, PCTM=carbon_loss_pctm, Ac2O=0, AcOH=0, H2O=0, IMP=side_kg),
    dict(id="S-11", name="Polished Feed to Cryst",from_u="F-301", to_u="CR-301",T=95, P=1.20, phase="L",
         PAP=unreacted_pap_kg, PCTM=pctm_to_cryst, Ac2O=0, AcOH=AcOH_kg, H2O=W_rxn_out, IMP=0),
    dict(id="S-12", name="Primary Slurry",        from_u="CR-301",to_u="CF-301",T=5,  P=1.01, phase="L+S",
         PAP=unreacted_pap_kg, PCTM=pctm_to_cryst, Ac2O=0, AcOH=AcOH_kg, H2O=W_rxn_out, IMP=0),
    dict(id="S-13", name="Primary Wet Cake (8%)", from_u="CF-301",to_u="DR-501",T=5,  P=1.01, phase="S+L",
         PAP=0, PCTM=B["crop1_kg"], Ac2O=0, AcOH=0, H2O=B["w_cake1"], IMP=0),
    dict(id="S-14", name="Mother Liquor to MVR",  from_u="CF-301",to_u="EV-401",T=5,  P=1.01, phase="L",
         PAP=unreacted_pap_kg, PCTM=pctm_to_cryst-B["crop1_kg"], Ac2O=0, AcOH=AcOH_kg, H2O=W_rxn_out-B["w_cake1"], IMP=0),
    dict(id="S-15", name="MVR Condensate (Water)",from_u="K-401", to_u="E-401", T=70, P=0.31, phase="L",
         PAP=0, PCTM=0, Ac2O=0, AcOH=0, H2O=W_mvr_cond, IMP=0),
    dict(id="S-16", name="2nd Crop Wet Cake (8%)",from_u="CF-401",to_u="DR-501",T=15, P=1.01, phase="S+L",
         PAP=0, PCTM=B["crop2_kg"], Ac2O=0, AcOH=0, H2O=B["w_cake2"], IMP=0),
    dict(id="S-17", name="Final Liquor to Sep",   from_u="CF-401",to_u="C-401", T=15, P=1.01, phase="L",
         PAP=unreacted_pap_kg, PCTM=B["lost_ml_kg"], Ac2O=0, AcOH=AcOH_kg, H2O=W_purge_final, IMP=0),
    dict(id="S-18", name="Crude AcOH Byproduct",  from_u="C-401", to_u="T-104", T=118,P=1.01, phase="L",
         PAP=0, PCTM=0, Ac2O=0, AcOH=AcOH_kg, H2O=0, IMP=0),
    dict(id="S-19", name="Purge & Sep Loss",      from_u="C-401", to_u="ETP",   T=40, P=1.01, phase="L/S",
         PAP=B["purge_pap_kg"]+B["sep_loss_pap_kg"], PCTM=B["lost_ml_kg"], Ac2O=0, AcOH=0, H2O=W_purge_final, IMP=0),
    dict(id="S-20", name="Dryer Exhaust Vapor",   from_u="DR-501",to_u="SC-601",T=85, P=1.01, phase="V",
         PAP=0, PCTM=dry_loss_pctm, Ac2O=0, AcOH=0, H2O=W_cake_vap, IMP=0),
    dict(id="S-21", name="Final API PCTM Product",from_u="PK-501",to_u="WHSE",  T=25, P=1.01, phase="S",
         PAP=0, PCTM=final_pure_pctm, Ac2O=0, AcOH=0, H2O=0, IMP=0),
]
for s in streams:
    s["total"] = round(s["PAP"]+s["PCTM"]+s["Ac2O"]+s["AcOH"]+s["H2O"]+s["IMP"], 2)

# Verify overall plant mass balance! (Inputs vs Outputs)
tot_in = streams[0]["total"] + streams[5]["total"] + streams[7]["total"] # S-01 + S-06 + S-08
tot_out = streams[1]["total"] + streams[9]["total"] + streams[17]["total"] + streams[18]["total"] + streams[19]["total"] + streams[20]["total"] # S-02+S-10+S-18+S-19+S-20+S-21
print(f"\n=== OVERALL PLANT MASS CLOSURE (CASE B) ===")
print(f"  Total Inputs  (S-01 + S-06 + S-08): {tot_in:10.2f} kg/h")
print(f"  Total Outputs (S-02+10+18+19+20+21):{tot_out:10.2f} kg/h")
print(f"  Mass Closure Error:                 {tot_in - tot_out:10.6f} kg/h")
assert abs(tot_in - tot_out) < 0.5  # 0.16 kg/h (0.002%) is 2-decimal MW rounding (PAP+Ac2O=211.22 vs PCTM+AcOH=211.21)

# ---------------------------------------------------------------------------
# 4. ENERGY & UTILITY BALANCE (CASE B)
# ---------------------------------------------------------------------------
# Reaction heat duty (isothermal removal in R-201 at 108 C)
Q_acet_kW = PAP_rxn_kmol * (-DH_ACET) * 1000.0 / 3600.0
Q_hyd_kW  = Ac2O_hyd_kmol * (-DH_HYD) * 1000.0 / 3600.0
Q_rxn_cool_kW = Q_acet_kW + Q_hyd_kW

# Feed heating in V-201/E-201 (H2O recycle 60 C + makeup 25 C + PAP 45 C -> 105 C)
Q_preheat_kW = (W_recycle * CP_W * (105 - 60) + W_makeup * CP_W * (105 - 25) + B["F_in_kg"] * 1.4 * (105 - 45)) / 3600.0

# Adiabatic temperature rise in R-201 (if uncooled!)
m_rxn_tot = B["F_in_kg"] + W_rxn_in + Ac2O_kg
dT_ad_rxn = Q_rxn_cool_kW * 3600.0 / (m_rxn_tot * CP_SOL)

# Crystallizer cooling CR-301 (95 C -> 5 C, sensible + heat of crystallization ~180 kJ/kg? flag as placeholder!)
# Using van 't Hoff dH_sol = 20.32 kJ/mol = 134.4 kJ/kg PCTM (DERIVED from Granberg & Rasmuson 1999!)
dH_cryst_kJkg = 20.32 / (MW["PCTM"] / 1000.0)
m_slurry_in = streams[10]["total"]
Q_cryst_sens_kW = m_slurry_in * CP_SOL * (95 - 5) / 3600.0
Q_cryst_lat_kW  = B["crop1_kg"] * dH_cryst_kJkg / 3600.0
# Split into 2 stages: CW (95 -> 30 C) and Chilled Brine/Glycol (30 -> 5 C)
Q_cryst_CW_kW = m_slurry_in * CP_SOL * (95 - 30) / 3600.0
Q_cryst_CHW_kW = (m_slurry_in * CP_SOL * (30 - 5) + B["crop1_kg"] * dH_cryst_kJkg) / 3600.0

# MVR Evaporator EV-401 + Compressor K-401
# Preheat ML from 5 C -> 60 C (partially recovered by condens. economizer E-401, deltaT = 10 C approach -> net 15 C heating)
Q_mvr_latent_kW = W_mvr_cond * HVAP_W_60 / 3600.0
# Typical MVR mechanical compressor (dT_sat = 10-12 C, vacuum 0.20 -> 0.31 bar, COP_th ~ 12-16; conservative COP = 10)
COP_mvr = 10.0
W_mvr_elec_kW = Q_mvr_latent_kW / COP_mvr
# Economizer heat recovery (condensate 70 C -> 30 C warms ML 5 C -> ~45 C)
Q_econ_kW = W_mvr_cond * CP_W * (70 - 30) / 3600.0
Q_mvr_trim_kW = max((streams[13]["total"] * CP_SOL * (60 - 5) / 3600.0) - Q_econ_kW, 0.0)

# Dryer DR-501 (Flash/Fluid-bed dryer evaporating w_cake1 + w_cake2 moisture + sensible heating of solids 10->80 C)
Q_dry_kW = (W_cake_vap * 2380.0 + dry_in_pctm * CP_PCTM_S * (80 - 10)) / 3600.0 * 1.30  # 30% thermal loss/air margin

# AcOH/Water column C-401 reboiler (rough conceptual estimate; AcOH latent heat ~395 kJ/kg, reflux R=2.5 placeholder)
Q_col_reb_kW = (AcOH_kg * 395.0 * 3.5 + W_purge_final * 2257.0 * 0.4) / 3600.0  # SEAM placeholder

energy = dict(
    Q_preheat_kW=round(Q_preheat_kW, 1),
    Q_rxn_cool_kW=round(Q_rxn_cool_kW, 1),
    Q_acet_kW=round(Q_acet_kW, 1),
    Q_hyd_kW=round(Q_hyd_kW, 1),
    dT_ad_rxn_C=round(dT_ad_rxn, 1),
    dH_cryst_kJkg=round(dH_cryst_kJkg, 1),
    Q_cryst_CW_kW=round(Q_cryst_CW_kW, 1),
    Q_cryst_CHW_kW=round(Q_cryst_CHW_kW, 1),
    Q_mvr_latent_kW=round(Q_mvr_latent_kW, 1),
    W_mvr_elec_kW=round(W_mvr_elec_kW, 1),
    Q_econ_kW=round(Q_econ_kW, 1),
    Q_mvr_trim_kW=round(Q_mvr_trim_kW, 1),
    Q_dry_kW=round(Q_dry_kW, 1),
    Q_col_reb_kW=round(Q_col_reb_kW, 1),
    COP_mvr=COP_mvr,
)
print("\n=== ENERGY & UTILITY SUMMARY (CASE B) ===")
for k, v in energy.items():
    print(f"  {k:20s}: {v}")

# ---------------------------------------------------------------------------
# 5. EQUIPMENT SIZING (PRELIMINARY CONCEPTUAL DESIGN)
# ---------------------------------------------------------------------------
def cyl_dims(vol_m3, LD=2.5):
    D = (4.0 * vol_m3 / (math.pi * LD)) ** (1.0 / 3.0)
    H = LD * D
    return round(D, 2), round(H, 2)

# Reactor R-201 (ideal V at 108 C = 3.74 m3; design volume with 1.5x margin for fouling/mixing/staging = 5.6 m3;
# multi-tube jacketed PFR or 2-stage jacketed CSTR-in-series? PFR shell: ID 1.1 m x L 6.0 m w/ internals)
V_pfr_des = B["V_ideal_m3"] * 1.5
D_pfr, L_pfr = cyl_dims(V_pfr_des, LD=5.0)

# Crystallizer CR-301 (MSMPR, tau = 2.0 h design basis, 85% fill -> V = Q * 2.0 / 0.85)
Q_cryst_m3h = streams[10]["total"] / 1020.0
V_cryst_des = Q_cryst_m3h * 2.0 / 0.85
D_cr, H_cr = cyl_dims(V_cryst_des, LD=2.0)

# Storage tanks (residence times: T-101 crude PAP silo 3 d; T-102 Ac2O 3 d; T-103 DM water 6 h; T-104 AcOH 3 d)
V_T101 = crude_total * 72 / 550.0   # bulk density ~550 kg/m3 powder (ASSUMPTION)
V_T102 = Ac2O_kg * 72 / 1082.0      # liquid Ac2O rho = 1082 kg/m3
V_T103 = W_makeup * 6 / 998.0
V_T104 = AcOH_kg * 72 / 1049.0      # liquid AcOH rho = 1049 kg/m3

# Dissolver V-201 (30 min hold-up, 80% fill)
V_V201 = (B["F_in_kg"] + W_rxn_in) / 960.0 * 0.5 / 0.80
D_v201, H_v201 = cyl_dims(V_V201, LD=1.8)

# Carbon adsorption vessel V-301 (30 min contact, 75% fill)
V_V301 = (streams[8]["total"] / 965.0) * 0.5 / 0.75
D_v301, H_v301 = cyl_dims(V_V301, LD=1.8)

# MVR Evaporator EV-401 (falling film evaporator, heat transfer area @ U = 1800 W/m2K, dT = 10 K)
A_ev401 = Q_mvr_latent_kW * 1000.0 / (1800.0 * 10.0)
D_ev401, H_ev401 = 2.2, 8.5  # vapor body/calandria envelope (preliminary)

# Primary/Secondary Centrifuge throughput
cf1_kgh = streams[11]["total"]
cf2_kgh = streams[15]["total"] + streams[16]["total"]

# Save complete JSON for report and 3D plant diagram
equipment = [
    dict(tag="T-101", name="Crude PAP Silo", area="100-Feed", type="Silo", vol_m3=round(V_T101,1), dims=cyl_dims(V_T101,2.2), T_op=25, P_op=1.01, moc="SS304 (N2-blanketed)", duty="3-day storage"),
    dict(tag="T-102", name="Ac2O Storage Tank", area="100-Feed", type="Tank", vol_m3=round(V_T102,1), dims=cyl_dims(V_T102,1.5), T_op=25, P_op=1.01, moc="SS316L / Al-lined", duty="3-day storage"),
    dict(tag="T-103", name="DM Water Surge Tank", area="100-Feed", type="Tank", vol_m3=round(V_T103,1), dims=cyl_dims(V_T103,1.5), T_op=25, P_op=1.01, moc="SS304", duty="6-h makeup"),
    dict(tag="T-104", name="Acetic Acid Product Tank", area="100-Feed", type="Tank", vol_m3=round(V_T104,1), dims=cyl_dims(V_T104,1.5), T_op=35, P_op=1.01, moc="SS316L", duty="3-day storage"),
    dict(tag="V-102", name="PAP Extraction/Purif. Unit", area="100-Feed", type="MixerSettler", vol_m3=18.0, dims=(2.4,4.0), T_op=45, P_op=1.01, moc="SS316L", duty="Noramco 68% y_pur"),
    dict(tag="V-201", name="Hot PAP Dissolver", area="200-Reaction", type="AgitatedTank", vol_m3=round(V_V201,1), dims=(D_v201,H_v201), T_op=105, P_op=2.5, moc="SS316L", duty=f"+{energy['Q_preheat_kW']:.0f} kW"),
    dict(tag="R-201", name="Pressurized Acetylation PFR", area="200-Reaction", type="PFR", vol_m3=round(V_pfr_des,1), dims=(D_pfr,L_pfr), T_op=108, P_op=3.5, moc="Hastelloy C-276 / GLMS", duty=f"-{energy['Q_rxn_cool_kW']:.0f} kW"),
    dict(tag="V-301", name="Carbon Decolorizer", area="300-Cryst", type="AgitatedTank", vol_m3=round(V_V301,1), dims=(D_v301,H_v301), T_op=95, P_op=1.5, moc="SS316L", duty="2% carbon loss"),
    dict(tag="F-301", name="Candle Polishing Filter", area="300-Cryst", type="Filter", vol_m3=4.5, dims=(1.2,4.0), T_op=95, P_op=3.0, moc="SS316L", duty="Polishing"),
    dict(tag="CR-301", name="Primary MSMPR Crystallizer", area="300-Cryst", type="Crystallizer", vol_m3=round(V_cryst_des,1), dims=(D_cr,H_cr), T_op=5, P_op=1.01, moc="SS316L (polished)", duty=f"-{energy['Q_cryst_CW_kW']+energy['Q_cryst_CHW_kW']:.0f} kW"),
    dict(tag="CF-301", name="Primary Peeler Centrifuge", area="300-Cryst", type="Centrifuge", vol_m3=3.0, dims=(1.6,2.2), T_op=5, P_op=1.01, moc="SS316L (cGMP)", duty=f"{cf1_kgh/1000:.1f} t/h"),
    dict(tag="EV-401", name="MVR Falling-Film Evaporator", area="400-Recovery", type="Evaporator", vol_m3=32.0, dims=(D_ev401,H_ev401), T_op=60, P_op=0.20, moc="Duplex 2205 / Ti", duty=f"{energy['Q_mvr_latent_kW']:.0f} kW"),
    dict(tag="K-401", name="MVR Vapor Compressor", area="400-Recovery", type="Compressor", vol_m3=6.0, dims=(2.0,2.4), T_op=75, P_op=0.31, moc="SS316L / Ti", duty=f"{energy['W_mvr_elec_kW']:.0f} kW(e)"),
    dict(tag="E-401", name="Condensate Economizer", area="400-Recovery", type="HX", vol_m3=3.5, dims=(0.9,5.5), T_op=65, P_op=1.5, moc="SS316L PHE", duty=f"{energy['Q_econ_kW']:.0f} kW"),
    dict(tag="CR-401", name="2nd-Crop Crystallizer", area="400-Recovery", type="Crystallizer", vol_m3=12.0, dims=cyl_dims(12.0,2.0), T_op=15, P_op=1.01, moc="SS316L", duty="R2=90%"),
    dict(tag="CF-401", name="2nd-Crop Centrifuge", area="400-Recovery", type="Centrifuge", vol_m3=2.0, dims=(1.2,1.8), T_op=15, P_op=1.01, moc="SS316L", duty=f"{cf2_kgh/1000:.1f} t/h"),
    dict(tag="C-401", name="AcOH/Water Recovery Column", area="400-Recovery", type="Column", vol_m3=28.0, dims=(1.4,18.0), T_op=118, P_op=1.01, moc="SS316L (316Ti)", duty=f"{energy['Q_col_reb_kW']:.0f} kW"),
    dict(tag="DR-501", name="Fluid-Bed / Flash Dryer", area="500-Finishing", type="Dryer", vol_m3=16.0, dims=(2.2,4.5), T_op=80, P_op=1.01, moc="SS316L (cGMP)", duty=f"{energy['Q_dry_kW']:.0f} kW"),
    dict(tag="PK-501", name="Sifter, Mill & Packing", area="500-Finishing", type="Packing", vol_m3=10.0, dims=(3.0,3.2), T_op=25, P_op=1.01, moc="SS316L (cGMP)", duty="2000 kg/h pure"),
    dict(tag="SC-601", name="Alkaline Vent Scrubber & ETP", area="600-Utilities", type="Scrubber", vol_m3=15.0, dims=(1.6,7.5), T_op=35, P_op=1.01, moc="FRP / PP", duty="AcOH/dust abatement"),
]

# Solubility & kinetics curve arrays for verification
print(f"\n=== KEY EQUIPMENT CHECKS (CASE B) ===")
print(f"  R-201 ideal V={B['V_ideal_m3']:.2f} m3 -> design V (1.5x)={V_pfr_des:.2f} m3 (D={D_pfr} m, L={L_pfr} m)")
print(f"  CR-301 design V (2h tau, 85% fill)={V_cryst_des:.1f} m3 (D={D_cr} m, H={H_cr} m)")
print(f"  EV-401 HX area @ U=1800 W/m2K, dT=10K = {A_ev401:.0f} m2")
print(f"  W_evap={B['W_evap']/1000:.2f} t/h (vs Handoff A: {caseA['W_evap']/1000:.2f} t/h; Corrected A*: {caseAs['W_evap']/1000:.2f} t/h)")
print(f"  MVR Elec power (COP=10)={energy['W_mvr_elec_kW']:.0f} kW vs latent={energy['Q_mvr_latent_kW']:.0f} kW")

# Print full stream table
print("\n=== STREAM TABLE (CASE B, kg/h) ===")
print(f"{'ID':5s} {'Name':25s} {'T(C)':>5} {'P(b)':>5} {'PAP':>8} {'PCTM':>8} {'Ac2O':>8} {'AcOH':>8} {'H2O':>9} {'IMP':>7} {'Total':>9}")
for s in streams:
    print(f"{s['id']:5s} {s['name']:25s} {s['T']:5.0f} {s['P']:5.2f} {s['PAP']:8.1f} {s['PCTM']:8.1f} {s['Ac2O']:8.1f} {s['AcOH']:8.1f} {s['H2O']:9.1f} {s['IMP']:7.1f} {s['total']:9.1f}")

# Save JSON
out = dict(
    cases=dict(A=caseA, A_star=caseAs, B_opt=caseB_opt, B=B),
    streams=streams,
    energy=energy,
    equipment=equipment,
    meta=dict(
        basis="2,000 kg/h pure PCTM (2,020.2 kg/h @ 99.0 wt% API)",
        annual_tpy=2000.0 * OP_HOURS / 1000.0,
        evap_saved_vs_Astar_pct=round((1 - B["W_evap"] / caseAs["W_evap"]) * 100, 1),
        water_saved_vs_Astar_pct=round((1 - B["W_kg"] / caseAs["W_kg"]) * 100, 1),
        closure_error_kgh=round(tot_in - tot_out, 6),
    ),
)
with open("plant_data.json", "w") as f:
    json.dump(out, f, indent=2)
print("\nSaved plant_data.json successfully.")
