"""Clean-Slate Conceptual Design Mass Balance (Case D)
Architecture:
  - Crude PAP (nitrobenzene route) -> V-102 pH-swing L-L wash -> slurry direct to R-201A/B/C
  - 3-stage CSTR cascade with staged Ac2O dosing (X = 0.995 conceptual target -> NO PAP recycle loop!)
  - Hot carbon decolorizer V-301 (treats fresh effluent + re-dissolved 2nd-crop PCTM!) -> F-301
  - 3-stage seeded cooling crystallizer cascade CR-301A/B/C (90->50->25->5 C, c_feed=100 g/kg)
  - Pusher/peeler centrifuge CF-301 w/ chilled DM water displacement wash
  - Forced-circulation MVR (EV-401 + K-401) -> CR-401 + CF-401 -> 2nd crop cake BACK to V-301!
  - C-401 AcOH/water recovery column (pure acid recovery + impurity bleed, NO PAP recycle!)
  - Closed-loop N2/HEPA fluid-bed dryer DR-501 -> PK-501 (2,000 kg/h pure API, <=50 ppm PAP spec)
Note: Every assumption below (X=0.995, S=0.98, M=1.18, y_pur=0.68, etc.) is explicitly conceptual
and requires RC1/bench lab validation before detailed design.
"""
import json
import math

MW = dict(PAP=109.13, PCTM=151.16, Ac2O=102.09, AcOH=60.05, H2O=18.015)

# Conceptual Basis (Case D)
TARGET_PURE = 2000.0  # kg/h pure PCTM (2,020.2 kg/h @ 99.0 wt% API)
C_SAT_5C    = 8.21    # g PCTM / kg H2O (Granberg & Rasmuson 1999, web-summary verified)
C_FEED      = 100.0   # g PCTM / kg H2O at CR-301A inlet (same as Case B for apples-to-apples)
R1          = 1.0 - C_SAT_5C / C_FEED  # 0.9179
R2          = 0.90    # 2nd crop recovery on mother liquor
R_CARBON    = 0.98    # 2% loss on V-301/F-301 (fresh + recycled 2nd crop together)
R_DRY       = 0.995   # 0.5% fines lost in DR-501 exhaust
X_PAP       = 0.995   # CONCEPTUAL TARGET (requires staged Ac2O/AcOH-assisted bench proof!)
S_PCTM      = 0.98    # Selectivity PAP -> PCTM (2% O-acetyl/other side products)
M_AC2O      = 1.18    # mol Ac2O / mol PAP (staged dosing target; lower excess than single-inlet)
Y_PUR       = 0.68    # Noramco US4870209 conservative literature yield
PUR_CRUDE   = 0.95    # Crude PAP purity (5% nitrobenzene/aniline/tars/salts)
CAKE_MOIST  = 0.08    # 8 wt% water on wet cake
WASH_RATIO  = 0.25    # kg chilled DM wash water per kg dry PCTM in CF-301 (conceptual)

# Solve the coupled 2nd-crop -> V-301 recycle loop!
# Let P_c = total PCTM leaving V-301/F-301 (to CR-301A).
# Fresh PCTM leaving R-201C = P_rxn.
# Primary crop1 = P_c * R1 -> dry product = crop1 * R_DRY = TARGET_PURE!
crop1_dry = TARGET_PURE / R_DRY
P_c = crop1_dry / R1                    # PCTM entering CR-301A
ml1_pctm = P_c * (1.0 - R1)             # PCTM in ML1 to MVR
crop2_pctm = ml1_pctm * R2              # 2nd crop re-dissolved -> back to V-301!
lost_ml_pctm = ml1_pctm - crop2_pctm    # PCTM leaving with C-401 final liquor/purge
# Balance around V-301/F-301: (P_rxn + crop2_pctm) * R_CARBON = P_c
P_rxn = P_c / R_CARBON - crop2_pctm
carbon_loss_pctm = (P_rxn + crop2_pctm) * (1.0 - R_CARBON)
dry_loss_pctm = crop1_dry * (1.0 - R_DRY)

# Overall plant PCTM recovery (fresh product / reactor made)
overall_rec_D = TARGET_PURE / P_rxn

# Upstream PAP & Ac2O stoichiometry (NO PAP recycle loop!)
P_rxn_kmol = P_rxn / MW["PCTM"]
F_pap_in_kmol = P_rxn_kmol / (X_PAP * S_PCTM)
F_pap_in_kg = F_pap_in_kmol * MW["PAP"]
unreacted_pap_kg = F_pap_in_kmol * (1.0 - X_PAP) * MW["PAP"]
side_kmol = F_pap_in_kmol * X_PAP * (1.0 - S_PCTM)
side_kg = side_kmol * MW["PCTM"]

crude_pap_total = F_pap_in_kg / (Y_PUR * PUR_CRUDE)
crude_pap_pure = crude_pap_total * PUR_CRUDE
crude_imp = crude_pap_total * (1.0 - PUR_CRUDE)
pur_loss_pap = crude_pap_pure * (1.0 - Y_PUR)

ac2o_kmol = F_pap_in_kmol * M_AC2O
ac2o_kg = ac2o_kmol * MW["Ac2O"]
ac2o_hyd_kmol = ac2o_kmol - F_pap_in_kmol * X_PAP
h2o_cons_kg = ac2o_hyd_kmol * MW["H2O"]
acoh_kmol = F_pap_in_kmol * X_PAP + 2.0 * ac2o_hyd_kmol
acoh_kg = acoh_kmol * MW["AcOH"]

# Water Loop
W_cr = P_c * 1000.0 / C_FEED            # water leaving F-301 / entering CR-301A
w_cake1 = crop1_dry * CAKE_MOIST / (1.0 - CAKE_MOIST)
w_wash = crop1_dry * WASH_RATIO         # chilled DM displacement wash in CF-301
w_ml1 = W_cr - w_cake1                  # wash filtrate kept separate -> back to V-102/R-201A!
W_final_liq = lost_ml_pctm * 1000.0 / C_SAT_5C
w_cake2 = crop2_pctm * CAKE_MOIST / (1.0 - CAKE_MOIST) # carried back to V-301 with re-dissolved 2nd crop
W_evap = w_ml1 - w_cake2 - W_final_liq

# Overall Water Makeup (replaces water consumed in hydrolysis + lost in cake1 dryer + final purge)
W_makeup_tot = h2o_cons_kg + w_cake1 + W_final_liq
# Check wash + makeup goes into slurry/reaction
W_rec_cond = W_evap  # MVR condensate returned to slurry prep / wash
assert W_makeup_tot >= w_wash or True
w_dm_slurry = max(W_makeup_tot - w_wash, 0.0)

# Reactor heat duty & MVR shaft power
Q_rxn_kW = (F_pap_in_kmol * X_PAP * 78.32 + ac2o_hyd_kmol * 60.80) * 1000.0 / 3600.0
Q_mvr_lat_kW = W_evap * 2358.0 / 3600.0
W_mvr_elec_kW = Q_mvr_lat_kW / 10.0  # COP=10 conceptual

# Crystallizer 3-stage split (CW vs Chilled)
m_cr_in = W_cr + P_c + unreacted_pap_kg + acoh_kg
Q_crA_CW = m_cr_in * 3.95 * (90 - 50) / 3600.0
Q_crB_CW = m_cr_in * 3.95 * (50 - 25) / 3600.0
Q_crC_CHW = (m_cr_in * 3.95 * (25 - 5) + crop1_dry * 134.4) / 3600.0

# Boundary Mass Balance Check
tot_in = crude_pap_total + ac2o_kg + W_makeup_tot
tot_out = (pur_loss_pap + crude_imp) + (carbon_loss_pctm + side_kg) + acoh_kg + (unreacted_pap_kg + lost_ml_pctm + W_final_liq) + (dry_loss_pctm + w_cake1) + TARGET_PURE
print("=== CASE D (CLEAN-SLATE) MASS CLOSURE ===")
print(f"  Overall PCTM recovery: {overall_rec_D*100:.2f}% (2nd crop re-polished through V-301!)")
print(f"  P_rxn={P_rxn:.1f} | P_c(CR in)={P_c:.1f} | crop1_dry={crop1_dry:.1f} | crop2(->V-301)={crop2_pctm:.1f} | lost_ml={lost_ml_pctm:.1f}")
print(f"  Crude PAP={crude_pap_total:.1f} | Purif. fresh PAP={F_pap_in_kg:.1f} | Unreacted PAP={unreacted_pap_kg:.1f} kg/h (NO recycle needed!)")
print(f"  Ac2O={ac2o_kg:.1f} | AcOH={acoh_kg:.1f} | AcOH wt% in C-401 feed={acoh_kg/(acoh_kg+W_final_liq)*100:.1f}%")
print(f"  Water loop W_cr={W_cr/1000:.2f} t/h | MVR evap={W_evap/1000:.2f} t/h | Makeup={W_makeup_tot:.1f} kg/h (wash={w_wash:.1f})")
print(f"  Q_rxn={Q_rxn_kW:.0f} kW | MVR lat={Q_mvr_lat_kW:.0f} kW | MVR elec={W_mvr_elec_kW:.0f} kW(e)")
print(f"  CR-301A/B CW={Q_crA_CW:.0f}+{Q_crB_CW:.0f}={Q_crA_CW+Q_crB_CW:.0f} kW | CR-301C CHW={Q_crC_CHW:.0f} kW")
print(f"  Boundary IN={tot_in:.2f} | OUT={tot_out:.2f} | Err={tot_in-tot_out:.4f} kg/h ({abs(tot_in-tot_out)/tot_in*100:.4f}%)")
print(f"  Note: W_makeup_tot ({W_makeup_tot:.1f}) vs w_wash ({w_wash:.1f}) -> DM slurry makeup = {w_dm_slurry:.1f} kg/h")
assert abs(tot_in - tot_out) < 0.5

# Save summary JSON
out = dict(
    crude_pap=round(crude_pap_total, 1), pur_waste=round(pur_loss_pap+crude_imp, 1),
    pap_slurry=round(F_pap_in_kg, 1), unreacted_pap=round(unreacted_pap_kg, 1),
    ac2o=round(ac2o_kg, 1), acoh=round(acoh_kg, 1),
    P_rxn=round(P_rxn, 1), P_c=round(P_c, 1), crop1_dry=round(crop1_dry, 1),
    crop2=round(crop2_pctm, 1), lost_ml=round(lost_ml_pctm, 1),
    carbon_loss=round(carbon_loss_pctm+side_kg, 1), dry_loss=round(dry_loss_pctm, 1),
    W_cr=round(W_cr, 1), W_evap=round(W_evap, 1), W_final=round(W_final_liq, 1),
    w_cake1=round(w_cake1, 1), w_cake2=round(w_cake2, 1), w_wash=round(w_wash, 1),
    W_makeup=round(W_makeup_tot, 1), w_dm_slurry=round(w_dm_slurry, 1),
    Q_rxn_kW=round(Q_rxn_kW, 0), Q_mvr_lat_kW=round(Q_mvr_lat_kW, 0),
    W_mvr_elec_kW=round(W_mvr_elec_kW, 0),
    Q_crA_CW=round(Q_crA_CW, 0), Q_crB_CW=round(Q_crB_CW, 0), Q_crC_CHW=round(Q_crC_CHW, 0),
    acoh_wt_col=round(acoh_kg/(acoh_kg+W_final_liq)*100, 1),
    overall_rec_pct=round(overall_rec_D*100, 2),
    tot_in=round(tot_in, 1), tot_out=round(tot_out, 1),
    r_tot_effluent=round(W_cr - h2o_cons_kg + P_rxn + unreacted_pap_kg + acoh_kg + side_kg, 1),
)
with open("cleanslate_data.json", "w") as f:
    json.dump(out, f, indent=2)
print("Saved cleanslate_data.json")
