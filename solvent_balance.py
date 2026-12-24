"""Aqueous case: water balance, concentrations in the PFR, and PFR sizing.

Builds on massbalance.py (which gives PCTM made and PAP into the PFR).
Logic, in the order the numbers are computed:
  1. Crystallizer exit solubility c_sat (g PCTM / kg water) at T_exit.
  2. Recovery R1 = 60% means 40% of the PCTM stays dissolved at c_sat, so the feed
     must hold c_feed = c_sat / (1 - R1).  Water flow W = PCTM made / c_feed.
  3. Secondary recovery R2 = 90% of what is left; the final liquor sits at c_sat,
     so the water that must be evaporated is W - (PCTM lost / c_sat).
  4. Concentrations in the PFR follow from W (PAP, Ac2O), and Kurnianto's
     second-order rate law gives the residence time and PFR volume.
ASSUMPTIONS are marked.  Density of the liquid taken as 1.0 kg/L (ASSUMPTION).
"""
import math
from massbalance import BASE, solve

R_GAS = 8.314      # J/mol/K
HVAP = 2257.0      # kJ/kg water, scale number only

# Paracetamol in water, g per kg water.
# Granberg & Rasmuson, J. Chem. Eng. Data 1999, 44, 1391, Table 2.
# Read through a summarising fetch tool, not checked against the PDF itself.
# A "30 C = 17.39" value came with it; it breaks the trend (20 C = 14.90), so it is left out.
SOL_T = [0.0, 5.0, 10.0, 15.0, 20.0]
SOL_C = [8.21, 9.44, 10.97, 12.78, 14.90]

# Kurnianto 2021, second-order aqueous, L/mol/min (your handoff).
KUR_T = [86.0, 90.0, 108.0]
KUR_K = [0.080, 0.177, 1.414]


def linfit(x, y):
    n = len(x)
    mx, my = sum(x) / n, sum(y) / n
    b = sum((a - mx) * (c - my) for a, c in zip(x, y)) / sum((a - mx) ** 2 for a in x)
    return my - b * mx, b


A_SOL, B_SOL = linfit(SOL_T, [math.log(c) for c in SOL_C])        # ln c = A + B*T
LNA_K, SLOPE_K = linfit([1 / (t + 273.15) for t in KUR_T], [math.log(k) for k in KUR_K])
EA_FIT = -SLOPE_K * R_GAS / 1000                                  # kJ/mol


def c_sat(T):
    """Measured points, linear interpolation. Valid 0-20 C only."""
    if not 0.0 <= T <= 20.0:
        raise ValueError("c_sat only covers 0-20 C (measured range)")
    for i in range(len(SOL_T) - 1):
        if SOL_T[i] <= T <= SOL_T[i + 1]:
            f = (T - SOL_T[i]) / (SOL_T[i + 1] - SOL_T[i])
            return SOL_C[i] + f * (SOL_C[i + 1] - SOL_C[i])


def t_min_dissolved(c):
    """Lowest T (C) at which c g/kg stays dissolved, by log-linear EXTRAPOLATION of the 0-20 C data."""
    return (math.log(c) - A_SOL) / B_SOL


def k_kur(T):
    return math.exp(LNA_K + SLOPE_K / (T + 273.15))


def tau_pfr(k, cA0, M, X):
    """Isothermal PFR, A + B -> products, rate = k cA cB, cB0 = M cA0.  Returns minutes."""
    return math.log((M - X) / (M * (1 - X))) / (k * cA0 * (M - 1))


def solvent_balance(p=BASE, T_exit=20.0, R1=0.60, R2=0.90):
    r = solve(p)
    pctm = r["pctm_made_kg"]
    cs = c_sat(T_exit)
    c_feed = cs / (1 - R1)
    W = pctm * 1000 / c_feed
    crop1 = pctm * R1
    ml = pctm - crop1
    crop2 = ml * R2
    lost = ml - crop2
    W_left = lost * 1000 / cs
    evap = W - W_left

    F_in = r["PFR_PAP_in_kmol"]
    ac2o = F_in * p["ac2o_ratio"]
    acetylated = F_in * p["X"]
    leftover = ac2o - acetylated
    assert leftover >= 0
    acoh = acetylated + 2 * leftover          # leftover Ac2O assumed to end up hydrolysed (aqueous)

    # checks
    assert abs(crop1 + crop2 + lost - pctm) < 1e-6
    assert abs((crop1 + crop2) / pctm - (1 - (1 - R1) * (1 - R2))) < 1e-12
    assert abs(c_feed * W / 1000 - pctm) < 1e-6

    return dict(
        T_exit=T_exit, c_sat=cs, c_feed=c_feed, W=W,
        crop1=crop1, crop2=crop2, lost=lost, evap=evap,
        evap_MW=evap / 3600 * HVAP / 1000,
        evap_per_t=evap / crop2,                   # kg water per kg second-crop PCTM = t per t
        T_min=t_min_dissolved(c_feed),
        cA0=F_in * 1000 / W,                       # mol/L at rho = 1
        PAP_wt=r["PFR_PAP_in_kg"] / W * 100,
        Ac2O_kmol=ac2o, Ac2O_left_kmol=leftover,
        AcOH_kg=acoh * 60.05, AcOH_wt=acoh * 60.05 / W * 100,
        F_in=F_in,
    )


if __name__ == "__main__":
    s = solvent_balance()
    print(f"Fitted Kurnianto Ea = {EA_FIT:.1f} kJ/mol (paper: 143.86)")
    print(f"Log-linear solubility slope = {B_SOL:.4f} per C (0-20 C data)\n")

    print("== STEP 1-3: water balance, base case (T_exit 20 C, R1 60%, R2 90%)")
    rows = [
        ("c_sat at exit, g/kg water", s["c_sat"]),
        ("c_feed to crystallizer, g/kg", s["c_feed"]),
        ("water flow, kg/h", s["W"]),
        ("first crop PCTM, kg/h", s["crop1"]),
        ("second crop PCTM, kg/h", s["crop2"]),
        ("PCTM lost to final liquor, kg/h", s["lost"]),
        ("water to evaporate, kg/h", s["evap"]),
        ("  same, thermal equiv MW", s["evap_MW"]),
        ("  t water per t second-crop PCTM", s["evap_per_t"]),
        ("min feed T to stay dissolved, C (extrap.)", s["T_min"]),
    ]
    for k, v in rows:
        print(f"{k:>46}: {v:12.2f}")

    print("\n== STEP 4: what the PFR sees")
    rows = [
        ("PAP in PFR feed, wt%", s["PAP_wt"]),
        ("PAP in PFR feed, mol/L", s["cA0"]),
        ("Ac2O fed, kmol/h", s["Ac2O_kmol"]),
        ("Ac2O not used for acetylation, kmol/h", s["Ac2O_left_kmol"]),
        ("AcOH if leftover Ac2O all hydrolyses, kg/h", s["AcOH_kg"]),
        ("  as wt% of water", s["AcOH_wt"]),
    ]
    for k, v in rows:
        print(f"{k:>46}: {v:12.2f}")

    print("\nPFR sizing, Kurnianto k, X = %.2f, Ac2O:PAP = %.2f (Ac2O hydrolysis NOT included)"
          % (BASE["X"], BASE["ac2o_ratio"]))
    print(f"{'T C':>6}{'k L/mol/min':>14}{'tau min':>10}{'V m3':>10}")
    Q = s["W"] / 1000.0   # m3/h
    for T in (86.0, 90.0, 100.0, 108.0):
        k = k_kur(T)
        tau = tau_pfr(k, s["cA0"], BASE["ac2o_ratio"], BASE["X"])
        print(f"{T:>6.0f}{k:>14.3f}{tau:>10.1f}{Q * tau / 60:>10.1f}")

    print("\n== Water flow (t/h) vs crystallizer exit T and first-pass recovery R1")
    R1s = (0.50, 0.60, 0.70, 0.80)
    print(f"{'T_exit C':>9}" + "".join(f"{'R1=%.0f%%' % (x * 100):>10}" for x in R1s))
    for T in (5.0, 10.0, 15.0, 20.0):
        print(f"{T:>9.0f}" + "".join(f"{solvent_balance(T_exit=T, R1=x)['W'] / 1000:>10.1f}" for x in R1s))

    print("\n== Water to evaporate (t/h), same grid")
    print(f"{'T_exit C':>9}" + "".join(f"{'R1=%.0f%%' % (x * 100):>10}" for x in R1s))
    for T in (5.0, 10.0, 15.0, 20.0):
        print(f"{T:>9.0f}" + "".join(f"{solvent_balance(T_exit=T, R1=x)['evap'] / 1000:>10.1f}" for x in R1s))
