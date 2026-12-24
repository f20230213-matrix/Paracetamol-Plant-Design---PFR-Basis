"""Backward mass balance for the PCTM process (PAP -> PFR -> MSMPR -> recovery loop).

Basis: PFR product PCTM = target / overall recovery.
Loop: PFR inlet PAP = fresh purified PAP + recycled PAP.
  PCTM formed   = F_in * X * S
  unreacted PAP = F_in * (1 - X)  -> mother liquor -> separation
  recycle       = unreacted * r_sep * (1 - phi)      (phi = purge fraction)
  fresh PAP     = F_in - recycle
  crude PAP     = fresh / (y_pur * purity_crude)
Every parameter marked ASSUMPTION is a seam where public data ran out.
"""
MW = dict(PAP=109.13, PCTM=151.16, Ac2O=102.09, AcOH=60.05, H2O=18.015)

BASE = dict(
    target_pctm=2000.0,   # kg/h, user decision (treated as pure PCTM basis)
    overall_rec=0.96,     # user decision: 96% conservative
    X=0.90,               # ASSUMPTION: per-pass PAP conversion (kinetics fits will replace)
    S=0.98,               # ASSUMPTION: selectivity PAP -> PCTM (rest O-acetyl/MCM etc.)
    r_sep=0.95,           # ASSUMPTION: PAP recovery in AcOH/water/PAP separation
    phi=0.03,             # ASSUMPTION: purge fraction of recovered PAP stream (option 1)
    y_pur=0.90,           # ASSUMPTION: PAP purification yield (extraction lit: 68%, Noramco)
    purity_crude=0.95,    # ASSUMPTION: crude nitrobenzene-route PAP wt fraction
    ac2o_ratio=1.2,       # ASSUMPTION: mol Ac2O per mol PAP at PFR inlet
    ac2o_hydrolysis=0.05, # ASSUMPTION: fraction of Ac2O hydrolysed by water (Hirota)
)


def solve(p):
    pctm_made = p["target_pctm"] / p["overall_rec"] / MW["PCTM"]       # kmol/h
    F_in = pctm_made / (p["X"] * p["S"])
    unreacted = F_in * (1 - p["X"])
    recycle = unreacted * p["r_sep"] * (1 - p["phi"])
    fresh = F_in - recycle
    crude_pap_kg = fresh * MW["PAP"] / (p["y_pur"] * p["purity_crude"])
    purge_pap = unreacted * p["r_sep"] * p["phi"]
    lost_sep = unreacted * (1 - p["r_sep"])
    side = F_in * p["X"] * (1 - p["S"])
    # closure check on PAP: fresh = pctm + side + purge + lost_sep
    closure = fresh - (pctm_made + side + purge_pap + lost_sep)
    ac2o = F_in * p["ac2o_ratio"]
    ac2o_hyd = ac2o * p["ac2o_hydrolysis"]
    ac2o_acyl = pctm_made + side
    acoh = ac2o_acyl + 2 * ac2o_hyd
    return dict(
        pctm_made_kg=pctm_made * MW["PCTM"], pctm_made_kmol=pctm_made,
        PFR_PAP_in_kmol=F_in, PFR_PAP_in_kg=F_in * MW["PAP"],
        recycle_PAP_kmol=recycle, fresh_PAP_kmol=fresh,
        fresh_PAP_kg=fresh * MW["PAP"], crude_PAP_kg=crude_pap_kg,
        recycle_ratio=recycle / fresh, purge_PAP_kg=purge_pap * MW["PAP"],
        sep_loss_PAP_kg=lost_sep * MW["PAP"], side_PAP_kg=side * MW["PAP"],
        Ac2O_feed_kg=ac2o * MW["Ac2O"], AcOH_made_kg=acoh * MW["AcOH"],
        PAP_closure_kmol=closure,
    )


def show(title, rows, keys):
    print(f"\n== {title}")
    print("  ".join(f"{k:>14}" for k in keys))
    for r in rows:
        print("  ".join(f"{v:>14.2f}" if isinstance(v, float) else f"{v:>14}" for v in r))


if __name__ == "__main__":
    r = solve(BASE)
    print("== BASE CASE")
    for k, v in r.items():
        print(f"{k:>22}: {v:12.3f}")

    keys = ["phi", "fresh_PAP_kg", "crude_PAP_kg", "purge_PAP_kg", "recycle_ratio"]
    rows = []
    for phi in (0.0, 0.02, 0.03, 0.05, 0.10):
        s = solve({**BASE, "phi": phi})
        rows.append([phi] + [s[k] for k in keys[1:]])
    show("Purge fraction sweep", rows, keys)

    keys = ["X", "PFR_PAP_in_kg", "fresh_PAP_kg", "crude_PAP_kg", "recycle_ratio"]
    rows = []
    for X in (0.70, 0.80, 0.90, 0.95, 0.99):
        s = solve({**BASE, "X": X})
        rows.append([X] + [s[k] for k in keys[1:]])
    show("Per-pass conversion sweep", rows, keys)

    keys = ["overall_rec", "pctm_made_kg", "pctm_made_kmol", "crude_PAP_kg"]
    rows = []
    for rec in (0.96, 0.90 * 0.96):
        s = solve({**BASE, "overall_rec": rec})
        rows.append([rec] + [s[k] for k in keys[1:]])
    show("PCTM purification yield case (0.96 vs 0.90*0.96)", rows, keys)

    keys = ["S", "fresh_PAP_kg", "crude_PAP_kg", "side_PAP_kg"]
    rows = []
    for S in (0.95, 0.98, 0.99):
        s = solve({**BASE, "S": S})
        rows.append([S] + [s[k] for k in keys[1:]])
    show("Selectivity sweep", rows, keys)
