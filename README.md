# Paracetamol plant design: PFR basis

An attempt to build a paracetamol plant with minimal design knowledge. I had heard discussions about making pharmaceutical processes continuous, so I tried a PFR instead of a CSTR, which added a layer of complexity. The result is a conceptual design with its weak points stated, not a plant that could be built.

**Viewer:** `index.html` is an interactive 3D model of the plant. It is a single file with no dependencies, so it works when opened locally or served by GitHub Pages (Settings → Pages → deploy from the `main` branch, root folder).

## What is in here

| File | What it is |
|---|---|
| `index.html` | Standalone 3D viewer: orbit, zoom, click any unit for its data sheet and connected streams |
| `plant_design_revised.py` | Mass and energy balance and equipment sizing for Cases A, A\* and B; writes `plant_data.json` |
| `plant_data.json` | Output of the above. The numbers in the viewer were copied from it |
| `cleanslate_model.py`, `cleanslate_data.json` | Case D: a 3-stage CSTR cascade with staged anhydride dosing, a conversion target of 0.995 and no PAP recycle |
| `audit_calcs.py` | Checks on my own model: solubility correction, PAP solubility, coupled acetylation/hydrolysis ODE, heats of reaction, water density |
| `make_charts.py`, `audit_diagnostics.png` | The three-panel summary chart |
| `massbalance.py`, `solvent_balance.py` | My first-pass backward mass balance and water balance. They carry the solubility table that was shifted by 5 °C, and are kept as the "before" in the audit. `audit_calcs.py` imports both |

## Reproduce

```
pip install numpy scipy matplotlib
python plant_design_revised.py    # rewrites plant_data.json
python cleanslate_model.py        # rewrites cleanslate_data.json
python audit_calcs.py             # prints the audit
python make_charts.py             # writes audit_diagnostics.png
```

## Design basis (Case B)

- 2,000 kg/h pure PCTM, 8,000 h/y
- PAP dissolved hot in recycled water (about 82 g/kg), acetylated in a pressurized PFR at 108 °C
- Carbon polish at 95 °C, cooling crystallization to 5 °C with a 100 g PCTM/kg water feed, centrifuge, dryer
- Mother liquor concentrated in an MVR evaporator for a second crop; acetic acid recovered by distillation; water recycled
- Crude PAP purified by pH-controlled extraction (68% literature yield)

## Cases compared

| | Water flow | Water evaporated |
|---|---|---|
| A: first-pass model (solubility table shifted by 5 °C), 60% first-pass recovery | 55.9 t/h | 50.2 t/h |
| A\*: corrected solubility table, 60% first-pass recovery | 65.2 t/h | 58.5 t/h |
| B: concentrated hot aqueous, 5 °C exit, 100 g/kg feed | 20.7 t/h | 18.5 t/h |

The corrected table is from Granberg & Rasmuson (1999). The first-pass model misaligned its temperature columns: water cannot be measured at −5 °C, and the paper's text gives the water range as 0–30 °C. Case B's saving is conditional on the seams below.

## Known seams: read before trusting a number

1. **Conversion is assumed.** The design uses X = 0.90 for the PFR. A coupled acetylation/hydrolysis model with unmitigated bulk water gives 15%. The size relies on staged acetic anhydride dosing or faster effective kinetics, neither of which is demonstrated. Case D assumes 0.995, which is further from anything shown here.
2. **Hot-end solubility is extrapolated.** Measured paracetamol solubility in water stops at 30 °C. Keeping 100 g/kg dissolved at 95 °C works on a log-linear extrapolation; a van 't Hoff extrapolation gives about 71 g/kg.
3. **PAP solubility at 80–105 °C** comes from a data aggregator and is unverified.
4. **Second-crop recovery (90%)** uses pure-water solubility, but the final liquor is about 40 wt% acetic acid, and the second crystallizer runs at 15 °C, where pure water alone implies about 87%.
5. **Placeholders:** distillation column duty, dryer duty and the MVR COP. Acetic acid carry-over in the MVR is not modelled.
6. **Kinetic inputs** are a three-point Arrhenius fit to Kurnianto et al. (R² of the source fits 0.68–0.84, printed pre-exponential factor misprinted) and a hydrolysis rate constant not independently verified.

## Sources

- Granberg & Rasmuson, J. Chem. Eng. Data 1999, 44, 1391: paracetamol solubility in pure solvents
- Kurnianto et al. (UGM) 2021: aqueous acetylation kinetics
- Jiang & Ni 2018: acetic acid/water kinetics and solubility
- Noramco US 4,870,209: PAP purification by pH-controlled extraction
