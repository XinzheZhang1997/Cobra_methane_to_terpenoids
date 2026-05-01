import cobra
import pandas as pd
import numpy as np
from cobra.flux_analysis import pfba

# ===== 1. Load model =====
model = cobra.io.read_sbml_model("GA03.xml")

# ===== 2. Fixed biomass = 0.1 =====
biomass = model.reactions.get_by_id("BIOMASS_M5GB1")
biomass.lower_bound = 0.1
biomass.upper_bound = 0.1

# ===== 3. Lift CH4tep restriction =====
ch4 = model.reactions.get_by_id("CH4tep")
ch4.lower_bound = -1000
ch4.upper_bound = 1000

# ===== 4. baseline：use pFBA =====
solution = pfba(model)

# ===== 5. Monitor target response =====
reactions_to_check = [
    "HPST",
    "PFK_ppi",
    "FBA",
    "FAE",
    "pMMO"
]

print("=== Baseline fluxes (biomass=0.1, CH4 unlimited, pFBA) ===")
baseline_fluxes = {}

for rid in reactions_to_check:
    if rid in model.reactions:
        val = solution.fluxes[rid]
        baseline_fluxes[rid] = val
        print(f"{rid}: {val:.4f}")
    else:
        print(f"{rid} not found in model")

results = []
results.append({"Condition": "Baseline", **baseline_fluxes})

# ===== 6. Simultaneous scanning PFK_ppi + FBA（0–10 × baseline，pFBA）=====

target_rids = ["PFK_ppi", "FBA"]
monitor_rids = ["FAE", "HPST", "pMMO"]

# Save original boundary
original_bounds = {}
for rid in target_rids:
    rxn = model.reactions.get_by_id(rid)
    original_bounds[rid] = (rxn.lower_bound, rxn.upper_bound)

scan_results = []

print("\n=== Scanning PFK_ppi + FBA together (0–10 × baseline, pFBA) ===")
print("Fold\tPFK_ppi\t\tFBA\t\tFAE\t\tHPST\t\tpMMO")

for fold in np.arange(0, 10.02, 0.05):

    # 👉 Restore the original boundary first in each round
    for rid in target_rids:
        rxn = model.reactions.get_by_id(rid)
        lb, ub = original_bounds[rid]
        rxn.lower_bound = lb
        rxn.upper_bound = ub

    # 👉 Simultaneously fixed as baseline × fold
    for rid in target_rids:
        rxn = model.reactions.get_by_id(rid)
        target_flux = baseline_fluxes[rid] * fold
        rxn.lower_bound = target_flux
        rxn.upper_bound = target_flux

    sol = pfba(model)

    if sol.status != "optimal":
        print(f"{fold:.2f}\tInfeasible")
        continue

    row = {
        "Fold": fold,
        "PFK_ppi": sol.fluxes["PFK_ppi"],
        "FBA": sol.fluxes["FBA"]
    }

    for r in monitor_rids:
        row[r] = sol.fluxes[r]

    scan_results.append(row)

    print(f"{fold:.2f}\t"
          f"{row['PFK_ppi']:.4f}\t\t"
          f"{row['FBA']:.4f}\t\t"
          f"{row['FAE']:.4f}\t\t"
          f"{row['HPST']:.4f}\t\t"
          f"{row['pMMO']:.4f}")

# ===== Restore the original boundary =====
for rid, (lb, ub) in original_bounds.items():
    rxn = model.reactions.get_by_id(rid)
    rxn.lower_bound = lb
    rxn.upper_bound = ub
