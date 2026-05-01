import cobra
import pandas as pd
from cobra.flux_analysis import pfba

# ===== 1. Load model =====
model = cobra.io.read_sbml_model("GA03.xml")


# ===== Ensure the existence of export reaction for germacreneA_c =====
if "EX_germacreneA_c" not in model.reactions:
    m = model.metabolites.get_by_id("germacreneA_c")
    ex_rxn = cobra.Reaction("EX_germacreneA_c")
    ex_rxn.name = "Export germacreneA_c"
    ex_rxn.lower_bound = 0
    ex_rxn.upper_bound = 1000
    ex_rxn.add_metabolites({m: -1})
    model.add_reactions([ex_rxn])

"""
MEP = model.reactions.get_by_id("EX_germacreneA_c")
MEP.lower_bound = 0.546
MEP.upper_bound = 1000

CH4 = model.reactions.get_by_id("pMMO")
CH4.lower_bound = 10
CH4.upper_bound = 20


DXS = model.reactions.get_by_id("DXS")
DXS.lower_bound = 1.8
DXS.upper_bound = 1000

IDI = model.reactions.get_by_id("IDI")
IDI.lower_bound = 1.2
IDI.upper_bound = 1000

FRTT = model.reactions.get_by_id("FRTT")
FRTT.lower_bound = 0.6
FRTT.upper_bound = 1000

DMATT = model.reactions.get_by_id("DMATT")
DMATT.lower_bound = 0.6
DMATT.upper_bound = 1000
"""
# ===== 2. Fixed biomass = 0.1 =====
biomass = model.reactions.get_by_id("BIOMASS_M5GB1")
biomass.lower_bound = 0.1
biomass.upper_bound = 0.1

# ===== 3. Lift CH4tep restriction =====
ch4 = model.reactions.get_by_id("CH4tep")
ch4.lower_bound = -1000
ch4.upper_bound = 1000

# ===== 4. baseline：Use pFBA instead of regular FBA =====
solution = pfba(model)

# ===== 5. Monitor target response =====
reactions_to_check = [
    "HPST", "PFK_ppi", "FBA", 
    "FAE", "FDH", "PGI", "EX_germacreneA_c",
    "DXS", "CS"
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

# Save baseline
results = []
results.append({"Condition": "Baseline", **baseline_fluxes})

# ===== 6. Individually increase each reaction to 5 times the baseline (pFBA) =====
for rid in reactions_to_check:
    if rid not in baseline_fluxes:
        continue

    rxn = model.reactions.get_by_id(rid)
    original_lb, original_ub = rxn.lower_bound, rxn.upper_bound

    target_flux = baseline_fluxes[rid] * 5

    # Mandatory fixation
    rxn.lower_bound = target_flux
    rxn.upper_bound = target_flux

    # 👉 Use pFBA again to ensure a unique solution
    sol = pfba(model)

    print(f"\n=== Forcing {rid} to 5x ({target_flux:.4f}) [pFBA] ===")
    current_fluxes = {}

    for rid2 in reactions_to_check:
        if rid2 in model.reactions:
            val = sol.fluxes[rid2]
            current_fluxes[rid2] = val
            print(f"{rid2}: {val:.4f}")
        else:
            print(f"{rid2} not found in model")

    results.append({"Condition": f"Forcing {rid}", **current_fluxes})

    # Restore the original boundary
    rxn.lower_bound, rxn.upper_bound = original_lb, original_ub

# ===== 7. Simultaneously forcing PFK_ppi and FBA to be 5 times the baseline =====
combo_reactions = ["PFK_ppi", "FBA"]

# Save original boundary
original_bounds = {}
for rid in combo_reactions:
    rxn = model.reactions.get_by_id(rid)
    original_bounds[rid] = (rxn.lower_bound, rxn.upper_bound)

# Set target traffic
for rid in combo_reactions:
    rxn = model.reactions.get_by_id(rid)
    target_flux = baseline_fluxes[rid] * 5
    rxn.lower_bound = target_flux
    rxn.upper_bound = target_flux

# 👉 Solve with pFBA
sol = pfba(model)

print("\n=== Forcing PFK_ppi + FBA to 5x together [pFBA] ===")
current_fluxes = {}

for rid in reactions_to_check:
    if rid in model.reactions:
        val = sol.fluxes[rid]
        current_fluxes[rid] = val
        print(f"{rid}: {val:.4f}")
    else:
        print(f"{rid} not found in model")

results.append({
    "Condition": "Forcing PFK_ppi + FBA",
    **current_fluxes
})

# Restore the original boundary
for rid, (lb, ub) in original_bounds.items():
    rxn = model.reactions.get_by_id(rid)
    rxn.lower_bound = lb
    rxn.upper_bound = ub
