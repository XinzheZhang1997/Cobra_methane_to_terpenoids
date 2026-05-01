import cobra
import pandas as pd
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

# ===== 4. baseline：Use pFBA instead of regular FBA =====
solution = pfba(model)

# ===== 5. Monitor target reaction =====
reactions_to_check = [
    "HPST",
    "FAE",
    "pMMO",
    "DXS",
    "LDH",
    "PDH",
    "CS",
    "PFOR",
    "PC",
    "FDH",
    "PTAr",
    "G6PDH2r",
    "PGI",
    "GAPD",
    "PGK",
    "PGM",
    "ENO",
    "PYK",
    "PDK"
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

