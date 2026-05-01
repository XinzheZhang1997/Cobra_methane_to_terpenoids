import cobra
import matplotlib.pyplot as plt
import numpy as np

# Load model
model = cobra.io.read_sbml_model("GA03.xml")

# Ensure the existence of export reaction for germacreneA_c
if "EX_germacreneA_c" not in model.reactions:
    m = model.metabolites.get_by_id("germacreneA_c")
    ex_rxn = cobra.Reaction("EX_germacreneA_c")
    ex_rxn.name = "Export germacreneA_c"
    ex_rxn.lower_bound = 0
    ex_rxn.upper_bound = 1000
    ex_rxn.add_metabolites({m: -1})
    model.add_reactions([ex_rxn])

# Set the objective function to germacreneA_c for the export flux
model.objective = "EX_germacreneA_c"

# Optional: Ensure there is a carbon source input
if "EX_ch4_e" in model.reactions:
    model.reactions.get_by_id("EX_ch4_e").lower_bound = -1000

if "EX_ch4_p" in model.reactions:
    model.reactions.get_by_id("EX_ch4_p").lower_bound = -1000

# Obtain reaction G6PDH2r
rxn = model.reactions.get_by_id("G6PDH2r")

# Fixed biomass of 0.1
biomass_rxn = model.reactions.get_by_id("BIOMASS_M5GB1")
biomass_rxn.lower_bound = 0.1
biomass_rxn.upper_bound = 0.1

# Fixed DXS、ISPA、IDI flux
DXS_rxn = model.reactions.get_by_id("DXS")
DXS_rxn = lower_bound = 2.0
DXS_rxn = upper_bound = 100.0

DMATT_rxn = model.reactions.get_by_id("DMATT")
DMATT_rxn = lower_bound = 1.0
DMATT_rxn = upper_bound = 100.0

FRTT_rxn = model.reactions.get_by_id("FRTT")
FRTT_rxn = lower_bound = 1.0
FRTT_rxn = upper_bound = 100.0

IDI_rxn = model.reactions.get_by_id("IDI")
IDI_rxn = lower_bound = 1.0
IDI_rxn = upper_bound = 100.0

# Insert this paragraph - Restrict IPDPS：
ipdps = model.reactions.get_by_id("IPDPS")
ipdps.lower_bound = 0
ipdps.upper_bound = 0.1  # Can be set to 0 to completely block

# Start traversing upper_found and recording yield and biomass
upper_bounds = np.arange(0, 1.1, 0.1)  # From 0 to 3 (including 3), with a step size of 0.1
product_fluxes = []
biomass_fluxes = []

for ub in upper_bounds:
    rxn.upper_bound = ub
    rxn.lower_bound = -ub  # Simulate upward adjustment without limiting the lower limit
    solution = model.optimize()
    if solution.status == "optimal":
        product_fluxes.append(solution.objective_value)
        biomass_fluxes.append(solution.fluxes["BIOMASS_M5GB1"])
    else:
        product_fluxes.append(0)  # Record as 0 or None when infeasible
        biomass_fluxes.append(0)

# Print data
for ub, flux, biomass in zip(upper_bounds, product_fluxes, biomass_fluxes):
    print(f"ZWF upper bound = {ub}, germacreneA_c flux = {flux:.4f}, BIOMASS = {biomass:.4f}")

# Visualization
plt.figure(figsize=(12, 5))

# First subgraph: Product flux
plt.subplot(1, 2, 1)
plt.plot(upper_bounds, product_fluxes, marker='o', color='b')
plt.ylim(0.0, 0.55)
plt.xlabel("ZWF upper_bound")
plt.ylabel("GermacreneA flux")
plt.title("Trend of Germacrene A flux")
plt.grid(True)


# Second subgraph: Biomass flux
plt.subplot(1, 2, 2)
plt.plot(upper_bounds, biomass_fluxes, marker='o', color='r')
plt.xlabel("ZWF upper_bound")
plt.ylim(0, 0.2)
plt.ylabel("BIOMASS")
plt.title("Trend of Biomass Production")
plt.grid(True)

plt.tight_layout()
plt.show()


# Printing and drawing data
print("\nGermacrene A Production Data (X-Y pairs):")
print(list(zip(upper_bounds, product_fluxes)))

print("\nBiomass Production Data (X-Y pairs):")
print(list(zip(upper_bounds, biomass_fluxes)))

# Other information output
print("\nZWF reaction:")
print(model.reactions.get_by_id("G6PDH2r").reaction)

print("\nReactions involving ipdp_c:")
print(model.metabolites.get_by_id("ipdp_c").reactions)

target = model.metabolites.get_by_id("germacreneA_c")
print("\nGermacrene A producing reactions:")
for rxn in target.reactions:
    if target in rxn.products:
        print(f"{rxn.id}: {rxn.reaction}")