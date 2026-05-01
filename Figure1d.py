import cobra
import matplotlib.pyplot as plt
import numpy as np

# ===== Loading model =====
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

# ===== Set objective function =====
model.objective = "EX_germacreneA_c"

# ===== Add BIOMASS_M5GB1 constraint =====
biomass_rxn = model.reactions.get_by_id("BIOMASS_M5GB1")
biomass_rxn.lower_bound = 0.1
biomass_rxn.upper_bound = 0.1

# ===== Ensure carbon source input =====
for ex in ["EX_ch4_e", "EX_ch4_p"]:
    if ex in model.reactions:
        model.reactions.get_by_id(ex).lower_bound = -1000

# ===== Limit IPDPS =====
if "IPDPS" in model.reactions:
    ipdps = model.reactions.get_by_id("IPDPS")
    ipdps.lower_bound = 0
    ipdps.upper_bound = 0.1

# ===== Obtain reaction object =====
DXS = model.reactions.get_by_id("DXS")
IDI = model.reactions.get_by_id("IDI")
FRTT = model.reactions.get_by_id("FRTT")
DMATT = model.reactions.get_by_id("DMATT")  # New binding

# ===== Set traversal range =====
step = 0.05
bounds_DXS_IDI = np.arange(0, 2.1, step)    # DXS and IDI vary separately
bounds_FRTT_DMATT = np.arange(0, 2.1, step)  # FRTT and DMATT synchronize changes

# ===== Save results =====
results = []

# ===== Traverse =====
for ub_DXS in bounds_DXS_IDI:
    for ub_IDI in bounds_DXS_IDI:
        for ub_FRTT_DMATT in bounds_FRTT_DMATT:
            DXS.upper_bound = ub_DXS
            IDI.upper_bound = ub_IDI
            FRTT.upper_bound = ub_FRTT_DMATT
            DMATT.upper_bound = ub_FRTT_DMATT  # Binding synchronous growth

            sol = model.optimize()
            flux = sol.objective_value if sol.status == "optimal" else 0
            results.append((ub_DXS, ub_IDI, ub_FRTT_DMATT, flux))
            print(f"DXS={ub_DXS:.1f}, IDI={ub_IDI:.1f}, FRTT=DMATT={ub_FRTT_DMATT:.1f} -> Flux={flux:.4f}")

# ===== Convert to array =====
results_array = np.array(results)

# ===== Find the best combination =====
max_idx = np.argmax(results_array[:, 3])
best = results_array[max_idx]
print(f"\n最佳组合: DXS={best[0]:.1f}, IDI={best[1]:.1f}, FRTT=DMATT={best[2]:.1f}")
print(f"最大GermacreneA产量: {best[3]:.4f}")

# ===== Visual optimization version =====
import matplotlib as mpl

# ===== Global font settings =====
font_size = 24  # ⭐ The font size is uniformly controlled
mpl.rcParams['font.family'] = 'Arial'
mpl.rcParams['font.size'] = font_size

fig = plt.figure(figsize=(12, 8))
ax = fig.add_subplot(111, projection='3d')

sc = ax.scatter(
    results_array[:, 0],
    results_array[:, 1],
    results_array[:, 2],
    c=results_array[:, 3],
    cmap='viridis'
)

# ===== Coordinate axis label =====
ax.set_xlabel('DXS upper bound', fontsize=font_size, labelpad=15)
ax.set_ylabel('IDI upper bound', fontsize=font_size, labelpad=15)
ax.set_zlabel('ISPA upper bound', fontsize=font_size, labelpad=15)

# ===== Title =====
ax.set_title('Trend of Germacrene A flux', fontsize=font_size + 2)

# ===== Only retain the 0,1,2 scale =====
ax.set_xticks([0, 1, 2])
ax.set_yticks([0, 1, 2])
ax.set_zticks([0, 1, 2])

# ===== Scale font size =====
ax.tick_params(axis='both', which='major', labelsize=font_size)

# ===== Color Bar =====
cbar = fig.colorbar(sc, shrink=0.6, pad=0.15)
cbar.set_label('Flux value', fontsize=font_size, labelpad=15)
cbar.ax.tick_params(labelsize=font_size)

plt.tight_layout()
plt.show()