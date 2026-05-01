import cobra
import pandas as pd

# ===== 1. Load model =====
model = cobra.io.read_sbml_model("GA03.xml")

# ===== 2. Fixed biomass = 0.1 =====
biomass = model.reactions.get_by_id("BIOMASS_M5GB1")
biomass.lower_bound = 0.1
biomass.upper_bound = 0.1

# ===== 3. Lift CH4tep restriction =====
ch4 = model.reactions.get_by_id("CH4tep")   # Confirm if the ID is correct
ch4.lower_bound = -1000   # Allow free intake
ch4.upper_bound = 1000    # Allow free emissions

# ===== 4. Baseline FBA =====
solution = model.optimize()

# ===== 5. Monitor target reaction =====
reactions_to_check = ["HPST", "PFK_ppi",
                      "FBA", "TKT1",
                      "TKT2", "TALA", "RPI",
                      "FAE",
                      "pMMO", "MXA", "EX_ch4_e", "CH4tep"]

print("=== Baseline fluxes (biomass=0.1, CH4 unlimited) ===")
baseline_fluxes = {}
for rid in reactions_to_check:
    if rid in model.reactions:
        val = solution.fluxes[rid]
        baseline_fluxes[rid] = val
        print(f"{rid}: {val:.4f}")
    else:
        print(f"{rid} not found in model")

# Save all results
results = []
results.append({"Condition": "Baseline", **baseline_fluxes})

# ===== 6. Individually increase each reaction by 5 times to baseline and monitor =====
for rid in reactions_to_check:
    if rid not in baseline_fluxes:
        continue  # Skip non-existent reactions

    rxn = model.reactions.get_by_id(rid)
    original_lb, original_ub = rxn.lower_bound, rxn.upper_bound

    # Target value=5 times the baseline
    target_flux = baseline_fluxes[rid] * 10

    # Force the reaction to be fixed at target_flux
    rxn.lower_bound = target_flux
    rxn.upper_bound = target_flux

    # Re solve
    sol = model.optimize()

    print(f"\n=== Forcing {rid} to 5x ({target_flux:.4f}) ===")
    current_fluxes = {}
    for rid2 in reactions_to_check:
        if rid2 in model.reactions:
            val = sol.fluxes[rid2]
            current_fluxes[rid2] = val
            print(f"{rid2}: {val:.4f}")
        else:
            print(f"{rid2} not found in model")

    # Save result
    results.append({"Condition": f"Forcing {rid}", **current_fluxes})

    # Restore the original boundary
    rxn.lower_bound, rxn.upper_bound = original_lb, original_ub



# Drawing

# Draw as a nine grid pattern
"""
Baseline     | Forcing HPST  | Forcing PFK_ppi
Forcing FBA  | Forcing TKT1  | Forcing TKT2
Forcing TALA | Forcing RPI   | Forcing FAE
"""

import matplotlib.pyplot as plt
import seaborn as sns
import pandas as pd

# Convert results to DataFrame
df = pd.DataFrame(results)

# Use Condition as a row index
df_plot = df.set_index("Condition")

# Unified order, ensuring 9 lines
df_plot = df_plot.loc[
    ["Baseline",
     "Forcing HPST",
     "Forcing PFK_ppi",
     "Forcing FBA",
     "Forcing TKT1",
     "Forcing TKT2",
     "Forcing TALA",
     "Forcing RPI",
     "Forcing FAE"]
]

from matplotlib.colors import LinearSegmentedColormap

# Custom Red White Blue Gradient
bright_rainbow_soft = LinearSegmentedColormap.from_list(
    "bright_rainbow_soft",
    ["#FF9999",  # Soft red
     "#FFBF80",  # Soft orange
     "#FFFF99",  # Soft yellow
     "#99FF99",  # Soft green
     "#99CCFF",  # Soft blue
     "#CC99FF"]  # Soft purple
)


for gene in df_plot.columns:
    values = df_plot[gene].values.reshape(3, 3)  # 9 conditions → 3x3
    vmin, vmax = values.min(), values.max()      # Each gene has an independent color range
    plt.figure(figsize=(6, 5))
    sns.heatmap(
        values,
        annot=False, #Display specific numbers
        fmt=".2f",
        cmap=bright_rainbow_soft,
        xticklabels=False,
        yticklabels=False,
        vmin=vmin,
        vmax=vmax,
        linecolor='black',    # Grid border color
        linewidths=1.0        # Grid border width
    )
    plt.title(f"Heatmap of {gene} flux (Bright Red-Blue)")
    plt.tight_layout()
    plt.show()


# ===== Draw a nine grid using multiples =====

import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.colors import TwoSlopeNorm

# ===== Calculate log2 fold change =====
df_log2fc = df_plot.copy()
for gene in df_plot.columns:
    baseline_value = df_plot.loc["Baseline", gene]

    # Replace values less than or equal to 0 with 0.001
    adjusted = df_plot[gene].apply(lambda x: 0.001 if x <= 0 else x)
    baseline_value = 0.001 if baseline_value <= 0 else baseline_value

    # Calculate log2 fold change
    df_log2fc[gene] = np.log2(adjusted / baseline_value)

genes = df_log2fc.columns

# ===== Fixed color bar range [-2.5, 2.5]，Set the center point to 0 (unchanged=white) =====
vmin, vmax = -3.0, 3.0
center_value = 0
norm = TwoSlopeNorm(vmin=vmin, vcenter=center_value, vmax=vmax)

for gene in genes:
    values = df_log2fc[gene].values.reshape(3, 3)

    plt.figure(figsize=(6, 5))
    sns.heatmap(
        values,
        annot=False,
        cmap="bwr",       # Blue white red gradient
        norm=norm,
        xticklabels=False,
        yticklabels=False,
        linecolor='black',
        linewidths=1.5
    )
    plt.title(f"{gene} (log2 Fold Change)", fontsize=12)
    plt.tight_layout()
    plt.show()
