import cobra
import pandas as pd
import numpy as np
from cobra.flux_analysis import pfba
import matplotlib.pyplot as plt
import seaborn as sns

# =========================
# parameter
# =========================
MODEL_FILE = "GA03.xml"
BIOMASS_ID = "BIOMASS_M5GB1"
TARGET_RXNS = ["FBA", "PFK_ppi"]
FOLD = 5.0
BASELINE_THRESHOLD = 1e-6   # baseline = 0 Filter threshold

# =========================
# Function: Running the Model
# =========================
def run_model(fold):
    model = cobra.io.read_sbml_model(MODEL_FILE)

    # ----- Fix biomass -----
    biomass = model.reactions.get_by_id(BIOMASS_ID)
    biomass.lower_bound = 0.1
    biomass.upper_bound = 0.1

    # ----- Unlock CH4 -----
    if "CH4tep" in model.reactions:
        ch4tep = model.reactions.get_by_id("CH4tep")
        ch4tep.lower_bound = -1000
        ch4tep.upper_bound = 1000

    for ex in ["EX_ch4_e", "EX_ch4_p"]:
        if ex in model.reactions:
            model.reactions.get_by_id(ex).lower_bound = -1000
            model.reactions.get_by_id(ex).upper_bound = 1000

    # ----- baseline pFBA -----
    sol_base = pfba(model)
    if sol_base.status != "optimal":
        raise RuntimeError("Baseline pFBA failed")

    # ----- Fix FBA / PFK_ppi = baseline × fold -----
    for rxn_id in TARGET_RXNS:
        rxn = model.reactions.get_by_id(rxn_id)
        base_flux = sol_base.fluxes[rxn_id]
        target_flux = base_flux * fold

        rxn.lower_bound = target_flux
        rxn.upper_bound = target_flux

    # ----- pFBA again -----
    sol = pfba(model)
    if sol.status != "optimal":
        raise RuntimeError(f"pFBA failed at fold={fold}")

    return sol


# =========================
# Run baseline (1x) 和 5x
# =========================
sol_1x = run_model(1.0)
sol_5x = run_model(FOLD)

# =========================
# Construct flux DataFrame
# =========================
df_flux = pd.DataFrame({
    "Reaction": sol_1x.fluxes.index,
    "Flux_1x": sol_1x.fluxes.values,
    "Flux_5x": sol_5x.fluxes.values
})

# =========================
# Filter the reaction of baseline = 0
# =========================
df_flux = df_flux[
    df_flux["Flux_1x"].abs() >= BASELINE_THRESHOLD
].copy()

# =========================
# Calculate log2 Fold Change
# =========================
epsilon = 1e-9
df_flux["log2FC"] = np.log2(
    (df_flux["Flux_5x"].abs() + epsilon) /
    (df_flux["Flux_1x"].abs() + epsilon)
)

df_flux["Abs_log2FC"] = df_flux["log2FC"].abs()

# =========================
# Top 30
# =========================
df_top = df_flux.sort_values(
    "Abs_log2FC", ascending=False
).head(30)

print("\n=== Top 30 reactions (baseline ≠ 0, log2FC) ===")
print(df_top[["Reaction", "Flux_1x", "Flux_5x", "log2FC"]])

# =========================
# Check germacreneA & CH4
# =========================
germ_rxn = df_flux["Reaction"].str.lower().str.contains("germacrene")
if germ_rxn.any():
    print("\n=== GermacreneA related reactions ===")
    print(df_flux[germ_rxn][["Reaction", "Flux_1x", "Flux_5x", "log2FC"]])

if "EX_ch4_e" in sol_1x.fluxes.index:
    print(
        f"\nCH4 uptake: "
        f"1x = {sol_1x.fluxes['EX_ch4_e']:.4f}, "
        f"5x = {sol_5x.fluxes['EX_ch4_e']:.4f}"
    )

# =========================
# Draw log2FC heatmap
# =========================
plt.figure(figsize=(8, 12))

sns.heatmap(
    df_top[["log2FC"]],
    annot=True,
    cmap="seismic",   # red ↔ blue
    center=0,
    vmin=-10,        # <= -10 Press all to blue
    vmax=10,         # >= +10 Press all to red
    yticklabels=df_top["Reaction"],
    cbar_kws={"label": "log2 Fold Change"}
)


plt.title(
    "Top 30 Flux Changes\n"
    "5× FBA + 5× PFK_ppi vs baseline (pFBA)\n"
    "baseline flux ≠ 0"
)
plt.xlabel("log2 Fold Change")
plt.ylabel("Reaction")

plt.tight_layout()
plt.show()

