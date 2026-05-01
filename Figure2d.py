import cobra
import matplotlib.pyplot as plt
import numpy as np

# ==========================
# Load Model & Basic Settings
# ==========================
model_raw = cobra.io.read_sbml_model("GA03.xml")

# Ensure the existence of export reaction for germacreneA_c
if "EX_germacreneA_c" not in model_raw.reactions:
    m = model_raw.metabolites.get_by_id("germacreneA_c")
    ex_rxn = cobra.Reaction("EX_germacreneA_c")
    ex_rxn.name = "Export germacreneA_c"
    ex_rxn.lower_bound = 0
    ex_rxn.upper_bound = 1000
    ex_rxn.add_metabolites({m: -1})
    model_raw.add_reactions([ex_rxn])

# Set the target as germacreneA_c export
model_raw.objective = "EX_germacreneA_c"

# Methane input
if "EX_ch4_e" in model_raw.reactions:
    model_raw.reactions.get_by_id("EX_ch4_e").lower_bound = -1000
if "EX_ch4_p" in model_raw.reactions:
    model_raw.reactions.get_by_id("EX_ch4_p").lower_bound = -1000

# Fixed biomass
biomass_rxn = model_raw.reactions.get_by_id("BIOMASS_M5GB1")
biomass_rxn.lower_bound = 0.1
biomass_rxn.upper_bound = 0.1

# Limit IPDPS
ipdps = model_raw.reactions.get_by_id("IPDPS")
ipdps.lower_bound = 0
ipdps.upper_bound = 0.1

# ==========================
# Scan PFK_ppi × FBA
# ==========================
levels = np.arange(0, 3.1, 0.05)  # 0 → 3.0，step size 0.1

PFK_list = list(levels)
FBA_list = list(levels)

# Used to record results (two-dimensional matrix)
heat_matrix = np.zeros((len(PFK_list), len(FBA_list)))

for i, pfk_ub in enumerate(PFK_list):
    for j, fba_ub in enumerate(FBA_list):

        # Copy the model every time to avoid contamination
        model = model_raw.copy()

        pfk = model.reactions.get_by_id("PFK_ppi")
        fba = model.reactions.get_by_id("FBA")

        # 设Set upper and lower limits (allowing bidirectional)
        pfk.upper_bound = pfk_ub
        pfk.lower_bound = -pfk_ub

        fba.upper_bound = fba_ub
        fba.lower_bound = -fba_ub

        # Solve
        sol = model.optimize()

        if sol.status == "optimal":
            heat_matrix[i, j] = sol.objective_value
        else:
            heat_matrix[i, j] = 0

        print(f"PFK = {i:.2f}", i, f"FBA = {j:.2f}", j, f"Germacrene A = {j:.2f}", f"Germacrene A = {heat_matrix[i, j]:.2f}")

# ==========================
# Draw a 2D heatmap
# ==========================
plt.figure(figsize=(8, 6))

plt.imshow(
    heat_matrix,
    origin='lower',
    cmap='viridis',
    extent=[min(FBA_list), max(FBA_list), min(PFK_list), max(PFK_list)],
    aspect='auto'
)

plt.colorbar(label="germacreneA_c Flux")

plt.xticks(FBA_list)
plt.yticks(PFK_list)

plt.xlabel("FBA Upper Bound")
plt.ylabel("PFK_ppi Upper Bound")
plt.title("germacreneA Production Response to PFK_ppi × FBA Overexpression")

plt.tight_layout()
plt.show()

# ==========================
# Output matrix data (optional)
# ==========================
print("\n2D heatmap matrix（PFK_ppi × FBA → germacreneA flux）：")
print(heat_matrix)


# Generate scatter coordinates
X, Y = np.meshgrid(FBA_list, PFK_list)

x_vals = X.flatten()
y_vals = Y.flatten()
z_vals = heat_matrix.flatten()  # germacreneA titer

plt.figure(figsize=(8, 6))

scatter = plt.scatter(
    x_vals,
    y_vals,
    c=z_vals,            # Use color to represent product flux
    s=(z_vals+0.001)*300, # Express flux in size, optional
    cmap="viridis",
    alpha=0.85,
    edgecolors="k"
)

plt.colorbar(scatter, label="germacreneA_c Flux")

plt.xlabel("FBA Upper Bound")
plt.ylabel("PFK_ppi Upper Bound")
plt.title("germacreneA Production (Scatter Plot)\nPFK_ppi × FBA Overexpression")

plt.xticks(FBA_list)
plt.yticks(PFK_list)

plt.grid(True, linestyle="--", alpha=0.5)

plt.tight_layout()
plt.show()

# ==========================
# Draw a 2D scatter plot
# ==========================
import matplotlib
matplotlib.rcParams['font.family'] = 'Arial'
matplotlib.rcParams['font.size'] = 14

plt.figure(figsize=(10, 8))

# Generate scatter coordinates
X, Y = np.meshgrid(FBA_list, PFK_list)
x_vals = X.flatten()
y_vals = Y.flatten()
z_vals = heat_matrix.flatten()  # germacreneA titer

# Calculate scatter size - increase multiple and adjust formula
# Method 1: Simple linear scaling
size_multiplier = 500  # Increase this value to amplify the overall scatter
min_size = 100  # Minimum scatter size

# Standardize z_vals to the range of [0, 1]
z_normalized = (z_vals - np.min(z_vals)) / (np.max(z_vals) - np.min(z_vals) + 1e-8)

# Calculate the scatter size (minimum value+standardized value * multiple)
s_sizes = min_size + z_normalized * size_multiplier

# Create scatter plot
scatter = plt.scatter(
    x_vals,
    y_vals,
    c=z_vals,            # Use color to represent product flux
    s=50,           # Use calculated size
    cmap="viridis",
    alpha=0.9,           # Increase transparency to 0.9
    edgecolors='none'    # Remove the edge contour
)

# Set color bar
cbar = plt.colorbar(scatter)
cbar.set_label("Germacrene A Flux", fontsize=14, fontname='Arial')
cbar.ax.tick_params(labelsize=12)
for label in cbar.ax.get_yticklabels():
    label.set_fontname('Arial')

# Set horizontal and vertical labels and titles
plt.xlabel("FBA Upper Bound", fontsize=14, fontname='Arial')
plt.ylabel("PFK_ppi Upper Bound", fontsize=14, fontname='Arial')
plt.title("Germacrene A Production Response to PFK_ppi × FBA Overexpression",
          fontsize=16, fontname='Arial', fontweight='bold')

# Set coordinate axis scale - display an integer scale every 1
plt.xticks(FBA_list[::1], fontname='Arial')  # If FBA_list is a continuous integer, use it directly
plt.yticks(PFK_list[::1], fontname='Arial')  # If PFK_list is a continuous integer, use it directly

# Use the following method when integer scales are displayed with intervals of 1：
# Obtain the scale range
x_min, x_max = min(FBA_list), max(FBA_list)
y_min, y_max = min(PFK_list), max(PFK_list)

# Generate integer scales (with intervals of 1)
x_ticks = list(range(int(x_min), int(x_max) + 1, 1))
y_ticks = list(range(int(y_min), int(y_max) + 1, 1))

# Set scale
plt.xticks(x_ticks, fontsize=12, fontname='Arial')
plt.yticks(y_ticks, fontsize=12, fontname='Arial')

# Set grid
plt.grid(True, linestyle="--", alpha=0.3)

# Set coordinate axis range
plt.xlim(min(FBA_list) - 0.5, max(FBA_list) + 0.5)
plt.ylim(min(PFK_list) - 0.5, max(PFK_list) + 0.5)

plt.tight_layout()
plt.show()

# ==========================
# Output matrix data (optional)
# ==========================
print("\n2D heatmap matrix（PFK_ppi × FBA → germacreneA flux）：")
print(heat_matrix)