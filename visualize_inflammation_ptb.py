"""
Visualization of inflammation accumulation during pregnancy and PTB risk.

This script visualizes the mechanism by which vaginal microbiome states (CST)
during pregnancy lead to inflammation accumulation, which in turn increases
the risk of pre-term birth.

Based on pregnancy.py lines 184-209:
- Lines 184-192: Inflammation accumulation by trimester and CST
- Lines 198-209: Translation of inflammation score to relative PTB risk
"""

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec

# Set style
plt.style.use("default")

# ============================================================================
# PARAMETERS FROM pregnancy.py
# ============================================================================

# Inflammation cost per month by trimester and CST (lines 47-51)
inflammation_cost = {
    1: {1: 0, 3: 1.2, 4: 2},  # Trimester 1: CST1=0, CST3=1.2, CST4=2
    2: {1: 0, 3: 0.7, 4: 1.2},  # Trimester 2: CST1=0, CST3=0.7, CST4=1.2
    3: {1: 0, 3: 0, 4: 0},  # Trimester 3: No inflammation cost
}

# Inflammation score to relative risk mapping (lines 67-68)
inflammation_bins = np.array([0, 4, 8], dtype=float)
relative_risk = np.array([1, 1.25, 2], dtype=float)

# Duration of each trimester (in months)
trimester_duration = {1: 3, 2: 3, 3: 3}  # 9 months total

# ============================================================================
# HELPER FUNCTIONS
# ============================================================================


def calculate_inflammation_trajectory(cst_sequence):
    """
    Calculate inflammation accumulation over pregnancy given a CST sequence.

    Parameters
    ----------
    cst_sequence : list of tuples
        Each tuple is (trimester, cst_state, duration_months)
        Example: [(1, 4, 3), (2, 3, 3), (3, 1, 3)] means:
        - Trimester 1: CST4 for 3 months
        - Trimester 2: CST3 for 3 months
        - Trimester 3: CST1 for 3 months

    Returns
    -------
    months : array
        Month of pregnancy (1-9)
    inflammation : array
        Cumulative inflammation score at each month
    trimester_labels : array
        Trimester label for each month
    cst_labels : array
        CST state for each month
    """
    months = []
    inflammation = []
    trimester_labels = []
    cst_labels = []

    cumulative_inflammation = 0
    month_counter = 0

    for trimester, cst, duration in cst_sequence:
        for m in range(int(duration)):
            month_counter += 1
            # Add monthly inflammation cost
            cost = inflammation_cost.get(trimester, {}).get(cst, 0)
            cumulative_inflammation += cost

            months.append(month_counter)
            inflammation.append(cumulative_inflammation)
            trimester_labels.append(trimester)
            cst_labels.append(cst)

    return (
        np.array(months),
        np.array(inflammation),
        np.array(trimester_labels),
        np.array(cst_labels),
    )


def inflammation_to_risk(inflammation_score):
    """
    Convert inflammation score to relative PTB risk.

    Based on lines 199-206 of pregnancy.py using searchsorted.
    """
    bin_idx = np.searchsorted(inflammation_bins[1:], inflammation_score, side="left")
    return relative_risk[bin_idx]


# ============================================================================
# EXAMPLE TRAJECTORIES
# ============================================================================

# Define example pregnancy trajectories with different CST patterns
trajectories = {
    "Optimal (CST1 throughout)": [
        (1, 1, 3),
        (2, 1, 3),
        (3, 1, 3),  # CST1 throughout pregnancy
    ],
    "Good (CST1 after Tri 1)": [(1, 4, 3), (2, 1, 3), (3, 1, 3)],  # CST4→CST1 early
    "Moderate (CST3 Tri 1-2)": [
        (1, 3, 3),
        (2, 3, 3),
        (3, 1, 3),  # CST3 in critical trimesters
    ],
    "Poor (CST4 Tri 1-2)": [
        (1, 4, 3),
        (2, 4, 3),
        (3, 1, 3),  # CST4 in critical trimesters
    ],
    "Worst (CST4 throughout)": [
        (1, 4, 3),
        (2, 4, 3),
        (3, 4, 3),  # CST4 throughout (though Tri3 doesn't accumulate)
    ],
}

# Calculate trajectories
trajectory_data = {}
for name, seq in trajectories.items():
    months, infl, tri, cst = calculate_inflammation_trajectory(seq)
    final_infl = infl[-1]
    final_risk = inflammation_to_risk(final_infl)
    trajectory_data[name] = {
        "months": months,
        "inflammation": infl,
        "trimester": tri,
        "cst": cst,
        "final_inflammation": final_infl,
        "relative_risk": final_risk,
    }

# ============================================================================
# CREATE COMPREHENSIVE VISUALIZATION
# ============================================================================

fig = plt.figure(figsize=(18, 12))
gs = GridSpec(3, 3, figure=fig, hspace=0.35, wspace=0.3)

# Define colors
cst_colors = {1: "#2E7D32", 3: "#F57C00", 4: "#C62828"}  # Green, Orange, Red
trimester_colors = {1: "#E3F2FD", 2: "#BBDEFB", 3: "#90CAF9"}

# ============================================================================
# PANEL A: Inflammation Cost Matrix (Heatmap)
# ============================================================================
ax1 = fig.add_subplot(gs[0, 0])

# Create matrix for heatmap
cst_states = [1, 3, 4]
trimesters = [1, 2, 3]
cost_matrix = np.array(
    [[inflammation_cost[tri].get(cst, 0) for cst in cst_states] for tri in trimesters]
)

im = ax1.imshow(cost_matrix, cmap="YlOrRd", aspect="auto", vmin=0, vmax=2)

# Set ticks and labels
ax1.set_xticks(range(len(cst_states)))
ax1.set_xticklabels([f"CST {c}" for c in cst_states], fontsize=11)
ax1.set_yticks(range(len(trimesters)))
ax1.set_yticklabels([f"Trimester {t}" for t in trimesters], fontsize=11)

# Add text annotations
for i in range(len(trimesters)):
    for j in range(len(cst_states)):
        value = cost_matrix[i, j]
        color = "white" if value > 1.2 else "black"
        ax1.text(
            j,
            i,
            f"{value:.1f}",
            ha="center",
            va="center",
            color=color,
            fontsize=13,
            fontweight="bold",
        )

# Add colorbar
cbar = plt.colorbar(im, ax=ax1, pad=0.02)
cbar.set_label("Inflammation Cost\n(per month)", fontsize=10, fontweight="bold")

ax1.set_title(
    "A. Monthly Inflammation Cost by CST and Trimester",
    fontsize=13,
    fontweight="bold",
    pad=15,
)
# ax1.set_xlabel("Vaginal Microbiome State (CST)", fontsize=11, fontweight="bold")
ax1.set_ylabel("Pregnancy Trimester", fontsize=11, fontweight="bold")

# Add note
ax1.text(
    0.5,
    -0.35,
    "Note: Inflammation accumulates only in Trimesters 1-2\n(critical window for PTB risk)",
    ha="center",
    va="top",
    transform=ax1.transAxes,
    fontsize=9,
    style="italic",
    color="#555",
)

# ============================================================================
# PANEL B: Inflammation to Risk Mapping (Step Function)
# ============================================================================
ax2 = fig.add_subplot(gs[0, 1:])

# Create smooth range for visualization (max score is 12)
inflammation_range = np.linspace(0, 12, 1000)
risk_values = np.array([inflammation_to_risk(score) for score in inflammation_range])

# Plot step function
ax2.plot(
    inflammation_range, risk_values, linewidth=3, color="#1976D2", label="Risk Function"
)

# Add vertical lines at bin boundaries
for i, bin_val in enumerate(inflammation_bins[1:]):
    ax2.axvline(bin_val, color="gray", linestyle="--", alpha=0.5, linewidth=1.5)
    # Label the risk zones
    if i == 0:
        mid_point = (inflammation_bins[0] + bin_val) / 2
        ax2.text(
            mid_point,
            1.9,
            f"Low Risk\n(RR={relative_risk[i]:.2f}x)",
            ha="center",
            va="top",
            fontsize=10,
            fontweight="bold",
            bbox=dict(boxstyle="round", facecolor="#E8F5E9", alpha=0.8),
        )
    else:
        mid_point = (inflammation_bins[i] + bin_val) / 2
        ax2.text(
            mid_point,
            1.9,
            f"RR={relative_risk[i]:.2f}x",
            ha="center",
            va="top",
            fontsize=10,
            fontweight="bold",
            bbox=dict(boxstyle="round", facecolor="#FFEBEE", alpha=0.8),
        )

# Final risk zone (between last bin and max score of 12)
mid_point = (inflammation_bins[-1] + 12) / 2
ax2.text(
    mid_point,
    1.9,
    f"High Risk\n(RR={relative_risk[-1]:.2f}x)",
    ha="center",
    va="top",
    fontsize=10,
    fontweight="bold",
    bbox=dict(boxstyle="round", facecolor="#FFCDD2", alpha=0.8),
)

ax2.set_xlabel("Cumulative Inflammation Score", fontsize=12, fontweight="bold")
ax2.set_ylabel("Relative Risk of PTB", fontsize=12, fontweight="bold")
ax2.set_title(
    "B. Translation of Inflammation Score to Pre-term Birth Risk",
    fontsize=13,
    fontweight="bold",
    pad=15,
)
ax2.grid(True, alpha=0.3, linestyle="--")
ax2.set_xlim(0, 12)
ax2.set_ylim(0.8, 2.2)

# Add explanation text
ax2.text(
    0.98,
    0.05,
    "Risk threshold bins: [0-4) → RR=1.0x | [4-8) → RR=1.25x | ≥8 → RR=2.0x",
    transform=ax2.transAxes,
    ha="right",
    va="bottom",
    fontsize=9,
    style="italic",
    color="#555",
    bbox=dict(boxstyle="round", facecolor="white", alpha=0.8),
)

# ============================================================================
# PANELS C-G: Example Pregnancy Trajectories
# ============================================================================

# Sort trajectories by final inflammation for consistent ordering
sorted_traj = sorted(trajectory_data.items(), key=lambda x: x[1]["final_inflammation"])

for idx, (name, data) in enumerate(sorted_traj):
    ax = fig.add_subplot(gs[1 + idx // 3, idx % 3])

    months = data["months"]
    inflammation = data["inflammation"]
    cst = data["cst"]
    trimester = data["trimester"]

    # Plot inflammation accumulation with segments colored by CST
    for i in range(len(months) - 1):
        color = cst_colors[cst[i]]
        ax.plot(
            months[i : i + 2],
            inflammation[i : i + 2],
            color=color,
            linewidth=3,
            alpha=0.8,
        )

    # Add markers at each month
    for i in range(len(months)):
        ax.scatter(
            months[i],
            inflammation[i],
            color=cst_colors[cst[i]],
            s=80,
            edgecolor="black",
            linewidth=1,
            zorder=5,
        )

    # Shade trimester backgrounds
    ax.axvspan(0, 3, alpha=0.15, color=trimester_colors[1], label="Trimester 1")
    ax.axvspan(3, 6, alpha=0.15, color=trimester_colors[2], label="Trimester 2")
    ax.axvspan(6, 9, alpha=0.15, color=trimester_colors[3], label="Trimester 3")

    # Add critical window annotation
    ax.axvspan(0, 6, alpha=0.05, color="red", linewidth=0)
    ax.text(
        3,
        10,
        "Critical Window",
        ha="center",
        va="center",
        fontsize=9,
        bbox=dict(boxstyle="round", facecolor="#FFEBEE", alpha=0.7),
        fontweight="bold",
    )

    # Add risk threshold lines
    for threshold in inflammation_bins[1:]:
        ax.axhline(threshold, color="gray", linestyle=":", alpha=0.4, linewidth=1)

    # Formatting
    ax.set_xlabel("Month of Pregnancy", fontsize=10, fontweight="bold")
    ax.set_ylabel("Cumulative\nInflammation", fontsize=10, fontweight="bold")

    # Title with final stats
    title = f"{chr(67+idx)}. {name}\n"
    title += f'Final Score: {data["final_inflammation"]:.1f} → PTB Risk: {data["relative_risk"]:.1f}x'
    ax.set_title(title, fontsize=11, fontweight="bold", pad=10)

    ax.set_xlim(0, 9.5)
    ax.set_ylim(-0.5, 13)
    ax.grid(True, alpha=0.3, linestyle="--", axis="y")
    ax.set_xticks(range(0, 10))

# ============================================================================
# LEGEND (bottom right)
# ============================================================================
ax_legend = fig.add_subplot(gs[2, 2])
ax_legend.axis("off")

# CST legend
cst_patches = [
    mpatches.Patch(
        color=cst_colors[1], label="CST 1 (Lactobacillus-dominant, healthy)"
    ),
    mpatches.Patch(color=cst_colors[3], label="CST 3 (Intermediate dysbiosis)"),
    mpatches.Patch(color=cst_colors[4], label="CST 4 (Bacterial vaginosis)"),
]

# Risk legend
risk_text = [
    "Inflammation Score → PTB Risk:",
    "  • 0-4: Baseline risk (RR = 1.0x)",
    "  • 4-8: Elevated risk (RR = 1.25x)",
    "  • ≥8: High risk (RR = 2.0x)",
    "",
    "Key Mechanism:",
    "  • Inflammation accumulates ONLY",
    "    during Trimesters 1-2",
    "  • CST4 (BV) causes highest cost",
    "  • CST1 (healthy) causes no cost",
    "  • Total score at delivery determines",
    "    PTB risk",
]

# Add CST legend
legend1 = ax_legend.legend(
    handles=cst_patches,
    loc="upper left",
    frameon=True,
    fontsize=10,
    title="Vaginal Microbiome States",
    title_fontsize=11,
)
legend1.get_frame().set_facecolor("white")
legend1.get_frame().set_alpha(0.9)

# Add risk information as text
risk_text_str = "\n".join(risk_text)
ax_legend.text(
    0,
    0.5,
    risk_text_str,
    transform=ax_legend.transAxes,
    fontsize=9.5,
    verticalalignment="top",
    family="monospace",
    bbox=dict(boxstyle="round", facecolor="#FFF9C4", alpha=0.8),
)

# ============================================================================
# MAIN TITLE
# ============================================================================
fig.suptitle(
    "Inflammation Accumulation During Pregnancy and Pre-term Birth Risk Mechanism",
    fontsize=16,
    fontweight="bold",
    y=0.995,
)

# Save figure
plt.savefig("results/inflammation_ptb_mechanism.png", dpi=300, bbox_inches="tight")
print("\nVisualization saved to: results/inflammation_ptb_mechanism.png")

# ============================================================================
# PRINT SUMMARY TABLE
# ============================================================================
print("\n" + "=" * 80)
print("SUMMARY: Pregnancy Trajectories and PTB Risk")
print("=" * 80)
print(f"{'Trajectory':<30} {'Final Inflammation':<20} {'Relative PTB Risk':<15}")
print("-" * 80)
for name, data in sorted_traj:
    print(
        f"{name:<30} {data['final_inflammation']:>10.1f} {data['relative_risk']:>20.1f}x"
    )

print("\n" + "=" * 80)
print("KEY INSIGHTS")
print("=" * 80)
print("1. Inflammation accumulates ONLY during Trimesters 1-2 (critical window)")
print("2. CST4 (BV) has highest inflammation cost, especially in Trimester 1")
print("3. CST1 (healthy) has ZERO inflammation cost in all trimesters")
print("4. Final inflammation score at delivery determines PTB risk")
print("5. Protecting women during early pregnancy (Tri 1-2) is critical")
print("\nThis explains why LBP interventions are most effective when they:")
print("  • Shift CST from 4→1 early in pregnancy")
print("  • Maintain stable CST1 through Trimesters 1-2")
print("  • Duration matters: longer protection = less inflammation = lower PTB risk")
print("=" * 80)

# plt.show()
