"""
Recreate the ZAF HIV forecast figure with LBP simulation data.

This script:
1. Extracts approximate values from the original ZAF subplot
2. Loads LBP simulation data (baseline/no LBP scenario)
3. Creates a figure comparing the two forecast scenarios with LBP baseline
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import sciris as sc
from pathlib import Path

# ============================================================================
# PART 1: Extract approximate values from the ZAF subplot
# ============================================================================
print("Extracting values from ZAF subplot...")

# Approximate values extracted from the image (ZAF top-right panel)
# Years from ~2015 to 2050
zaf_years = np.array([2015, 2020, 2025, 2030, 2035, 2040, 2045, 2050])

# AVENIR scenario (green line) - reading from the plot
# Values appear to start around 210k in 2015, drop to ~175k by 2020, then gradually decline
avenir_infections = np.array([210000, 175000, 165000, 160000, 155000, 150000, 145000, 140000])

# IHME scenario (orange line) - reading from the plot
# Starts around 350k in 2015, peaks slightly, then declines
ihme_infections = np.array([350000, 360000, 340000, 320000, 310000, 300000, 285000, 260000])

print(f"  AVENIR range: {avenir_infections.min():,.0f} - {avenir_infections.max():,.0f}")
print(f"  IHME range: {ihme_infections.min():,.0f} - {ihme_infections.max():,.0f}")

# ============================================================================
# PART 2: Load LBP simulation data
# ============================================================================
print("\nLoading LBP simulation data...")

# Load the LBP population valuation results
lbp_data = sc.loadobj("results/lbp_population_valuation_results_uncertainty.obj")

# Extract "No LBP" baseline scenarios across all seeds
no_lbp_scenarios = [item for item in lbp_data if item['label'] == 'No LBP']

print(f"  Found {len(no_lbp_scenarios)} 'No LBP' baseline simulations")

# Extract annual HIV infections for all seeds
years_lbp = None
infections_by_seed = []

for sim in no_lbp_scenarios:
    years_lbp = sim['yearvec'].values
    # Get annual new infections
    annual_infections = sim['new_hiv_infections'].values
    infections_by_seed.append(annual_infections)

# Convert to array for easier computation
infections_by_seed = np.array(infections_by_seed)

# Calculate median and percentiles across seeds
infections_median = np.percentile(infections_by_seed, 50, axis=0)
infections_p5 = np.percentile(infections_by_seed, 5, axis=0)
infections_p95 = np.percentile(infections_by_seed, 95, axis=0)

print(f"  LBP years: {years_lbp.min():.0f} - {years_lbp.max():.0f}")
print(f"  LBP infections range (median): {infections_median.min():,.0f} - {infections_median.max():,.0f}")

# ============================================================================
# PART 3: Create the comparison figure
# ============================================================================
print("\nCreating comparison figure...")

# Subset data to appropriate year range
YEAR_START = 2020
YEAR_END = 2050

# Subset ZAF forecast data
zaf_mask = (zaf_years >= YEAR_START) & (zaf_years <= YEAR_END)
zaf_years_subset = zaf_years[zaf_mask]
avenir_infections_subset = avenir_infections[zaf_mask]
ihme_infections_subset = ihme_infections[zaf_mask]

# Subset Starsim data to year range and exclude last year (2050)
lbp_mask = (years_lbp >= YEAR_START) & (years_lbp < YEAR_END)
years_lbp_subset = years_lbp[lbp_mask]
infections_median_subset = infections_median[lbp_mask]
infections_p5_subset = infections_p5[lbp_mask]
infections_p95_subset = infections_p95[lbp_mask]

print(f"  ZAF data subset: {zaf_years_subset.min():.0f} - {zaf_years_subset.max():.0f}")
print(f"  Starsim data subset: {years_lbp_subset.min():.0f} - {years_lbp_subset.max():.0f}")

fig, ax = plt.subplots(1, 1, figsize=(10, 7))

# Plot the two forecast scenarios from the original figure (subset)
ax.plot(zaf_years_subset, avenir_infections_subset, color='#2ca02c', linewidth=2.5,
        label='AVENIR forecast', marker='o', markersize=5)
ax.plot(zaf_years_subset, ihme_infections_subset, color='#ff7f0e', linewidth=2.5,
        label='IHME forecast', marker='o', markersize=5)

# Plot LBP baseline (No LBP) with uncertainty (subset data)
ax.plot(years_lbp_subset, infections_median_subset, color='#1f77b4', linewidth=3,
        label='IDM model', zorder=10)
ax.fill_between(years_lbp_subset, infections_p5_subset, infections_p95_subset,
                color='#1f77b4', alpha=0.2,
                label='IDM model 90% UI')

# Formatting
ax.set_xlabel('Year', fontsize=14, fontweight='bold')
ax.set_ylabel('Annual New HIV Infections', fontsize=14, fontweight='bold')
ax.set_title('South Africa HIV Incidence: Forecasts vs IDM Model',
             fontsize=16, fontweight='bold', pad=20)

# Format y-axis with thousands separator
ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda x, p: f'{int(x/1000):,}k'))

ax.grid(True, alpha=0.3)
ax.legend(fontsize=11, loc='upper right', frameon=True)

plt.tight_layout()

# Save to output directory
output_file = 'results/20251215/zaf_forecast_comparison_with_lbp.png'
output_path = Path(output_file)
output_path.parent.mkdir(parents=True, exist_ok=True)
plt.savefig(output_path, dpi=150, bbox_inches='tight')
print(f"\nFigure saved to: {output_path}")

plt.show()

# ============================================================================
# PART 4: Print comparison statistics
# ============================================================================
print("\n" + "="*80)
print("COMPARISON STATISTICS")
print("="*80)

# Find overlapping years
overlap_start = max(zaf_years.min(), years_lbp.min())
overlap_end = min(zaf_years.max(), years_lbp.max())

print(f"\nOverlap period: {overlap_start:.0f} - {overlap_end:.0f}")

# Compare at key years
key_years = [2020, 2030, 2040, 2050]
for year in key_years:
    if year in zaf_years and year in years_lbp:
        avenir_val = avenir_infections[zaf_years == year][0]
        ihme_val = ihme_infections[zaf_years == year][0]

        # Find closest year in LBP data
        idx = np.argmin(np.abs(years_lbp - year))
        lbp_val = infections_median[idx]
        lbp_p5 = infections_p5[idx]
        lbp_p95 = infections_p95[idx]

        print(f"\nYear {year}:")
        print(f"  AVENIR:    {avenir_val:>10,.0f}")
        print(f"  IHME:      {ihme_val:>10,.0f}")
        print(f"  IDM model: {lbp_val:>10,.0f} [{lbp_p5:>10,.0f} - {lbp_p95:>10,.0f}]")
        print(f"  IDM vs AVENIR: {(lbp_val/avenir_val - 1)*100:+.1f}%")
        print(f"  IDM vs IHME:   {(lbp_val/ihme_val - 1)*100:+.1f}%")

print("\n" + "="*80)
print("DONE")
print("="*80)
