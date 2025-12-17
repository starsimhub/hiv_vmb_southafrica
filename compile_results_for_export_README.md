# HIV VMB Simulation Results Export Guide

## Overview

The `compile_results_for_export.py` script consolidates results from multiple HIV vaginal microbiome (VMB) simulation analyses into a single CSV file for analysis and external sharing.

**Output filename format:** `hiv_vmb_results_<date>.csv` (e.g., `hiv_vmb_results_dec01.csv`)

## What's Included

The script compiles results from four different sensitivity analyses:
1. **Main analysis** - Primary LBP population valuation scenarios
2. **Stability sensitivity** - Varying VMB stability parameters
3. **Introduction year sensitivity** - Different LBP intervention start years
4. **Prenatal LBP sensitivity** - LBP without BV requirement scenarios

## CSV Structure

The output is in **long format** with one row per timepoint per simulation scenario. Each simulation includes annual data from 1990 to the final simulation year.

### Identifying Columns (Metadata)

| Column | Type | Description |
|--------|------|-------------|
| `analysis_type` | String | Which analysis: `"main"`, `"stability"`, `"intro_year"`, or `"prenatal_lbp"` |
| `label` | String | Scenario description (e.g., "Eff=80%, Mean Dur=18m") |
| `efficacy` | Float | LBP efficacy (e.g., 0.8 = 80%) |
| `duration` | Float | Mean LBP protection duration in months |
| `stability` | Float | VMB stability parameter |
| `intro_year` | Integer | Year LBP intervention was introduced |
| `seed` | Integer | Random seed for this simulation run (for uncertainty analysis) |
| `year` | Float | Calendar year for this data point |

### Outcome Columns

#### HIV Infections (by age group)
All age-stratified HIV infection counts are for **all sexes combined**:

| Column | Age Range |
|--------|-----------|
| `new_hiv_0_15` | Ages 0-15 |
| `new_hiv_15_20` | Ages 15-20 |
| `new_hiv_20_25` | Ages 20-25 |
| `new_hiv_25_30` | Ages 25-30 |
| `new_hiv_30_35` | Ages 30-35 |
| `new_hiv_35_50` | Ages 35-50 |
| `new_hiv_50_65` | Ages 50-65 |
| `new_hiv_65_100` | Ages 65-100 |

- **`new_hiv_total`**: Total new HIV infections (all ages, all sexes)

#### Other Health Outcomes
- **`new_ptbs`**: New preterm births

#### Treatment Counts
- **`mtz_treatments`**: Number of metronidazole treatments administered (all contexts)
- **`mtz_treatments_pregnant`**: Number of metronidazole treatments to pregnant women
- **`lbp_treatments`**: Number of LBP (live biotherapeutic product) treatments administered

**Note:** For baseline scenarios without LBP intervention, `lbp_treatments` will be 0.

## Working with the Data

### Example: Comparing Scenarios

To compare a baseline vs. intervention scenario:

```python
import pandas as pd

df = pd.read_csv('hiv_vmb_results_dec01.csv')

# Get a specific analysis and seed
analysis_data = df[(df['analysis_type'] == 'main') & (df['seed'] == 0)]

# Compare baseline vs intervention
baseline = analysis_data[analysis_data['label'].str.contains('Baseline')]
intervention = analysis_data[analysis_data['label'].str.contains('Eff=80%')]

# Calculate averted infections
total_baseline_hiv = baseline.groupby('year')['new_hiv_total'].sum()
total_intervention_hiv = intervention.groupby('year')['new_hiv_total'].sum()
averted = total_baseline_hiv - total_intervention_hiv
```

### Example: Aggregating Across Uncertainty

Each unique `seed` represents one simulation run from the uncertainty analysis:

```python
# Aggregate across all uncertainty runs for a specific scenario
scenario = df[(df['analysis_type'] == 'main') &
              (df['label'] == 'Eff=80%, Mean Dur=18m')]

# Calculate mean and 95% CI by year
summary = scenario.groupby('year')['new_hiv_total'].agg(['mean',
                                                          lambda x: x.quantile(0.025),
                                                          lambda x: x.quantile(0.975)])
summary.columns = ['mean', 'lower_95ci', 'upper_95ci']
```

### Example: Age-Stratified Analysis

```python
# Sum all age-stratified HIV infections
age_columns = [col for col in df.columns if col.startswith('new_hiv_') and
               col not in ['new_hiv_total']]

# Get total infections by age group for year 2035
year_2035 = df[df['year'] == 2035]
age_distribution = year_2035[age_columns].sum()
```

## Important Notes

1. **Units**: All counts are absolute numbers (not rates or per capita)

2. **Time periods**: The `year` column represents the calendar year, with data typically spanning 1990 to 2050+

3. **Missing values**:
   - Baseline scenarios will have `lbp_treatments = 0`
   - Some metadata fields (e.g., `efficacy`, `duration`) may be `None/NaN` for baseline scenarios

4. **Data size**: The file can be large (10+ MB) with hundreds of thousands of rows (one per year × scenarios × uncertainty runs)

5. **Sorting**: Data is sorted by `analysis_type`, `seed`, `label`, then `year` for easier navigation

## Quality Checks

When loading the data, verify:
- Years span the expected range (typically 1990-2050+)
- Each scenario has data for all years
- Treatment counts are 0 before intervention introduction year
- HIV infection totals approximately equal sum of age-stratified infections

## Questions?

For questions about:
- **The simulation model**: See the main project README
- **Specific analysis parameters**: Check the corresponding analysis script (e.g., `lbp_population_valuation.py`)
- **Data processing**: Contact the script author or review [compile_results_for_export.py](compile_results_for_export.py)

---
**Last updated:** December 2025
