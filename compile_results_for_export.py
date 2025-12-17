"""
Compile all HIV VMB simulation results into a single CSV file for external sharing.

This script reads results from:
- Main LBP analysis
- Threshold sensitivity analysis
- Stability sensitivity analysis
- Introduction year sensitivity analysis
- Prenatal LBP (no BV required) sensitivity analysis

Output: CSV file with time series data including metadata for each scenario.
"""

import sciris as sc
import pandas as pd
import numpy as np
from datetime import datetime

# Define results file paths
RESULTS_FILES = {
    "main": "results/lbp_population_valuation_results_uncertainty.obj",
    "stability": "results/lbp_stability_sensitivity_results_uncertainty.obj",
    "intro_year": "results/lbp_intro_year_sensitivity_results_uncertainty.obj",
    "prenatal_lbp": "results/lbp_prenatal_no_bv_sensitivity_results_uncertainty.obj",
}


def load_results(file_path, analysis_type):
    """Load results from a file and add analysis type label."""
    try:
        results = sc.loadobj(file_path)
        print(f"Loaded {len(results)} simulations from {file_path}")
        return results, analysis_type
    except FileNotFoundError:
        print(f"Warning: {file_path} not found, skipping...")
        return [], analysis_type


def extract_timeseries_data(result_dict, analysis_type):
    """
    Extract time series data from a single simulation result.

    Returns a list of dictionaries, one per timepoint.
    """
    # Get metadata
    metadata = result_dict["metadata"]
    efficacy = metadata.get("efficacy", None)
    duration = metadata.get("duration", None)
    stability = metadata.get("stability", None)
    intro_year = metadata.get("intro_year", None)
    seed = metadata.get("seed", None)
    label = result_dict.get("label", "")

    # Get time series data
    years = result_dict.get("years", result_dict.get("yearvec", []))

    # Age-stratified HIV infections (overall, not sex-specific)
    new_hiv_0_15 = result_dict.get("new_hiv_infections_0_15", np.zeros(len(years)))
    new_hiv_15_20 = result_dict.get("new_hiv_infections_15_20", np.zeros(len(years)))
    new_hiv_20_25 = result_dict.get("new_hiv_infections_20_25", np.zeros(len(years)))
    new_hiv_25_30 = result_dict.get("new_hiv_infections_25_30", np.zeros(len(years)))
    new_hiv_30_35 = result_dict.get("new_hiv_infections_30_35", np.zeros(len(years)))
    new_hiv_35_50 = result_dict.get("new_hiv_infections_35_50", np.zeros(len(years)))
    new_hiv_50_65 = result_dict.get("new_hiv_infections_50_65", np.zeros(len(years)))
    new_hiv_65_100 = result_dict.get("new_hiv_infections_65_100", np.zeros(len(years)))

    # Overall HIV infections
    new_hiv_total = result_dict.get("new_hiv_infections", np.zeros(len(years)))

    # PTBs
    new_ptbs = result_dict.get("new_ptbs", np.zeros(len(years)))

    # Treatments
    mtz_treatments = result_dict.get("mtz_treatments", np.zeros(len(years)))
    mtz_treatments_pregnant = result_dict.get(
        "mtz_treatments_pregnant", np.zeros(len(years))
    )
    lbp_treatments = result_dict.get("lbp_treatments", np.zeros(len(years)))

    # Handle None values for treatments (baseline scenarios)
    if mtz_treatments_pregnant is None:
        mtz_treatments_pregnant = np.zeros(len(years))
    if lbp_treatments is None:
        lbp_treatments = np.zeros(len(years))

    # Create a record for each timepoint
    records = []
    for i, year in enumerate(years):
        record = {
            # Metadata
            "analysis_type": analysis_type,
            "label": label,
            "efficacy": efficacy,
            "duration": duration,
            "stability": stability,
            "intro_year": intro_year,
            "seed": seed,
            # Time
            "year": year,
            # HIV infections by age
            "new_hiv_0_15": new_hiv_0_15[i],
            "new_hiv_15_20": new_hiv_15_20[i],
            "new_hiv_20_25": new_hiv_20_25[i],
            "new_hiv_25_30": new_hiv_25_30[i],
            "new_hiv_30_35": new_hiv_30_35[i],
            "new_hiv_35_50": new_hiv_35_50[i],
            "new_hiv_50_65": new_hiv_50_65[i],
            "new_hiv_65_100": new_hiv_65_100[i],
            # HIV infections - Total
            "new_hiv_total": new_hiv_total[i],
            # PTBs
            "new_ptbs": new_ptbs[i],
            # Treatments
            "mtz_treatments": mtz_treatments[i],
            "mtz_treatments_pregnant": mtz_treatments_pregnant[i],
            "lbp_treatments": lbp_treatments[i],
        }
        records.append(record)

    return records


def main():
    """Main function to compile all results into a single CSV."""

    print("=" * 80)
    print("Compiling HIV VMB Simulation Results")
    print("=" * 80)

    all_records = []

    # Load and process each set of results
    for analysis_name, file_path in RESULTS_FILES.items():
        print(f"\nProcessing {analysis_name} analysis...")
        results, analysis_type = load_results(file_path, analysis_name)

        for result_dict in results:
            records = extract_timeseries_data(result_dict, analysis_type)
            all_records.extend(records)

    # Create DataFrame
    print(f"\nCreating DataFrame with {len(all_records)} total records...")
    df = pd.DataFrame(all_records)

    # Sort by analysis type, seed, label, and year
    df = df.sort_values(["analysis_type", "seed", "label", "year"]).reset_index(
        drop=True
    )

    # Generate output filename with today's date
    today = datetime.now().strftime("%b%d").lower()
    output_file = f"hiv_vmb_results_{today}.csv"

    # Save to CSV
    df.to_csv(output_file, index=False)

    print("\n" + "=" * 80)
    print(f"Results compiled successfully!")
    print(f"Output file: {output_file}")
    print(f"Total records: {len(df):,}")
    print(
        f"Total simulations: {df.groupby(['analysis_type', 'seed', 'label']).ngroups}"
    )
    print(f"Year range: {df['year'].min():.0f} - {df['year'].max():.0f}")
    print("\nAnalysis type breakdown:")
    print(df.groupby("analysis_type")["seed"].nunique().to_string())
    print("=" * 80)

    # Display summary statistics
    print("\nSummary of key variables (across all years and scenarios):")
    summary_cols = [
        "new_hiv_total",
        "new_ptbs",
        "mtz_treatments",
        "mtz_treatments_pregnant",
        "lbp_treatments",
    ]
    print(df[summary_cols].describe().round(2).to_string())

    return df


if __name__ == "__main__":
    df = main()
