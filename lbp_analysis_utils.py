"""
Utility functions for LBP valuation analysis in Quarto documents.

This module consolidates repeated patterns from lbp_valuation_population.qmd to reduce
code duplication and improve maintainability.

Sections:
1. Data Extraction and Percentiles
2. Heatmap Generation
3. NNT (Number Needed to Treat) Calculations
4. Sensitivity Analysis Comparisons
5. Bar Chart Plotting
6. Result Object Helpers
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import re
from pathlib import Path

# ============================================================================
# 1. DATA EXTRACTION AND PERCENTILES
# ============================================================================

def extract_range(range_str):
    """
    Extract p5 and p95 from '[p5-p95]' format, handling negative numbers.

    Args:
        range_str: String in format '[p5-p95]'

    Returns:
        tuple: (p5, p95) or (None, None) if parsing fails
    """
    if pd.isna(range_str) or range_str == '[0.0-0.0]':
        return None, None
    range_str = range_str.strip('[]')
    # Use regex to split on the dash between two numbers (handles negative numbers)
    parts = re.split(r'(?<=\d)-(?=-?\d)', range_str)
    if len(parts) != 2:
        # If regex doesn't work, try finding the middle dash
        mid_idx = None
        for i in range(1, len(range_str)):
            if range_str[i] == '-' and i > 0 and range_str[i-1] != '-':
                mid_idx = i
                break
        if mid_idx:
            parts = [range_str[:mid_idx], range_str[mid_idx+1:]]
        else:
            return None, None
    try:
        return float(parts[0]), float(parts[1])
    except ValueError:
        return None, None


def calculate_percentiles(values, percentiles=[5, 50, 95]):
    """
    Calculate percentiles for a list of values.

    Args:
        values: List or array of numeric values
        percentiles: List of percentile values to calculate (default: [5, 50, 95])

    Returns:
        tuple: Percentile values in the order specified
    """
    return tuple(np.percentile(values, percentiles))


def sum_outcomes_from_year(results_array, yearvec, start_year):
    """
    Sum outcomes from a specific year to the end.

    Args:
        results_array: Array of outcomes over time
        yearvec: Array of years
        start_year: Year to start summing from

    Returns:
        float: Sum of outcomes from start_year onwards
    """
    import sciris as sc
    year_idx = sc.findfirst(yearvec, start_year)
    return np.sum(results_array[year_idx:])


# ============================================================================
# 2. HEATMAP GENERATION
# ============================================================================

def generate_heatmap_annotations(pivot_table, data_df, value_column, range_column,
                                 duration_col='Mean Duration (months)',
                                 efficacy_col='Efficacy (%)',
                                 baseline_value=None,
                                 is_percentage=False,
                                 include_total_estimate=False,
                                 total_multiplier=2):
    """
    Generate annotations for heatmap cells with median and uncertainty ranges.

    Args:
        pivot_table: Pivot table with data to annotate
        data_df: Original dataframe with full data
        value_column: Column name for the value to display
        range_column: Column name for the range string (e.g., 'HIV Reduction [5th-95th]')
        duration_col: Name of duration column
        efficacy_col: Name of efficacy column
        baseline_value: Baseline value for calculating averted (if showing absolute numbers)
        is_percentage: If True, format as percentage with 1 decimal
        include_total_estimate: If True, show estimated total (value × multiplier) below
        total_multiplier: Multiplier for total estimate (default: 2)

    Returns:
        list: Nested list of annotation strings
    """
    annot = []
    for dur_idx, duration in enumerate(pivot_table.index):
        row_annot = []
        for eff_idx, efficacy in enumerate(pivot_table.columns):
            row = data_df[(data_df[duration_col] == duration) &
                         (data_df[efficacy_col] == efficacy)].iloc[0]

            median_val = row[value_column]

            if is_percentage:
                # Format as percentage
                p5, p95 = extract_range(row[range_column])
                if p5 is not None:
                    annot_text = f"{median_val:.1f}%\n({p5:.1f}-{p95:.1f})"
                else:
                    annot_text = f"{median_val:.1f}%"
            else:
                # Format as absolute number with averted calculation if baseline provided
                if baseline_value is not None:
                    # Extract range from original total column
                    total_str = row[value_column.replace(' Averted', '')]
                    if '(' in str(total_str):
                        range_str = str(total_str).split('(')[1].rstrip(')')
                        p5_str, p95_str = range_str.split(' - ')
                        averted_p5 = baseline_value - float(p95_str.replace(',', ''))
                        averted_p95 = baseline_value - float(p5_str.replace(',', ''))
                        annot_text = f"{int(median_val):,}\n({int(averted_p5):,}-{int(averted_p95):,})"

                        if include_total_estimate:
                            estimated_total = median_val * total_multiplier
                            annot_text += f"\n~{int(estimated_total):,} total"
                    else:
                        annot_text = f"{int(median_val):,}"
                        if include_total_estimate:
                            estimated_total = median_val * total_multiplier
                            annot_text += f"\n~{int(estimated_total):,} total"
                else:
                    annot_text = f"{int(median_val):,}"

            row_annot.append(annot_text)
        annot.append(row_annot)
    return annot


def create_outcome_heatmaps(data_df, outcome_name, baseline_row,
                           total_column, averted_column, reduction_column, reduction_range_column,
                           output_dir, filename_prefix,
                           duration_col='Mean Duration (months)',
                           efficacy_col='Efficacy (%)',
                           include_total_estimate=False,
                           total_multiplier=2,
                           cmap_absolute='Blues',
                           cmap_percentage='RdYlGn'):
    """
    Create dual heatmaps (absolute and percentage) for an outcome.

    Args:
        data_df: DataFrame with LBP scenarios (Efficacy > 0)
        outcome_name: Name of outcome (e.g., 'HIV Infections', 'PTBs', 'Symptomatic BV')
        baseline_row: DataFrame row with baseline (No LBP) values
        total_column: Column name for total outcome (e.g., 'Total HIV Infections')
        averted_column: Column name to create for averted (will be calculated)
        reduction_column: Column name for reduction percentage
        reduction_range_column: Column name for reduction range string
        output_dir: Path object for output directory
        filename_prefix: Prefix for output filename
        duration_col: Name of duration column
        efficacy_col: Name of efficacy column
        include_total_estimate: If True, show estimated total below symptomatic
        total_multiplier: Multiplier for total estimate
        cmap_absolute: Colormap for absolute heatmap
        cmap_percentage: Colormap for percentage heatmap

    Returns:
        tuple: (fig, axes) matplotlib objects
    """
    # Filter to LBP scenarios only
    lbp_df = data_df[data_df[efficacy_col] > 0].copy()

    # Get baseline median
    baseline_median = float(baseline_row[total_column].split(' ')[0].replace(',', ''))

    # Calculate averted
    lbp_df[averted_column] = lbp_df[total_column].apply(
        lambda x: baseline_median - float(x.split(' ')[0].replace(',', ''))
    )

    # Add estimated total if requested
    if include_total_estimate:
        lbp_df['Estimated Total ' + averted_column] = lbp_df[averted_column] * total_multiplier

    # Create pivot tables
    averted_pivot = lbp_df.pivot(
        index=duration_col,
        columns=efficacy_col,
        values=averted_column
    )

    reduction_pivot = lbp_df.pivot(
        index=duration_col,
        columns=efficacy_col,
        values=reduction_column
    )

    # Generate annotations
    averted_annot = generate_heatmap_annotations(
        averted_pivot, lbp_df, averted_column, total_column,
        duration_col, efficacy_col, baseline_median,
        is_percentage=False,
        include_total_estimate=include_total_estimate,
        total_multiplier=total_multiplier
    )

    reduction_annot = generate_heatmap_annotations(
        reduction_pivot, lbp_df, reduction_column, reduction_range_column,
        duration_col, efficacy_col, baseline_value=None, is_percentage=True
    )

    # Create figure
    fig, axes = plt.subplots(1, 2, figsize=(16, 6))

    # Absolute heatmap
    ax = axes[0]
    sns.heatmap(averted_pivot, annot=averted_annot, fmt='', cmap=cmap_absolute, ax=ax,
                cbar_kws={'label': f'{outcome_name} Averted (absolute)',
                         'format': plt.matplotlib.ticker.FuncFormatter(lambda x, p: f'{int(x):,}')},
                annot_kws={'fontsize': 8 if include_total_estimate else 9,
                          'fontweight': 'bold', 'color': 'black'})

    title = f'{outcome_name} Averted (2035-2050)\n[median (5th-95th)]'
    if include_total_estimate:
        title += f' + estimated total\n(Assuming 50% symptomatic prevalence)'
        ax.set_title(title, fontsize=13, fontweight='bold')
    else:
        ax.set_title(title, fontsize=14, fontweight='bold')

    ax.set_xlabel('LBP Efficacy (%)', fontsize=12, fontweight='bold')
    ax.set_ylabel('Mean Duration (months)', fontsize=12, fontweight='bold')

    # Percentage heatmap
    ax = axes[1]
    sns.heatmap(reduction_pivot, annot=reduction_annot, fmt='', cmap=cmap_percentage, ax=ax,
                cbar_kws={'label': f'% Reduction in {outcome_name}'},
                annot_kws={'fontsize': 9, 'fontweight': 'bold', 'color': 'black'})
    ax.set_title(f'{outcome_name} Reduction (%)\n[median (5th-95th)]',
                fontsize=14, fontweight='bold')
    ax.set_xlabel('LBP Efficacy (%)', fontsize=12, fontweight='bold')
    ax.set_ylabel('Mean Duration (months)', fontsize=12, fontweight='bold')

    plt.tight_layout()

    # Save
    output_path = output_dir / f'{filename_prefix}_heatmap.png'
    plt.savefig(output_path, dpi=150, bbox_inches='tight')

    return fig, axes


# ============================================================================
# 3. NNT (NUMBER NEEDED TO TREAT) CALCULATIONS
# ============================================================================

def calculate_nnt_with_uncertainty(baseline_sims, intervention_sims,
                                   outcome_name, treatment_name,
                                   intro_year, percentiles=[5, 25, 50, 75, 95]):
    """
    Calculate Number Needed to Treat (NNT) with uncertainty quantification.

    Args:
        baseline_sims: List of baseline simulation objects
        intervention_sims: List of intervention simulation objects
        outcome_name: Name of outcome attribute (e.g., 'new_hiv_infections', 'new_ptbs')
        treatment_name: Name of treatment count attribute (e.g., 'lbp_treatments')
        intro_year: Year intervention was introduced
        percentiles: List of percentiles to calculate

    Returns:
        dict: Dictionary with NNT statistics and formatted strings
    """
    import sciris as sc

    nnt_seeds = []
    outcomes_averted_seeds = []
    total_treatments_seeds = []

    # Match baseline and intervention by seed
    for baseline_sim in baseline_sims:
        seed = baseline_sim.meta.seed

        # Find matching intervention sim
        intervention_sim = next((s for s in intervention_sims if s.meta.seed == seed), None)
        if intervention_sim is None:
            continue

        # Get year index
        year_idx = sc.findfirst(baseline_sim.t.yearvec, intro_year)

        # Calculate baseline and intervention outcomes
        baseline_outcome = np.sum(getattr(baseline_sim.results, outcome_name)[year_idx:])
        intervention_outcome = np.sum(getattr(intervention_sim.results, outcome_name)[year_idx:])
        outcomes_averted = baseline_outcome - intervention_outcome

        # Get total treatments
        treatment_array = getattr(intervention_sim.results, treatment_name)
        if treatment_array is not None:
            total_treatments = np.sum(treatment_array[year_idx:])
        else:
            total_treatments = 0

        # Calculate NNT (avoid division by zero)
        if outcomes_averted > 0:
            nnt = total_treatments / outcomes_averted
            nnt_seeds.append(nnt)
            outcomes_averted_seeds.append(outcomes_averted)
            total_treatments_seeds.append(total_treatments)

    if len(nnt_seeds) == 0:
        return None

    # Calculate percentiles
    nnt_percentiles = np.percentile(nnt_seeds, percentiles)
    averted_percentiles = np.percentile(outcomes_averted_seeds, percentiles)
    treatments_percentiles = np.percentile(total_treatments_seeds, percentiles)

    # Build result dictionary
    result = {
        'nnt_raw': nnt_seeds,
        'outcomes_averted_raw': outcomes_averted_seeds,
        'treatments_raw': total_treatments_seeds,
    }

    # Add percentile values
    for i, p in enumerate(percentiles):
        result[f'nnt_p{p}'] = nnt_percentiles[i]
        result[f'averted_p{p}'] = averted_percentiles[i]
        result[f'treatments_p{p}'] = treatments_percentiles[i]

    # Add formatted strings (using median and 5th-95th for display)
    if 50 in percentiles and 5 in percentiles and 95 in percentiles:
        idx_50 = percentiles.index(50)
        idx_5 = percentiles.index(5)
        idx_95 = percentiles.index(95)

        result['nnt_formatted'] = f"{int(nnt_percentiles[idx_50]):,} ({int(nnt_percentiles[idx_5]):,} - {int(nnt_percentiles[idx_95]):,})"
        result['averted_formatted'] = f"{int(averted_percentiles[idx_50]):,} ({int(averted_percentiles[idx_5]):,} - {int(averted_percentiles[idx_95]):,})"
        result['treatments_formatted'] = f"{int(treatments_percentiles[idx_50]):,} ({int(treatments_percentiles[idx_5]):,} - {int(treatments_percentiles[idx_95]):,})"

    return result


def calculate_nnt_from_results(extracted_results, outcome_columns=['new_hiv_infections', 'new_ptbs'],
                               treatment_columns=['mtz_treatments', 'lbp_treatments'],
                               percentiles=[25, 50, 75]):
    """
    Calculate NNT from raw extracted result dictionaries grouped by scenario.

    Args:
        extracted_results: List of result dictionaries from run_lbp_valuation_population.py
        outcome_columns: List of outcome column names to calculate NNT for
        treatment_columns: List of treatment column names to sum
        percentiles: Percentiles to calculate for uncertainty

    Returns:
        pd.DataFrame: DataFrame with NNT values and raw data for plotting
    """
    import sciris as sc
    from collections import defaultdict

    # Group results by scenario (excluding seed)
    grouped_results = defaultdict(list)
    for result in extracted_results:
        key = (result['metadata']['efficacy'], result['metadata']['duration'])
        grouped_results[key].append(result)

    # Calculate NNT for each scenario
    nnt_by_scenario = {}

    for (efficacy, duration), seed_results in grouped_results.items():
        if efficacy == 0:
            continue  # Skip baseline

        # Get baseline seed results
        baseline_seed_results = grouped_results[(0, 0)]

        # Initialize storage for each outcome
        nnt_values = {col: [] for col in outcome_columns}

        # Calculate NNT for each seed
        for scenario_result in seed_results:
            scenario_seed = scenario_result['metadata']['seed']

            # Find matching baseline result with same seed
            matching_baseline = [br for br in baseline_seed_results
                               if br['metadata']['seed'] == scenario_seed]

            if not matching_baseline:
                continue

            baseline_result = matching_baseline[0]

            # Get year index
            intro_year = scenario_result['metadata']['intro_year']
            year_idx = sc.findfirst(scenario_result['yearvec'], intro_year)

            # Calculate total treatments for this seed
            total_treatments = sum(np.sum(scenario_result[tcol][year_idx:])
                                 for tcol in treatment_columns
                                 if scenario_result.get(tcol) is not None)

            # Calculate NNT for each outcome
            for outcome_col in outcome_columns:
                baseline_outcome = np.sum(baseline_result[outcome_col][year_idx:])
                scenario_outcome = np.sum(scenario_result[outcome_col][year_idx:])
                outcome_averted = baseline_outcome - scenario_outcome

                if outcome_averted > 0:
                    nnt_values[outcome_col].append(total_treatments / outcome_averted)

        # Compute percentiles for each outcome
        scenario_data = {
            'efficacy': efficacy,
            'duration': duration,
        }

        for outcome_col in outcome_columns:
            if len(nnt_values[outcome_col]) > 0:
                pcts = np.percentile(nnt_values[outcome_col], percentiles)
                outcome_name = outcome_col.replace('new_', '').replace('_', ' ')
                for i, p in enumerate(percentiles):
                    scenario_data[f'nnt_{outcome_col}_p{p}'] = pcts[i]
            else:
                outcome_name = outcome_col.replace('new_', '').replace('_', ' ')
                for p in percentiles:
                    scenario_data[f'nnt_{outcome_col}_p{p}'] = np.nan

        nnt_by_scenario[(efficacy, duration)] = scenario_data

    # Create results dataframe
    nnt_results = []
    for key, values in nnt_by_scenario.items():
        efficacy, duration = key
        label = f"Eff={int(efficacy*100)}%, Mean Dur={duration}m"

        result_row = {
            'Label': label,
            'Efficacy (%)': int(efficacy * 100),
            'Duration (months)': int(duration),
        }

        # Add formatted strings and raw values for each outcome
        for outcome_col in outcome_columns:
            outcome_short = outcome_col.replace('new_', '').replace('_infections', '').replace('_', ' ').upper()
            p50_key = f'nnt_{outcome_col}_p50'
            p25_key = f'nnt_{outcome_col}_p{percentiles[0]}'
            p75_key = f'nnt_{outcome_col}_p{percentiles[-1]}'

            if p50_key in values and not np.isnan(values[p50_key]):
                result_row[f'NNT for {outcome_short}'] = f"{round(values[p50_key], 1):,} ({round(values[p25_key], 1):,} - {round(values[p75_key], 1):,})"
                # Store raw values for plotting (using underscore prefix)
                result_row[f'_nnt_{outcome_short.lower()}_median'] = values[p50_key]
                result_row[f'_nnt_{outcome_short.lower()}_p5'] = values[p25_key]
                result_row[f'_nnt_{outcome_short.lower()}_p95'] = values[p75_key]
            else:
                result_row[f'NNT for {outcome_short}'] = "N/A"
                result_row[f'_nnt_{outcome_short.lower()}_median'] = np.nan
                result_row[f'_nnt_{outcome_short.lower()}_p5'] = np.nan
                result_row[f'_nnt_{outcome_short.lower()}_p95'] = np.nan

        nnt_results.append(result_row)

    return pd.DataFrame(nnt_results).sort_values(['Efficacy (%)', 'Duration (months)'])


# ============================================================================
# 4. SENSITIVITY ANALYSIS COMPARISONS
# ============================================================================

def compare_sensitivity_outcomes(baseline_sims, sensitivity_sims,
                                outcome_columns, intro_year,
                                param_name='parameter',
                                percentiles=[5, 50, 95]):
    """
    Compare outcomes between baseline and sensitivity scenarios across seeds.

    Args:
        baseline_sims: List of baseline simulation objects
        sensitivity_sims: List of sensitivity simulation objects
        outcome_columns: List of outcome attribute names to compare
        intro_year: Year intervention was introduced
        param_name: Name of the parameter being varied
        percentiles: Percentiles to calculate

    Returns:
        pd.DataFrame: Comparison dataframe with formatted values
    """
    import sciris as sc

    results = []

    for outcome_col in outcome_columns:
        # Collect outcomes across seeds
        baseline_values = []
        sensitivity_values = []
        diff_values = []

        for baseline_sim in baseline_sims:
            seed = baseline_sim.meta.seed

            # Find matching sensitivity sim
            sensitivity_sim = next((s for s in sensitivity_sims if s.meta.seed == seed), None)
            if sensitivity_sim is None:
                continue

            # Get year index
            year_idx = sc.findfirst(baseline_sim.t.yearvec, intro_year)

            # Sum outcomes from intervention year
            baseline_val = np.sum(getattr(baseline_sim.results, outcome_col)[year_idx:])
            sensitivity_val = np.sum(getattr(sensitivity_sim.results, outcome_col)[year_idx:])
            diff = baseline_val - sensitivity_val

            baseline_values.append(baseline_val)
            sensitivity_values.append(sensitivity_val)
            diff_values.append(diff)

        # Calculate percentiles
        baseline_pct = np.percentile(baseline_values, percentiles)
        sensitivity_pct = np.percentile(sensitivity_values, percentiles)
        diff_pct = np.percentile(diff_values, percentiles)

        # Format results
        idx_50 = percentiles.index(50)
        idx_5 = percentiles.index(5) if 5 in percentiles else 0
        idx_95 = percentiles.index(95) if 95 in percentiles else -1

        results.append({
            'Outcome': outcome_col.replace('_', ' ').title(),
            'Baseline': f"{int(baseline_pct[idx_50]):,} ({int(baseline_pct[idx_5]):,} - {int(baseline_pct[idx_95]):,})",
            'Sensitivity': f"{int(sensitivity_pct[idx_50]):,} ({int(sensitivity_pct[idx_5]):,} - {int(sensitivity_pct[idx_95]):,})",
            'Difference': f"{int(diff_pct[idx_50]):,} ({int(diff_pct[idx_5]):,} - {int(diff_pct[idx_95]):,})",
            f'% Reduction': round((diff_pct[idx_50] / baseline_pct[idx_50]) * 100, 2) if baseline_pct[idx_50] > 0 else 0,
            # Store raw values for plotting
            '_baseline_median': baseline_pct[idx_50],
            '_baseline_p5': baseline_pct[idx_5],
            '_baseline_p95': baseline_pct[idx_95],
            '_sensitivity_median': sensitivity_pct[idx_50],
            '_sensitivity_p5': sensitivity_pct[idx_5],
            '_sensitivity_p95': sensitivity_pct[idx_95],
        })

    return pd.DataFrame(results)


# ============================================================================
# 5. BAR CHART PLOTTING
# ============================================================================

def plot_nnt_grouped_bars(nnt_df, outcome_columns, outcome_labels,
                         ylabel_prefix='Treatments per',
                         color_map=None, output_path=None,
                         figsize=(14, 6)):
    """
    Create grouped bar charts for NNT across efficacy and duration combinations.

    Args:
        nnt_df: DataFrame with NNT calculations (must have 'Efficacy (%)', 'Duration (months)' columns)
        outcome_columns: List of column prefixes for outcomes (e.g., ['hiv', 'ptb'])
        outcome_labels: List of labels for each outcome (e.g., ['HIV Infections', 'Preterm Births'])
        ylabel_prefix: Prefix for y-axis labels
        color_map: Dictionary mapping efficacy values to colors (default: 50=red, 65=green, 80=blue)
        output_path: Path to save figure (optional)
        figsize: Figure size tuple

    Returns:
        tuple: (fig, axes)
    """
    from matplotlib.patches import Patch

    if color_map is None:
        color_map = {50: '#d62728', 65: '#2ca02c', 80: '#1f77b4'}

    n_outcomes = len(outcome_columns)
    fig, axes = plt.subplots(1, n_outcomes, figsize=figsize, sharey=True)

    if n_outcomes == 1:
        axes = [axes]

    efficacy_groups = nnt_df.groupby('Efficacy (%)')

    for ax_idx, (outcome_col, outcome_label) in enumerate(zip(outcome_columns, outcome_labels)):
        ax = axes[ax_idx]

        # Prepare data
        x_labels = []
        x_pos = []
        colors = []
        values = []
        errors_lower = []
        errors_upper = []

        pos = 0
        for eff, group in efficacy_groups:
            for _, row in group.sort_values('Duration (months)').iterrows():
                median = row[f'_nnt_{outcome_col}_median']
                p25 = row[f'_nnt_{outcome_col}_p5']
                p75 = row[f'_nnt_{outcome_col}_p95']

                if not np.isnan(median):
                    values.append(median)
                    errors_lower.append(median - p25)
                    errors_upper.append(p75 - median)
                    colors.append(color_map[eff])
                    x_labels.append(f"{int(row['Duration (months)'])}m")
                    x_pos.append(pos)
                    pos += 1
            pos += 0.5  # Gap between efficacy groups

        # Plot bars with error bars
        ax.bar(x_pos, values, color=colors, alpha=0.7, edgecolor='black',
               yerr=[errors_lower, errors_upper], capsize=5,
               error_kw={'linewidth': 1.5, 'ecolor': 'black'})

        # Formatting
        ax.set_title(f'NNT for {outcome_label}', fontsize=13, fontweight='bold')
        if ax_idx == 0:
            ax.set_ylabel(f'{ylabel_prefix} {outcome_label} Averted', fontsize=10)
        ax.set_xlabel('Duration', fontsize=10)
        ax.set_xticks(x_pos)
        ax.set_xticklabels(x_labels, rotation=0, ha='center', fontsize=9)
        ax.grid(axis='y', alpha=0.3)
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)

        # Add value labels above error bars
        for i, (x, v, err_upper) in enumerate(zip(x_pos, values, errors_upper)):
            ax.text(x, v + err_upper + max(values) * 0.02, f'{v:,.0f}',
                   ha='center', va='bottom', fontsize=8, fontweight='bold')

    # Add efficacy legend
    legend_elements = [
        Patch(facecolor=color_map[50], label='50% Efficacy', alpha=0.7),
        Patch(facecolor=color_map[65], label='65% Efficacy', alpha=0.7),
        Patch(facecolor=color_map[80], label='80% Efficacy', alpha=0.7)
    ]
    fig.legend(handles=legend_elements, loc='upper center', bbox_to_anchor=(0.5, 0.98),
              ncol=3, fontsize=10, frameon=True)

    plt.tight_layout()
    plt.subplots_adjust(top=0.88)

    if output_path:
        plt.savefig(output_path, dpi=150, bbox_inches='tight')

    return fig, axes


# ============================================================================
# 5. BAR CHART PLOTTING (GENERAL)
# ============================================================================

def plot_comparison_bars(data_df, x_column, value_columns,
                         subplot_titles, colors_dict=None,
                         figsize=(14, 6), sharey=True,
                         ylabel='Value', add_value_labels=True,
                         p5_column_suffix='_p5', p95_column_suffix='_p95'):
    """
    Create side-by-side bar charts with error bars for comparison.

    Args:
        data_df: DataFrame with comparison data
        x_column: Column name for x-axis (e.g., 'Label')
        value_columns: List of column names for y-values (one per subplot)
        subplot_titles: List of titles for each subplot
        colors_dict: Dictionary mapping x values to colors (optional)
        figsize: Figure size tuple
        sharey: Whether subplots share y-axis
        ylabel: Y-axis label
        add_value_labels: Whether to add value labels above bars
        p5_column_suffix: Suffix for p5 columns (for error bars)
        p95_column_suffix: Suffix for p95 columns (for error bars)

    Returns:
        tuple: (fig, axes)
    """
    n_subplots = len(value_columns)
    fig, axes = plt.subplots(1, n_subplots, figsize=figsize, sharey=sharey)

    # Handle single subplot case
    if n_subplots == 1:
        axes = [axes]

    for idx, (value_col, title) in enumerate(zip(value_columns, subplot_titles)):
        ax = axes[idx]

        # Extract data
        x_vals = data_df[x_column]
        y_vals = data_df[value_col]

        # Calculate error bars
        if f'{value_col}{p5_column_suffix}' in data_df.columns:
            yerr_lower = y_vals - data_df[f'{value_col}{p5_column_suffix}']
            yerr_upper = data_df[f'{value_col}{p95_column_suffix}'] - y_vals
            yerr = [yerr_lower, yerr_upper]
        else:
            yerr = None

        # Get colors
        if colors_dict:
            colors = [colors_dict.get(x, 'steelblue') for x in x_vals]
        else:
            colors = 'steelblue'

        # Plot bars
        bars = ax.bar(range(len(x_vals)), y_vals, yerr=yerr,
                      capsize=5, color=colors, alpha=0.8, edgecolor='black')

        # Add value labels
        if add_value_labels:
            for i, (bar, val) in enumerate(zip(bars, y_vals)):
                height = bar.get_height()
                if yerr is not None:
                    label_height = height + yerr[1][i] + max(y_vals) * 0.02
                else:
                    label_height = height + max(y_vals) * 0.02
                ax.text(bar.get_x() + bar.get_width()/2., label_height,
                       f'{int(val):,}',
                       ha='center', va='bottom', fontsize=9, fontweight='bold')

        # Formatting
        ax.set_xticks(range(len(x_vals)))
        ax.set_xticklabels(x_vals, rotation=45, ha='right')
        ax.set_title(title, fontsize=12, fontweight='bold')
        ax.set_ylabel(ylabel if idx == 0 else '', fontsize=11)
        ax.grid(axis='y', alpha=0.3, linestyle='--')
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)

    plt.tight_layout()
    return fig, axes


# ============================================================================
# 6. RESULT OBJECT HELPERS
# ============================================================================

def get_result_attribute(sim, attr_name):
    """
    Get result attribute from simulation object, handling different object types.

    Args:
        sim: Simulation result object (SimResult or SensitivitySimResult)
        attr_name: Name of attribute to retrieve

    Returns:
        Attribute value or None if not found
    """
    # Try results.attr first (SimResult)
    if hasattr(sim, 'results') and hasattr(sim.results, attr_name):
        return getattr(sim.results, attr_name)
    # Try direct attribute (SensitivitySimResult)
    elif hasattr(sim, attr_name):
        return getattr(sim, attr_name)
    else:
        return None


def extract_scenario_metadata(sim):
    """
    Extract key metadata from simulation object.

    Args:
        sim: Simulation result object

    Returns:
        dict: Metadata dictionary
    """
    if hasattr(sim, 'meta'):
        return {
            'efficacy': getattr(sim.meta, 'efficacy', None),
            'duration': getattr(sim.meta, 'duration', None),
            'stability': getattr(sim.meta, 'stability', None),
            'intro_year': getattr(sim.meta, 'intro_year', None),
            'seed': getattr(sim.meta, 'seed', None),
        }
    return {}
