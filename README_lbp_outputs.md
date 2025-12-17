# LBP Valuation Population Analysis - Output Organization

This document explains how the output organization system works for `lbp_valuation_population.qmd`.

## Overview

All figures and results are automatically saved to a dated folder in `results/` to keep outputs organized and prevent overwriting previous runs.

## Quick Start

### Option 1: Use the render script (Recommended)

```bash
./render_lbp_analysis.sh
```

This script:
1. Renders the Quarto document
2. Automatically copies the HTML file to the output folder
3. Reports where all outputs are saved

### Option 2: Manual rendering

```bash
# Render the document
quarto render lbp_valuation_population.qmd

# Copy the HTML to the output directory (check the output at the end of rendering for the correct path)
cp lbp_valuation_population.html results/YYYYMMDD/
```

## Customizing the Output Folder

You can add a custom suffix to the output folder by editing the configuration in `lbp_valuation_population.qmd`:

1. Open `lbp_valuation_population.qmd`
2. Find the "OUTPUT FOLDER CONFIGURATION" section near the top (around line 116)
3. Set `OUTPUT_FOLDER_SUFFIX` to your desired text:

```python
# Example: Create folder "results/20251215_final_results/"
OUTPUT_FOLDER_SUFFIX = "final_results"

# Example: Create folder "results/20251215_sensitivity_v2/"
OUTPUT_FOLDER_SUFFIX = "sensitivity_v2"

# Leave empty for just the date: "results/20251215/"
OUTPUT_FOLDER_SUFFIX = ""
```

## Output Structure

After rendering, you'll have:

```
results/
├── 20251215/                          # Date-based folder (or 20251215_custom_suffix/)
│   ├── lbp_valuation_population.html  # Complete analysis report
│   ├── lbp_population_valuation_cst_trajectories.png
│   ├── lbp_valuation_cst_trajectories_rct.png
│   ├── lbp_valuation_bv_recurrence_heatmaps_rct.png
│   ├── lbp_population_valuation_hiv_ptb_heatmap.png
│   ├── lbp_population_valuation_hiv_ptb_trajectories.png
│   ├── lbp_hiv_incidence_timeseries.png
│   ├── lbp_age_stratified_total_timeseries.png
│   ├── lbp_age_stratified_hiv.png
│   ├── lbp_hiv_infections_averted_timeseries.png
│   ├── lbp_ptb_incidence_timeseries.png
│   ├── lbp_nnt_comparison.png
│   ├── lbp_stability_sensitivity_comparison.png
│   ├── lbp_prenatal_no_bv_comparison.png
│   ├── lbp_prenatal_no_bv_nnt.png
│   ├── lbp_sensitivity_tornado_hiv.png
│   ├── lbp_sensitivity_tornado_ptb.png
│   ├── lbp_responder_mode_comparison.png
│   ├── lbp_consolidated_nnt.png
│   └── lbp_population_valuation_duration_histogram.png
└── calib_pars_oct6.obj                # Calibration parameters (not moved)
```

## Benefits

1. **No overwriting**: Each run creates a new dated folder
2. **Easy comparison**: Compare results from different dates or configurations
3. **Version control friendly**: Figures in dated folders won't conflict
4. **Self-documenting**: Folder names show when analysis was run and with what configuration

## Troubleshooting

### HTML file not copied automatically

If the HTML doesn't copy automatically, check the output at the end of the rendering. It will show:

```
To copy the HTML file to the output directory, run:
  cp lbp_valuation_population.html results/YYYYMMDD/
```

Run that command manually to copy the HTML.

### Wrong date in folder name

The folder is created when Python first runs, using the current date. If you start rendering on one day and it finishes after midnight, the folder will have the previous day's date.

### Want to use a specific folder name

Edit `OUTPUT_FOLDER_SUFFIX` in the configuration section of the QMD file before rendering.
