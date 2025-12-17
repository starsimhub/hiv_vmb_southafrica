# Output Organization System for LBP Analysis

## Summary

I've modified `lbp_valuation_population.qmd` to automatically organize all outputs (figures and HTML) into dated folders in `results/`.

## What Changed

### 1. Configuration Section (lines 111-131)
Added a configuration block at the top of the QMD that:
- Creates a dated output folder: `results/YYYYMMDD/` (e.g., `results/20251215/`)
- Allows custom suffixes: `results/YYYYMMDD_your_suffix/`
- Prints the output location when rendering starts

### 2. All Figure Paths Updated (19 locations)
Changed all `plt.savefig()` calls from:
```python
plt.savefig('results/figure_name.png', ...)
```
to:
```python
plt.savefig(OUTPUT_DIR / 'figure_name.png', ...)
```

### 3. Helper Scripts Created

#### `render_lbp_analysis.sh`
One-command rendering with automatic HTML copying:
```bash
./render_lbp_analysis.sh
```

#### `copy_html_to_output.py`
Standalone script to copy HTML to the output folder (called by the shell script)

#### `README_lbp_outputs.md`
Complete documentation for using the system

## How to Use

### Quick Start
```bash
./render_lbp_analysis.sh
```

### With Custom Folder Name
1. Edit `lbp_valuation_population.qmd`
2. Find line ~116: `OUTPUT_FOLDER_SUFFIX = ""`
3. Change to: `OUTPUT_FOLDER_SUFFIX = "final_results"`
4. Run: `./render_lbp_analysis.sh`
5. Output goes to: `results/20251215_final_results/`

### Manual Rendering
```bash
quarto render lbp_valuation_population.qmd
cp lbp_valuation_population.html results/20251215/
```

## Example Output Structure

```
results/
├── 20251215/                          # Today's run
│   ├── lbp_valuation_population.html
│   ├── lbp_population_valuation_cst_trajectories.png
│   ├── ... (all 19 figures)
│   └── .html_destination.txt          # Marker file
├── 20251216_sensitivity_v2/           # Tomorrow's run with custom suffix
│   ├── lbp_valuation_population.html
│   └── ... (all figures)
└── calib_pars_oct6.obj                # Shared calibration data
```

## Benefits

✅ **No overwriting**: Each run creates a new folder
✅ **Easy comparison**: Compare results across dates
✅ **Self-documenting**: Folder names show run date and configuration
✅ **Version control friendly**: No figure conflicts in git
✅ **Simple**: Just change one line to customize folder name

## Configuration Details

The configuration is in the first Python cell of the QMD:

```python
# ============================================================================
# OUTPUT FOLDER CONFIGURATION
# ============================================================================
# Set this to add a custom suffix to the output folder name
# Example: "final_results" will create "results/20251215_final_results/"
OUTPUT_FOLDER_SUFFIX = ""  # Leave empty for just date, or add custom text

# Create output folder with date stamp
current_date = datetime.now().strftime("%Y%m%d")
if OUTPUT_FOLDER_SUFFIX:
    output_folder_name = f"{current_date}_{OUTPUT_FOLDER_SUFFIX}"
else:
    output_folder_name = current_date

OUTPUT_DIR = Path("results") / output_folder_name
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
# ============================================================================
```

## Files Modified

- `lbp_valuation_population.qmd` - Added configuration and updated all savefig paths

## Files Created

- `render_lbp_analysis.sh` - Wrapper script for rendering + HTML copying
- `copy_html_to_output.py` - Post-render HTML copy script
- `README_lbp_outputs.md` - User documentation
- `OUTPUT_ORGANIZATION_SUMMARY.md` - This file

## Testing

To test the system:
```bash
# This should create results/20251215/ with a marker file
./render_lbp_analysis.sh
```

The rendering will print:
```
Output folder: results/20251215
All figures and results will be saved to: /full/path/to/results/20251215
```

At the end:
```
RENDERING COMPLETE
All outputs saved to: /full/path/to/results/20251215
```
