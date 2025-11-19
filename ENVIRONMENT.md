# Environment Setup for HIV VMB South Africa Analysis

## Python Version
- **Python 3.13.3** (recommended)
- Minimum: Python 3.10+

## Key Package Versions

### Simulation Framework
| Package | Version | Description |
|---------|---------|-------------|
| **starsim** | 3.0.2 | Agent-based modeling framework |
| **stisim** | 1.4.0 | STI-specific simulation module (from GitHub) |
| **sciris** | 3.2.4 | Scientific computing utilities |

### Data Analysis
| Package | Version | Description |
|---------|---------|-------------|
| **numpy** | 2.3.3 | Numerical computing |
| **pandas** | 2.3.2 | Data manipulation and analysis |

### Visualization
| Package | Version | Description |
|---------|---------|-------------|
| **matplotlib** | 3.10.6 | Plotting library |
| **seaborn** | 0.13.2 | Statistical data visualization |

### Notebook Environment
| Package | Version | Description |
|---------|---------|-------------|
| **jupyter** | 1.1.1 | Jupyter notebook |
| **jupyterlab** | 4.4.7 | JupyterLab interface |
| **ipython** | 9.5.0 | Interactive Python shell |

## Installation Instructions

### 1. Create Virtual Environment

```bash
# Navigate to project directory
cd /path/to/hiv_vmb_southafrica

# Create virtual environment
python3.13 -m venv .venv

# Activate virtual environment
# On macOS/Linux:
source .venv/bin/activate
# On Windows:
.venv\Scripts\activate
```

### 2. Install Requirements

```bash
# Install all required packages
pip install -r requirements.txt
```

### 3. Verify Installation

```bash
# Check package versions
python -c "import starsim; print(f'starsim: {starsim.__version__}')"
python -c "import stisim; print(f'stisim: {stisim.__version__}')"
python -c "import sciris; print(f'sciris: {sciris.__version__}')"
```

### 4. Run Analysis

```bash
# Render Quarto document (runs all simulations)
quarto render lbp_valuation_population.qmd --execute

# Or open in JupyterLab for interactive analysis
jupyter lab lbp_valuation_population.qmd
```

## System Requirements

### Computational Resources
- **CPU**: 16+ cores recommended for parallel execution
- **RAM**: 32GB+ recommended for 200k agent simulations
- **Storage**: ~1GB for results and output files

### Runtime Estimates (with 16+ cores)
- **Test run** (N_SEEDS=2): ~30 minutes
- **Main analysis** (N_SEEDS=10): ~3-5 hours
- **Full analysis with sensitivities** (N_SEEDS=10): ~15-20 hours

## Special Notes

### STIsim Installation
STIsim is installed directly from the GitHub repository at a specific commit:
```
git+https://github.com/starsimhub/stisim.git@407ba3acb7f7cdb39b7feb4bb9fa82379451f15c
```

This ensures reproducibility by pinning to a specific commit hash.

### Parallel Execution
The analysis uses `starsim.parallel()` to run simulations across multiple CPU cores. Ensure your system has adequate cores and RAM for parallel execution.

### Quarto Requirement
To render the `.qmd` notebook files, you need [Quarto](https://quarto.org/) installed:
```bash
# macOS
brew install quarto

# Linux
# Download from https://quarto.org/docs/get-started/

# Windows
# Download installer from https://quarto.org/docs/get-started/
```

## Troubleshooting

### Import Errors
If you encounter import errors for custom modules (`model`, `analyzers`, `interventions`), ensure you're running from the project root directory.

### Memory Issues
If simulations run out of memory:
- Reduce `n_agents` from 200k to 100k or 50k
- Reduce `N_SEEDS` from 10 to 5 or 2
- Close other applications to free RAM

### Slow Execution
If simulations are taking too long:
- Verify parallel execution is enabled (check for single `ss.parallel()` call)
- Monitor CPU usage to ensure cores are being utilized
- Check that you're not running seeds sequentially by accident

## Project Structure

```
hiv_vmb_southafrica/
├── lbp_valuation_population.qmd    # Main analysis notebook
├── lbp_valuation_debugging.qmd     # Debugging/testing notebook
├── model.py                         # Simulation model components
├── analyzers.py                     # Custom analyzers
├── interventions.py                 # LBP intervention definitions
├── requirements.txt                 # Python dependencies
├── ENVIRONMENT.md                   # This file
├── results/                         # Output directory
│   ├── *.obj                       # Cached simulation results
│   ├── *.csv                       # Summary tables
│   └── *.png                       # Generated figures
└── .venv/                          # Virtual environment (not tracked)
```

## Citation

If using this analysis framework, please cite:
- **Starsim**: [https://starsim.org](https://starsim.org)
- **STIsim**: [https://github.com/starsimhub/stisim](https://github.com/starsimhub/stisim)

## Support

For issues with:
- **Starsim/STIsim**: Open an issue at [https://github.com/starsimhub/stisim/issues](https://github.com/starsimhub/stisim/issues)
- **This analysis**: Contact the project maintainers

---

**Last Updated**: 2025-11-15
**Environment Version**: 1.0
