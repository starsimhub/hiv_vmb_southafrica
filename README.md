# HIV-VMB South Africa Model

Agent-based model integrating HIV transmission, bacterial vaginosis (BV) dynamics, and pregnancy outcomes for South Africa, with evaluation of lactobacillus-based probiotic (LBP) interventions.

## Project Overview

This repository contains an epidemiological model that simulates HIV acquisition and progression, BV infection characterized by community state types (CSTs), and pregnancy events including preterm birth risk. The model is calibrated to South African demographic and epidemiological data from 1990-2020.

The primary use case is evaluating the health impact of lactobacillus-based probiotics (LBP) as an intervention to prevent BV-associated adverse pregnancy outcomes. LBP treatment is modeled to stabilize CST composition and reduce preterm birth risk through responder dynamics that account for heterogeneous treatment response.

## License

This project is licensed under the Apache License 2.0. See the [LICENSE](LICENSE) file for details.

## Repository Organization

```
hiv_vmb_southafrica/
├── run_lbp_valuation_population.py  # Population-level LBP valuation
├── run_lbp_valuation_rct.py         # RCT-based LBP valuation
├── lbp_valuation_population.qmd     # Quarto analysis document
├── model.py                          # Simulation component factory
├── bv.py                             # Bacterial vaginosis model
├── pregnancy.py                      # Pregnancy demographics model
├── connectors.py                     # HIV-BV disease connector
├── interventions.py                  # Intervention definitions
├── analyzers.py                      # Custom result analyzers
├── data/                             # Input data files
│   ├── age_dist_*.csv               # Age distributions (1990-2020)
│   ├── asfr.csv                     # Age-specific fertility rates
│   ├── deaths.csv                   # Mortality data
│   ├── init_prev_hiv.csv            # Initial HIV prevalence
│   ├── condom_use.csv               # Condom usage data
│   ├── p_art.csv                    # ART coverage
│   ├── n_vmmc.csv                   # VMMC data
│   └── southafrica_calib_data.csv   # Calibration targets
├── results/                          # Calibration and simulation results
│   ├── calib_pars_oct6.obj          # Calibrated model parameters
│   ├── lbp_population_valuation_results_uncertainty.obj
│   ├── lbp_rct_valuation_results_uncertainty.obj
│   └── [7 additional sensitivity analysis .obj files]
├── .venv/                            # Python virtual environment
├── requirements.txt                  # Python dependencies
├── LICENSE                           # Apache 2.0 license
└── README.md                         # This file
```

## Installation & Setup

### Prerequisites

- Python 3.10 or higher
- (Optional) Quarto for rendering analysis documents: https://quarto.org/docs/get-started/

### Installation Steps

```bash
# Clone the repository
git clone https://github.com/[username]/hiv_vmb_southafrica.git
cd hiv_vmb_southafrica

# Activate the included virtual environment
source .venv/bin/activate  # On Windows: .venv\Scripts\activate

# OR create your own virtual environment
python -m venv .venv
source .venv/bin/activate  # On Windows: .venv\Scripts\activate

# Install dependencies
pip install -r requirements.txt
```

## Dependencies

The model requires the following Python packages:

- **starsim** - Epidemiological simulation framework
- **stisim** - STI simulation module (part of starsim)
- **sciris** - Scientific computing utilities
- **numpy** - Numerical computing
- **pandas** - Data manipulation
- **matplotlib** - Plotting
- **seaborn** - Statistical visualization
- **scipy** - Scientific computing (specifically scipy.stats)

All dependencies are listed in [requirements.txt](requirements.txt).

## Running the Analysis

### Population-Level Valuation

Evaluates LBP intervention impact at the population level (100,000 agents) from 1990-2050.

```bash
python run_lbp_valuation_population.py --n-seeds 25
```

**Outputs:**
- `results/YYYYMMDD/lbp_population_valuation_results_uncertainty.obj` - Main results
- `results/YYYYMMDD/lbp_stability_sensitivity_results_uncertainty.obj` - Stability sensitivity
- `results/YYYYMMDD/lbp_intro_year_sensitivity_results_uncertainty.obj` - Introduction year sensitivity
- `results/YYYYMMDD/lbp_prenatal_no_bv_sensitivity_results_uncertainty.obj` - Prenatal LBP sensitivity
- `results/YYYYMMDD/lbp_improved_mtz_sensitivity_results_uncertainty.obj` - Improved MTZ sensitivity
- `results/YYYYMMDD/lbp_cst4_responder_sensitivity_results_uncertainty.obj` - CST4 responder sensitivity
- `results/YYYYMMDD/lbp_non_bv_vds_sensitivity_results_uncertainty.obj` - Non-BV VDS sensitivity

**Command-line options:**
- `--n-seeds N` - Number of random seeds for uncertainty quantification (default: 25)
- `--n-workers N` - Number of parallel workers (default: available CPUs)
- `--output-dir DIR` - Custom output directory

### RCT-Based Valuation

Simulates an RCT-style cohort of women with BV (50,000 agents) from 1990-2027.

```bash
python run_lbp_valuation_rct.py --n-seeds 25
```

**Outputs:**
- `results/YYYYMMDD/lbp_rct_valuation_results_uncertainty.obj` - Main RCT results
- `results/YYYYMMDD/lbp_rct_valuation_results_uncertainty_nugent_sensitivity.obj` - Nugent sensitivity (if `--nugent-sensitivity` flag used)

**Command-line options:**
- `--n-seeds N` - Number of random seeds (default: 25)
- `--n-workers N` - Number of parallel workers (default: available CPUs)
- `--nugent-sensitivity` - Run additional Nugent score sensitivity analysis
- `--output-dir DIR` - Custom output directory

## Analyzing Results with Quarto

The [lbp_valuation_population.qmd](lbp_valuation_population.qmd) Quarto document provides comprehensive analysis and visualization of the simulation results.

### Option 1: Use Pre-computed Results (Quick Start)

The repository includes pre-computed simulation results in the `results/` directory. You can render the analysis immediately without running simulations:

```bash
# Install Quarto: https://quarto.org/docs/get-started/
quarto render lbp_valuation_population.qmd
```

### Option 2: Generate Fresh Results

To run new simulations with different parameters:

1. Run both valuation scripts:
   ```bash
   python run_lbp_valuation_population.py --n-seeds 25
   python run_lbp_valuation_rct.py --n-seeds 25 --nugent-sensitivity
   ```

2. Render the Quarto document:
   ```bash
   quarto render lbp_valuation_population.qmd
   ```

**Generated output:**
- HTML report with interactive figures
- PNG figures in the output directory
- CSV exports of key results

## Reproducing Published Figures

All figures can be reproduced from the Quarto analysis document after running the simulation scripts.

**Complete workflow:**

```bash
# Step 1: Run population-level valuation
python run_lbp_valuation_population.py --n-seeds 25

# Step 2: Run RCT valuation
python run_lbp_valuation_rct.py --n-seeds 25 --nugent-sensitivity

# Step 3: Render analysis document
quarto render lbp_valuation_population.qmd

# Figures will be in results/YYYYMMDD/ directory
```

**Key figures:**
- **Figure 1: Population-Level LBP Impact** - Generated from population valuation results
- **Figure 2: RCT Cohort Analysis** - Generated from RCT valuation results
- **Figure 3: Sensitivity Analyses** - Generated from sensitivity analysis result files

## Model Description

This repository contains an agent-based model that integrates HIV transmission, bacterial vaginosis (BV) dynamics, and pregnancy outcomes for South Africa. The model simulates HIV acquisition and progression, BV infection characterized by community state types (CSTs), and pregnancy events including preterm birth risk. It is calibrated to South African demographic and epidemiological data from 1990-2020.

The model evaluates the health impact of lactobacillus-based probiotics (LBP) as an intervention to prevent BV-associated adverse pregnancy outcomes. LBP treatment is modeled to stabilize CST composition and reduce preterm birth risk through responder dynamics that account for heterogeneous treatment response. Both population-level and RCT-based (randomized controlled trial) analyses are included to assess intervention efficacy under different implementation scenarios.

Calibration uses multi-dimensional targets including HIV prevalence, BV prevalence, and preterm birth rates. The model incorporates uncertainty quantification through stochastic simulations with multiple random seeds and sensitivity analyses across key parameter dimensions including LBP efficacy, treatment duration, CST stability, and introduction year.

## Citation

Citation information will be added upon publication.

## Contact

For questions or issues, please open an issue on the GitHub repository or contact Jamie Cohen at jamie.cohen@gatesfoundation.org.

---

**Developed using:**
- [Starsim](https://starsim.org/) - Agent-based modeling framework
- [Sciris](https://sciris.org/) - Scientific computing utilities
