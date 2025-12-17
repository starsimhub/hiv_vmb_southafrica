# hiv_vmb_southafrica
Repository to calibrate VMB model parameters to HIV and BV data, and compare intervention impact on HIV incidence

## Recent Python Scripts (December 2025)

This section documents Python scripts created or significantly modified in the past week, organized by purpose.

### Debugging and Diagnostics

#### [debug_hiv_incidence.py](debug_hiv_incidence.py)
**Purpose:** Debug unexpected HIV incidence patterns showing a sharp drop around 2030 followed by an increase.

**What it does:**
- Recreates baseline simulation from `run_lbp_valuation_population.py` (without LBP)
- Runs simulation to 2050
- Plots:
  - New HIV infections over time (total and by age)
  - ART coverage over time
  - HIV diagnoses over time

**Usage:**
```bash
python debug_hiv_incidence.py              # Load existing results if available
python debug_hiv_incidence.py --run        # Force run new simulation
```

**Output:** `results/debug_hiv_incidence_results.obj`

#### [debug_responder_mode.py](debug_responder_mode.py)
**Purpose:** Debug why `responder_mode_df` DataFrame was empty during analysis.

**What it does:**
- Loads main simulation results (static responder mode)
- Loads responder mode sensitivity results (dynamic responder mode)
- Compares efficacy/duration combinations between datasets
- Identifies mismatches preventing data processing

**Key insight:** Identifies whether the scenario parameters being searched for actually exist in both result files, which is necessary for comparative analysis.

#### [inspect_data_structure.py](inspect_data_structure.py)
**Purpose:** Quick diagnostic to inspect simulation result data structures.

**What it does:**
- Loads responder mode sensitivity results (dynamic mode)
- Loads main population valuation results (static mode)
- Shows unique efficacy/duration/label combinations
- Counts seeds per scenario
- Checks for specific target scenarios: (0.5, 6), (0.5, 18), (0.8, 6), (0.8, 18)
- Validates that both static and dynamic versions exist for comparison

**Output:** Console printout of data structure summary

---

### Analysis Scripts

#### [analyze_art_discontinuation.py](analyze_art_discontinuation.py)
**Purpose:** Analyze ART (antiretroviral therapy) discontinuation patterns and their impact on HIV incidence rebound.

**What it analyzes:**
1. Current `dur_on_art` distribution (duration on ART before discontinuation)
2. ART discontinuation patterns over time from simulation results
3. Impact of people cycling on/off ART on incidence rebound
4. Proposes time-varying `dur_on_art` to reflect improving adherence over time

**Key features:**
- Compares multiple candidate distributions for ART duration
- Visualizes discontinuation patterns
- Examines connection to post-2030 HIV incidence increase
- Tests hypothesis that improved adherence over time should reduce cycling

**Configuration:**
- N_AGENTS: 100,000
- START_YEAR: 1990
- STOP_YEAR: 2050

**Author:** Jamie Cohen (December 2025)

#### [recreate_zaf_forecast_with_lbp.py](recreate_zaf_forecast_with_lbp.py)
**Purpose:** Compare HIV forecast projections between external sources and LBP simulation baseline.

**What it does:**
1. Extracts approximate values from original ZAF (South Africa) subplot showing:
   - AVENIR scenario (green line): 210k→140k infections from 2015→2050
   - IHME scenario (orange line): 350k→260k infections from 2015→2050
2. Loads LBP simulation data (baseline/"No LBP" scenario)
3. Creates comparative figure showing:
   - External forecast scenarios (AVENIR, IHME)
   - LBP simulation baseline
   - Uncertainty ranges

**Use case:** Validate that the simulation baseline aligns with published HIV forecasts for South Africa.

**Data source:** `results/lbp_population_valuation_results_uncertainty.obj`

---

### Utility Scripts

#### [copy_html_to_output.py](copy_html_to_output.py)
**Purpose:** Post-render utility to organize HTML output files.

**What it does:**
- Finds the most recent output directory via marker file (`.html_destination.txt`)
- Copies `lbp_valuation_population.html` to the dated output folder
- Ensures all outputs (figures, CSVs, HTML) are in one location

**Workflow integration:**
- Called after Quarto rendering completes
- Part of `render_lbp_analysis.sh` pipeline

---

### Test Scripts

#### [test/test_nugent_intervention.py](test/test_nugent_intervention.py)
**Purpose:** Test the Nugent score intervention and CarePathway framework (major new feature).

**Key features:**
1. **CarePathway framework** - Manages care-seeking behavior separately from interventions
2. **Dynamic pathway modification** - Demonstrates adding interventions mid-simulation (e.g., LBP starting in 2033)
3. **Multiple eligibility routes** - Shows dual pathways to treatment

**Workflow example:**
- 1990-2032: Pathways do Nugent → MTZ
- 2033+: Pathways do Nugent → MTZ → LBP (with dual eligibility)
  - **Route 1:** All women after MTZ treatment (sequential)
  - **Route 2:** Pregnant women with INTERMEDIATE Nugent (direct access)

**Care pathways tested:**
- **Symptomatic screening pathway:** 7.5% coverage for women with symptomatic BV
- **Pregnancy screening pathway:** 75% coverage for pregnant women at 3rd month

**Outputs:**
- `test/results_nugent/intervention_timeseries.png` - Shows Nugent tests, outcomes (Normal/Intermediate/BV), MTZ treatments, and LBP treatments over time
- `test/results_nugent/nugent_by_cst.png` - Breakdown of Nugent scores by CST (community state type)
- Analysis results saved as `.obj` files

**Technical details:**
- Uses `NugentScore` IntEnum with three categories: NORMAL (0), INTERMEDIATE (1), BV (2)
- Demonstrates lambda functions for complex eligibility criteria
- Shows pattern for dynamic intervention addition via `sim_args["interventions"].append()`

**Configuration:**
- N_AGENTS: 10,000 (smaller for testing)
- START_YEAR: 1990
- STOP_YEAR: 2035 (extended to test LBP introduction in 2033)

**Usage:**
```python
# Run with pathways enabled
python test/test_nugent_intervention.py
```

---

### Core Module Updates

#### [interventions.py](interventions.py) *(significantly modified)*
**Major additions:**
1. **NugentScore IntEnum class** - Defines three Nugent score categories (NORMAL, INTERMEDIATE, BV)
2. **CarePathway class** - New intervention framework that:
   - Orchestrates care-seeking behavior
   - Manages eligibility screening (e.g., symptomatic women, pregnant women)
   - Stores agents seeking care at each timestep
   - Enables different coverage rates for different populations
3. **nugent intervention** - Assigns Nugent scores based on CST, tracks outcomes in dictionary
4. **Updated treat_BV and lbp_treatment** - Now work with CarePathway framework
5. **make_intvs() function updated** - Supports `use_pathways` parameter for new architecture

**Backward compatibility:** Legacy mode (direct eligibility) still supported when `use_pathways=False`

#### [model.py](model.py) *(modified)*
**Changes:**
- Added `use_pathways` parameter to `make_sim_components()`
- Passes parameter through to `make_intvs()`
- Enables switching between legacy and pathway-based architectures

---

## Architecture Overview

### CarePathway Framework (New)
The CarePathway framework separates **care-seeking behavior** from **intervention logic**:

**Old approach:**
```python
treat_BV(pars=dict(p_seek_care=0.075))  # Care-seeking mixed with treatment
```

**New approach:**
```python
# Define care pathway with specific coverage
symptomatic_pathway = CarePathway(
    pars=dict(p_seek_care=ss.bernoulli(p=0.075)),
    eligibility=lambda sim: (sim.diseases.bv.symptomatic == True).uids
)

# Intervention checks pathway for eligible agents
nugent_intv = nugent(pathways=["symptomatic_screening"])
```

**Benefits:**
- Different coverage rates for different populations (7.5% symptomatic vs 75% pregnant)
- Single intervention can serve multiple pathways
- Dynamic pathway modification mid-simulation
- Cleaner separation of concerns

### File Organization
- **Root directory:** Main analysis scripts, model components, calibration
- **test/** - Test scripts, validation outputs, diagnostic plots
- **test/results_nugent/** - Nugent intervention test outputs
- **results/** - Simulation results (`.obj` files, CSVs)
- **data/** - Input data (CSVs for demographics, prevalence, etc.)
