"""
Run LBP valuation RCT simulations and save results.

This script runs the RCT-style analysis from lbp_valuation.qmd with stochastic uncertainty
and saves the results to .obj files that can be loaded by the Quarto document.

The script automatically detects CPU count and sets batch size:
- 60 for machines with 60+ cores (VM)
- CPU_COUNT // 2 for smaller machines (minimum 10)
- Can be overridden with --batch-size flag

Usage:
    python run_lbp_valuation_rct.py [--force] [--batch-size N] [--nugent-sensitivity] [--run-all]

Examples:
    python run_lbp_valuation_rct.py
    python run_lbp_valuation_rct.py --batch-size 60
    python run_lbp_valuation_rct.py --force
    python run_lbp_valuation_rct.py --nugent-sensitivity
    python run_lbp_valuation_rct.py --run-all

Note:
    MTZ responder mode is set to 'dynamic' (responder status re-sampled each timestep)
"""

import argparse
import os
import time
import multiprocessing
from datetime import datetime
from pathlib import Path
import sciris as sc
import starsim as ss
import numpy as np
from model import make_sim_components
from interventions import lbp_treatment, treat_BV, NugentScore

os.environ.update(
    OMP_NUM_THREADS="1",
    OPENBLAS_NUM_THREADS="1",
    NUMEXPR_NUM_THREADS="1",
    MKL_NUM_THREADS="1",
)

# ============================================================================
# CONFIGURATION
# ============================================================================

# Set time units
time_units = dict(dt=ss.months(1))

# Batch size for parallel processing
try:
    CPU_COUNT = multiprocessing.cpu_count()
    if CPU_COUNT >= 60:
        BATCH_SIZE = 30
    else:
        BATCH_SIZE = max(10, CPU_COUNT // 2)
except:
    BATCH_SIZE = 10
    CPU_COUNT = "unknown"

print(f"Detected {CPU_COUNT} CPUs, using batch size: {BATCH_SIZE}")

# Load calibrated parameters
calib_pars = sc.loadobj("results/calib_pars_oct6.obj")

# Uncertainty quantification parameters
N_SEEDS = 25  # Number of random seeds for uncertainty quantification
SEED_LIST = list(range(N_SEEDS))  # Seeds 0-24

# Improved Nugent TPM with better sensitivity for CST IV (78% vs baseline 58%)
NUGENT_TPM_SENSITIVITY = dict(
    cst1=ss.choice(
        a=[NugentScore.NORMAL, NugentScore.INTERMEDIATE, NugentScore.BV],
        p=[0.95, 0.04, 0.01],
    ),
    cst3=ss.choice(
        a=[NugentScore.NORMAL, NugentScore.INTERMEDIATE, NugentScore.BV],
        p=[0.30, 0.68, 0.02],
    ),
    cst4=ss.choice(
        a=[NugentScore.NORMAL, NugentScore.INTERMEDIATE, NugentScore.BV],
        p=[0.05, 0.17, 0.78],  # 78% BV detection vs baseline 58%
    ),
)

# Define the parameter space for LBP valuation scenarios
scenario_params = sc.objdict()
scenario_params.efficacy_levels = [0.5, 0.65, 0.8]
scenario_params.duration_levels = [6, 12, 18]
scenario_params.duration_std = 4
scenario_params.duration_threshold = 12
scenario_params.stability = 0.1

# ============================================================================
# OUTPUT DIRECTORY CONFIGURATION
# ============================================================================

# Optional suffix for output folder name
# Example: "final_results" will create "results/20251216_final_results/"
OUTPUT_FOLDER_SUFFIX = ""  # Leave empty for just date, or add custom text

# Create output folder with date stamp
current_date = datetime.now().strftime("%Y%m%d")
if OUTPUT_FOLDER_SUFFIX:
    output_folder_name = f"{current_date}_{OUTPUT_FOLDER_SUFFIX}"
else:
    output_folder_name = current_date

OUTPUT_DIR = Path("results") / output_folder_name
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

print(f"\n{'='*80}")
print(f"OUTPUT DIRECTORY: {OUTPUT_DIR.absolute()}")
print(f"{'='*80}\n")

# Results file path will be set after argument parsing to include sensitivity suffix if needed

# ============================================================================
# SIMULATION CREATION FUNCTIONS
# ============================================================================


# Define BaselineCohortCapture class OUTSIDE the loop so isinstance() works correctly
class BaselineCohortCapture(ss.Analyzer):
    """Analyzer to capture and store baseline CST4 cohort UIDs at a specific timepoint."""

    def __init__(
        self, name="baseline_cohort_capture", capture_year=2024, age_range=(18, 40)
    ):
        super().__init__()
        self.name = name
        self.capture_year = capture_year
        self.age_range = age_range
        self.baseline_cohort_uids = None  # Will store UIDs of CST4 women at baseline
        self.captured = False
        self.capture_ti = None  # Will be set in init_pre

    def init_pre(self, sim):
        # Calculate the last timestep of the capture year (December)
        # Similar to cohort_tracker logic
        self.capture_ti = sc.findfirst(sim.t.yearvec, self.capture_year + 1) - 1
        super().init_pre(sim)

    def step(self):
        # Capture the CST4 cohort at the last timestep of capture_year
        if not self.captured and self.ti == self.capture_ti:
            # Get women aged 18-40 with CST4 at baseline
            bv = self.sim.diseases.bv
            cst4_uids = (bv.cst == 4).uids

            # Filter by age range
            age_mask = (self.sim.people.age >= self.age_range[0]) & (
                self.sim.people.age < self.age_range[1]
            )
            age_uids = age_mask.uids

            # Store the intersection - these are our baseline cohort
            self.baseline_cohort_uids = ss.uids(np.intersect1d(cst4_uids, age_uids))
            self.captured = True


def get_captured_baseline_cohort(sim):
    """Get the captured baseline CST4 cohort (same UIDs throughout simulation)"""
    # The BaselineCohortCapture analyzer is at index 1
    # (index 0 is calibresults() added by make_sim_components)
    analyzer = sim.analyzers[1]

    if (
        hasattr(analyzer, "baseline_cohort_uids")
        and analyzer.baseline_cohort_uids is not None
    ):
        return analyzer.baseline_cohort_uids
    else:
        return ss.uids()


def create_lbp_valuation_sims(
    calib_pars,
    scenario_list,
    n_agents=50e3,
    target_group="bv_women",
    seed_list=None,
    nugent_tpm=None,
    responder_mode="dynamic",
):
    """Create LBP valuation simulations with multiple random seeds for RCT-style analysis.

    Args:
        calib_pars: Calibrated parameters
        scenario_list: List of scenario dictionaries
        n_agents: Number of agents to simulate
        target_group: Target group for the intervention ('bv_women')
        seed_list: List of random seeds to run (default: SEED_LIST global variable)
        nugent_tpm: Optional custom Nugent test positivity matrix (dict with cst1, cst3, cst4 keys)
        responder_mode: Responder mode for MTZ treatment ('static' or 'dynamic', default: 'dynamic')
    """
    if seed_list is None:
        seed_list = SEED_LIST

    if target_group == "bv_women":
        age_range = (18, 40)
    else:
        raise ValueError(f"Unknown target_group: {target_group}")

    to_treat = lambda sim: sim.interventions["mtz"].just_treated

    # Create baseline simulations (one per seed)
    sims = sc.autolist()

    for seed in seed_list:
        # Update calib_pars with the specified seed
        calib_pars_seed = sc.dcp(calib_pars)
        calib_pars_seed["seed"] = seed

        # Set responder mode for MTZ treatment
        if "mtz_pars" not in calib_pars_seed:
            calib_pars_seed["mtz_pars"] = {}
        calib_pars_seed["mtz_pars"]["responder_mode"] = responder_mode

        # Update nugent TPM if custom TPM provided
        if nugent_tpm is not None:
            if "nugent_pars" not in calib_pars_seed:
                calib_pars_seed["nugent_pars"] = {}
            calib_pars_seed["nugent_pars"]["tpm"] = nugent_tpm

        # Extract nugent_pars before passing to make_sim_components (which doesn't accept it)
        nugent_pars = calib_pars_seed.pop("nugent_pars", None)

        sim_args = make_sim_components(
            n_agents=n_agents,
            verbose=-1,
            start=1990,
            stop=2027,
            use_pathways=False,  # Disable pathways - RCT uses custom screening paradigm
            **calib_pars_seed,
        )

        # Remove default nugent and mtz interventions (added by make_sim_components when use_pathways=False)
        # These use symptomatic screening with default 7.5% coverage
        # RCT design: no historical treatment, only RCT screening starting 2024
        sim_args["interventions"] = [
            intv
            for intv in sim_args["interventions"]
            if intv.name not in ["nugent", "mtz"]
        ]

        # Add the baseline cohort capture analyzer (using top-level class)
        baseline_cohort_analyzer = BaselineCohortCapture(
            name="baseline_cohort_capture", capture_year=2024, age_range=age_range
        )
        sim_args["analyzers"] += [baseline_cohort_analyzer]

        # Add cohort tracker analyzer that tracks the CAPTURED baseline cohort
        from analyzers import cohort_tracker

        cohort_tracker_analyzer = cohort_tracker(
            start_year=2024,
            start_beginning=False,
            who_to_track=get_captured_baseline_cohort,
        )
        sim_args["analyzers"] += [cohort_tracker_analyzer]

        # Add baseline Nugent testing BEFORE MTZ treatment (2025)
        from interventions import nugent

        nugent_baseline = nugent(
            name="nugent_baseline",
            pars=nugent_pars,
            eligibility=get_captured_baseline_cohort,
            **time_units,
        )
        nugent_baseline.pars.start_year = 2025
        nugent_baseline.pars.stop_year = 2025
        sim_args["interventions"].append(nugent_baseline)

        # Add RCT MTZ treatment for ALL women in the captured baseline cohort
        mtz = treat_BV(
            name="mtz",
            eligibility=get_captured_baseline_cohort,
            pars=sc.mergedicts(
                calib_pars_seed["mtz_pars"],
                sc.objdict(
                    start_year=2025, stop_year=2025, p_seek_care=ss.bernoulli(p=1)
                ),
            ),
            **time_units,
        )
        sim_args["interventions"].append(mtz)

        # Add Nugent testing immediately AFTER MTZ treatment (2025)
        nugent_post_mtz = nugent(
            name="nugent_post_mtz",
            pars=nugent_pars,
            eligibility=get_captured_baseline_cohort,
            **time_units,
        )
        nugent_post_mtz.pars.start_year = 2025
        nugent_post_mtz.pars.stop_year = 2025
        sim_args["interventions"].append(nugent_post_mtz)

        # Add Nugent testing at 1 month post-treatment (2025 + 1 month ≈ 2025.08)

        nugent_1m = nugent(
            name="nugent_1m",
            pars=nugent_pars,
            eligibility=get_captured_baseline_cohort,
            **time_units,
        )
        nugent_1m.pars.start_year = 2025.08
        nugent_1m.pars.stop_year = 2025.08
        sim_args["interventions"].append(nugent_1m)

        # Add repeat Nugent testing at 6 months post-treatment (2025.5)
        nugent_6m = nugent(
            name="nugent_6m",
            pars=nugent_pars,
            eligibility=get_captured_baseline_cohort,
            **time_units,
        )
        nugent_6m.pars.start_year = 2025.5
        nugent_6m.pars.stop_year = 2025.5
        sim_args["interventions"].append(nugent_6m)

        # Add repeat Nugent testing at 12 months post-treatment (2026)
        nugent_12m = nugent(
            name="nugent_12m",
            pars=nugent_pars,
            eligibility=get_captured_baseline_cohort,
            **time_units,
        )
        nugent_12m.pars.start_year = 2026
        nugent_12m.pars.stop_year = 2026
        sim_args["interventions"].append(nugent_12m)

        # Create baseline simulation (no LBP)
        sim = ss.Sim(**sim_args)
        sim.pars.rand_seed = seed
        sim.label = "No LBP"
        sim.meta = sc.objdict(efficacy=0, duration=0, stability=1.0, seed=seed)
        sims.append(sim)

    # Create LBP scenarios (one per scenario per seed)
    for scenario in scenario_list:
        efficacy = scenario["efficacy"]
        duration = scenario["duration"]
        duration_std = scenario["duration_std"]
        duration_threshold = scenario["duration_threshold"]
        stability = scenario["stability"]

        for seed in seed_list:
            # Update calib_pars with the specified seed
            calib_pars_seed = sc.dcp(calib_pars)
            calib_pars_seed["seed"] = seed

            # Set responder mode for MTZ treatment
            if "mtz_pars" not in calib_pars_seed:
                calib_pars_seed["mtz_pars"] = {}
            calib_pars_seed["mtz_pars"]["responder_mode"] = responder_mode

            # Update nugent TPM if custom TPM provided
            if nugent_tpm is not None:
                if "nugent_pars" not in calib_pars_seed:
                    calib_pars_seed["nugent_pars"] = {}
                calib_pars_seed["nugent_pars"]["tpm"] = nugent_tpm

            # Extract nugent_pars before passing to make_sim_components (which doesn't accept it)
            nugent_pars = calib_pars_seed.pop("nugent_pars", None)

            sim_args = make_sim_components(
                n_agents=n_agents,
                verbose=-1,
                start=1990,
                stop=2027,
                use_pathways=False,  # Disable pathways - RCT uses custom screening paradigm
                **calib_pars_seed,
            )

            # Remove default nugent and mtz interventions (added by make_sim_components when use_pathways=False)
            # These use symptomatic screening with default 7.5% coverage
            # RCT design: no historical treatment, only RCT screening starting 2024
            sim_args["interventions"] = [
                intv
                for intv in sim_args["interventions"]
                if intv.name not in ["nugent", "mtz"]
            ]

            # Add the baseline cohort capture analyzer (using top-level class)
            baseline_cohort_analyzer = BaselineCohortCapture(
                name="baseline_cohort_capture", capture_year=2024, age_range=age_range
            )
            sim_args["analyzers"] += [baseline_cohort_analyzer]

            # Add cohort tracker analyzer that tracks the CAPTURED baseline cohort
            from analyzers import cohort_tracker

            cohort_tracker_analyzer = cohort_tracker(
                start_year=2024,
                start_beginning=False,
                who_to_track=get_captured_baseline_cohort,
            )
            sim_args["analyzers"] += [cohort_tracker_analyzer]

            # Add baseline Nugent testing BEFORE MTZ treatment (2025)
            from interventions import nugent

            nugent_baseline = nugent(
                name="nugent_baseline",
                pars=nugent_pars,
                eligibility=get_captured_baseline_cohort,
                **time_units,
            )
            nugent_baseline.pars.start_year = 2025
            nugent_baseline.pars.stop_year = 2025
            sim_args["interventions"].append(nugent_baseline)

            # Add RCT MTZ treatment for ALL women in the captured baseline cohort
            mtz = treat_BV(
                name="mtz",
                eligibility=get_captured_baseline_cohort,
                pars=sc.mergedicts(
                    calib_pars_seed["mtz_pars"],
                    sc.objdict(
                        start_year=2025, stop_year=2025, p_seek_care=ss.bernoulli(p=1)
                    ),
                ),
                **time_units,
            )
            sim_args["interventions"].append(mtz)

            # Add Nugent testing at 1 month post-treatment (2025 + 1 month ≈ 2025.08)
            nugent_1m = nugent(
                name="nugent_1m",
                pars=nugent_pars,
                eligibility=get_captured_baseline_cohort,
                **time_units,
            )
            nugent_1m.pars.start_year = 2025.08
            nugent_1m.pars.stop_year = 2025.08
            sim_args["interventions"].append(nugent_1m)

            # Add repeat Nugent testing at 6 months post-treatment (2025.5)
            nugent_6m = nugent(
                name="nugent_6m",
                pars=nugent_pars,
                eligibility=get_captured_baseline_cohort,
                **time_units,
            )
            nugent_6m.pars.start_year = 2025.5
            nugent_6m.pars.stop_year = 2025.5
            sim_args["interventions"].append(nugent_6m)

            # Add repeat Nugent testing at 12 months post-treatment (2026)
            nugent_12m = nugent(
                name="nugent_12m",
                pars=nugent_pars,
                eligibility=get_captured_baseline_cohort,
                **time_units,
            )
            nugent_12m.pars.start_year = 2026
            nugent_12m.pars.stop_year = 2026
            sim_args["interventions"].append(nugent_12m)

            # Create LBP intervention
            lbp = lbp_treatment(
                pars=sc.objdict(
                    start_year=2025,
                    stop_year=2025,
                    p_seek_care=ss.bernoulli(p=1),
                ),
                eligibility=to_treat,
                name="lbp",
            )

            lbp_copy = sc.dcp(lbp)
            lbp_copy.pars["tx_effectiveness"]["durable_cst3"] = efficacy
            lbp_copy.pars["duration_threshold"] = ss.months(duration_threshold)
            lbp_copy.pars["baseline_dur_durable_cst_change"] = ss.lognorm_ex(
                mean=duration, std=duration_std, unit="months", strict=False
            )
            lbp_copy.pars["rr_durable_cst1"] = stability

            sim_args_copy = sc.dcp(sim_args)
            sim_args_copy["interventions"] += [lbp_copy]

            # Add Nugent testing immediately AFTER MTZ + LBP treatment (2025)
            nugent_post_mtz = nugent(
                name="nugent_post_mtz",
                pars=nugent_pars,
                eligibility=get_captured_baseline_cohort,
                **time_units,
            )
            nugent_post_mtz.pars.start_year = 2025
            nugent_post_mtz.pars.stop_year = 2025
            sim_args_copy["interventions"].append(nugent_post_mtz)

            sim = ss.Sim(**sim_args_copy)
            sim.pars.rand_seed = seed
            sim.label = f"Eff={int(efficacy*100)}%, Mean Dur={duration}m"
            sim.meta = sc.objdict(
                efficacy=efficacy, duration=duration, stability=stability, seed=seed
            )
            sims.append(sim)

    return sims


# ============================================================================
# RESULT EXTRACTION FUNCTIONS
# ============================================================================


def extract_full_results(sims):
    """Extract Nugent test results AND cohort tracker data from RCT simulations."""
    extracted_results = []
    for sim in sims:
        year_idx = sc.findfirst(sim.t.yearvec, 2025)

        # Extract Nugent results from baseline (before MTZ, 2025)
        nugent_baseline = sim.interventions["nugent_baseline"]
        n_tested_baseline = int(nugent_baseline.results["new_tests"][:].sum())
        n_normal_baseline = int(nugent_baseline.results["n_normal"][:].sum())
        n_intermediate_baseline = int(
            nugent_baseline.results["n_intermediate"][:].sum()
        )
        n_bv_baseline = int(nugent_baseline.results["n_bv"][:].sum())

        # Extract Nugent results from post-MTZ (after MTZ, 2025)
        nugent_post_mtz = sim.interventions["nugent_post_mtz"]
        n_tested_post_mtz = int(nugent_post_mtz.results["new_tests"][:].sum())
        n_normal_post_mtz = int(nugent_post_mtz.results["n_normal"][:].sum())
        n_intermediate_post_mtz = int(
            nugent_post_mtz.results["n_intermediate"][:].sum()
        )
        n_bv_post_mtz = int(nugent_post_mtz.results["n_bv"][:].sum())

        # Extract Nugent results from 1 month post-treatment (2025.08)
        nugent_1m = sim.interventions["nugent_1m"]
        n_tested_1m = int(nugent_1m.results["new_tests"][:].sum())
        n_normal_1m = int(nugent_1m.results["n_normal"][:].sum())
        n_intermediate_1m = int(nugent_1m.results["n_intermediate"][:].sum())
        n_bv_1m = int(nugent_1m.results["n_bv"][:].sum())

        # Extract Nugent results from 6 months (2025.5)
        nugent_6m = sim.interventions["nugent_6m"]
        n_tested_6m = int(nugent_6m.results["new_tests"][:].sum())
        n_normal_6m = int(nugent_6m.results["n_normal"][:].sum())
        n_intermediate_6m = int(nugent_6m.results["n_intermediate"][:].sum())
        n_bv_6m = int(nugent_6m.results["n_bv"][:].sum())

        # Extract Nugent results from 12 months (2026)
        nugent_12m = sim.interventions["nugent_12m"]
        n_tested_12m = int(nugent_12m.results["new_tests"][:].sum())
        n_normal_12m = int(nugent_12m.results["n_normal"][:].sum())
        n_intermediate_12m = int(nugent_12m.results["n_intermediate"][:].sum())
        n_bv_12m = int(nugent_12m.results["n_bv"][:].sum())

        result_dict = {
            "label": sim.label,
            "seed": sim.meta.seed,
            "meta": {
                "efficacy": sim.meta.efficacy,
                "duration": sim.meta.duration,
                "stability": sim.meta.stability,
                "seed": sim.meta.seed,
            },
            "year_idx_intervention": year_idx,
            "yearvec": sim.t.yearvec,
            "timevec": sim.results.timevec,
            "cohort_tracker": {
                "cst1_prevalence": sim.results.cohort_tracker["cst1_prevalence"],
                "cst3_prevalence": sim.results.cohort_tracker["cst3_prevalence"],
                "cst4_prevalence": sim.results.cohort_tracker["cst4_prevalence"],
                "ptbs": sim.results.cohort_tracker["ptbs"],
                "deliveries": sim.results.cohort_tracker["deliveries"],
                "new_hiv_infections": sim.results.cohort_tracker["new_hiv_infections"],
                "n_treated": sim.results.cohort_tracker["n_treated"],
            },
            "nugent_baseline": {
                "n_tested": n_tested_baseline,
                "n_normal": n_normal_baseline,
                "n_intermediate": n_intermediate_baseline,
                "n_bv": n_bv_baseline,
            },
            "nugent_post_mtz": {
                "n_tested": n_tested_post_mtz,
                "n_normal": n_normal_post_mtz,
                "n_intermediate": n_intermediate_post_mtz,
                "n_bv": n_bv_post_mtz,
            },
            "nugent_1m": {
                "n_tested": n_tested_1m,
                "n_normal": n_normal_1m,
                "n_intermediate": n_intermediate_1m,
                "n_bv": n_bv_1m,
            },
            "nugent_6m": {
                "n_tested": n_tested_6m,
                "n_normal": n_normal_6m,
                "n_intermediate": n_intermediate_6m,
                "n_bv": n_bv_6m,
            },
            "nugent_12m": {
                "n_tested": n_tested_12m,
                "n_normal": n_normal_12m,
                "n_intermediate": n_intermediate_12m,
                "n_bv": n_bv_12m,
            },
            "lbp_intervention": None,
        }

        # Extract LBP intervention data if present
        if "lbp" in sim.interventions:
            lbp = sim.interventions["lbp"]
            result_dict["lbp_intervention"] = {
                "lbp_duration": lbp.lbp_duration[:],
                "achieved_permanent_cst1": lbp.achieved_permanent_cst1[:],
            }

        extracted_results.append(result_dict)

    return extracted_results


# ============================================================================
# SCENARIO DEFINITIONS
# ============================================================================


def create_main_scenarios():
    """Create main analysis scenarios (full factorial design)."""
    scenario_list = []
    for eff in scenario_params.efficacy_levels:
        for dur in scenario_params.duration_levels:
            scenario_list.append(
                {
                    "efficacy": eff,
                    "duration": dur,
                    "duration_std": scenario_params.duration_std,
                    "duration_threshold": scenario_params.duration_threshold,
                    "stability": scenario_params.stability,
                }
            )
    return scenario_list


# ============================================================================
# MAIN EXECUTION FUNCTIONS
# ============================================================================


def run_main_analysis(
    results_file, nugent_tpm=None, responder_mode="dynamic", force=False
):
    """Run main LBP valuation RCT analysis.

    Args:
        results_file: Path to save results
        nugent_tpm: Optional custom Nugent TPM
        responder_mode: Responder mode for MTZ treatment ('static' or 'dynamic', default: 'dynamic')
        force: Force rerun even if results exist
    """
    if not force and os.path.exists(results_file):
        print(f"Main analysis results already exist at {results_file}")
        print("Use --force to rerun.")
        return

    print("\n" + "=" * 80)
    print("RUNNING LBP VALUATION RCT ANALYSIS")
    print("=" * 80)

    scenario_list = create_main_scenarios()
    print(
        f"\nCreating {len(scenario_list)} scenarios × {N_SEEDS} seeds = {len(scenario_list)*N_SEEDS + N_SEEDS} simulations"
    )

    sims = create_lbp_valuation_sims(
        calib_pars,
        scenario_list,
        n_agents=50e3,
        target_group="bv_women",
        seed_list=SEED_LIST,
        nugent_tpm=nugent_tpm,
        responder_mode=responder_mode,
    )

    print(f"Created {len(sims)} total simulations")
    print(f"Running all simulations in parallel...")

    # Run in batches to reduce memory pressure and avoid buffer conflicts
    total_batches = (len(sims) - 1) // BATCH_SIZE + 1
    total_start_time = time.time()

    for i in range(0, len(sims), BATCH_SIZE):
        batch = sims[i : i + BATCH_SIZE]
        batch_num = i // BATCH_SIZE + 1
        print(
            f"  Processing batch {batch_num}/{total_batches} ({len(batch)} simulations)...",
            end=" ",
            flush=True,
        )

        batch_start_time = time.time()
        ss.parallel(batch)
        batch_elapsed = time.time() - batch_start_time

        print(
            f"completed in {batch_elapsed:.1f}s ({batch_elapsed/len(batch):.1f}s per sim)"
        )

    total_elapsed = time.time() - total_start_time
    print(
        f"Parallel execution complete in {total_elapsed:.1f}s ({total_elapsed/60:.1f} minutes). Extracting results..."
    )

    extracted_results = extract_full_results(sims)

    sc.saveobj(results_file, extracted_results)
    print(f"Results saved to {results_file}")
    print("=" * 80 + "\n")


# ============================================================================
# COMMAND LINE INTERFACE
# ============================================================================


def main():
    """Main entry point for command line execution."""
    global BATCH_SIZE

    parser = argparse.ArgumentParser(
        description="Run LBP valuation RCT simulations and save results.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Run baseline analysis
  python run_lbp_valuation_rct.py

  # Run sensitivity analysis
  python run_lbp_valuation_rct.py --nugent-sensitivity

  # Run both baseline and sensitivity analyses
  python run_lbp_valuation_rct.py --run-all

  # Force rerun even if results exist
  python run_lbp_valuation_rct.py --force

  # Override batch size for VM with many cores
  python run_lbp_valuation_rct.py --batch-size 60
        """,
    )

    parser.add_argument(
        "--force", action="store_true", help="Force rerun even if results exist"
    )
    parser.add_argument(
        "--batch-size",
        type=int,
        default=None,
        help=f"Override batch size for parallel processing (default: auto-detect, currently {BATCH_SIZE})",
    )
    parser.add_argument(
        "--nugent-sensitivity",
        action="store_true",
        help="Run with improved Nugent TPM sensitivity (CST IV: 78%% BV detection vs baseline 58%%)",
    )
    parser.add_argument(
        "--run-all",
        action="store_true",
        help="Run both baseline and sensitivity analyses",
    )

    args = parser.parse_args()

    # Override BATCH_SIZE if specified
    if args.batch_size is not None:
        BATCH_SIZE = args.batch_size
        print(f"Batch size overridden to: {BATCH_SIZE}")

    # Always use dynamic responder mode (default)
    RESPONDER_MODE = "dynamic"

    # Check for conflicting arguments
    if args.run_all and args.nugent_sensitivity:
        print(
            "WARNING: --run-all flag will run both baseline and sensitivity analyses."
        )
        print("         --nugent-sensitivity flag will be ignored.")
        print()

    # Determine which analyses to run
    if args.run_all:
        analyses_to_run = [
            {
                "name": "BASELINE",
                "nugent_tpm": None,
                "suffix": "",
                "description": "BASELINE (CST IV BV detection: 58%)",
            },
            {
                "name": "SENSITIVITY",
                "nugent_tpm": NUGENT_TPM_SENSITIVITY,
                "suffix": "_nugent_sensitivity",
                "description": "IMPROVED SENSITIVITY (CST IV BV detection: 78%)",
            },
        ]
    else:
        # Single analysis based on nugent_sensitivity flag
        if args.nugent_sensitivity:
            nugent_tpm = NUGENT_TPM_SENSITIVITY
            suffix = "_nugent_sensitivity"
            description = "IMPROVED SENSITIVITY (CST IV BV detection: 78%)"
            name = "SENSITIVITY"
        else:
            nugent_tpm = None
            suffix = ""
            description = "BASELINE (CST IV BV detection: 58%)"
            name = "BASELINE"

        analyses_to_run = [
            {
                "name": name,
                "nugent_tpm": nugent_tpm,
                "suffix": suffix,
                "description": description,
            }
        ]

    # Run each analysis
    for i, analysis in enumerate(analyses_to_run):
        results_file = (
            OUTPUT_DIR
            / f"lbp_rct_valuation_results_uncertainty{analysis['suffix']}.obj"
        )

        print("\n" + "=" * 80)
        print(f"LBP VALUATION RCT SIMULATIONS - {analysis['name']}")
        if args.run_all:
            print(f"Analysis {i+1} of {len(analyses_to_run)}")
        print("=" * 80)
        print(f"Number of seeds per scenario: {N_SEEDS}")
        print(f"Output directory: {OUTPUT_DIR.absolute()}")
        print(f"Results file: {results_file.name}")
        print(f"Nugent TPM: {analysis['description']}")
        print(f"Responder mode: DYNAMIC (default)")
        print("=" * 80)

        # Run the analysis
        run_main_analysis(
            results_file=results_file,
            nugent_tpm=analysis["nugent_tpm"],
            force=args.force,
        )

    print("\n" + "=" * 80)
    print("ALL ANALYSES COMPLETE")
    print("=" * 80)
    print(f"\nResults saved to: {OUTPUT_DIR.absolute()}")
    if args.run_all:
        print(f"\nBaseline results: lbp_rct_valuation_results_uncertainty.obj")
        print(
            f"Sensitivity results: lbp_rct_valuation_results_uncertainty_nugent_sensitivity.obj"
        )
    else:
        print(
            f"Results file: {analyses_to_run[0]['suffix'] and 'lbp_rct_valuation_results_uncertainty_nugent_sensitivity.obj' or 'lbp_rct_valuation_results_uncertainty.obj'}"
        )
    print(f"\nResults can be loaded in analysis notebooks with:")
    print(
        f"  results = sc.loadobj('results/lbp_rct_valuation_results_uncertainty.obj')"
    )
    print("\n")


if __name__ == "__main__":
    main()
