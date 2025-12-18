"""
Run LBP valuation RCT simulations and save results.

This script runs the RCT-style analysis from lbp_valuation.qmd with stochastic uncertainty
and saves the results to .obj files that can be loaded by the Quarto document.

The script automatically detects CPU count and sets batch size:
- 60 for machines with 60+ cores (VM)
- CPU_COUNT // 2 for smaller machines (minimum 10)
- Can be overridden with --batch-size flag

Usage:
    python run_lbp_valuation_rct.py [--force] [--batch-size N]

Examples:
    python run_lbp_valuation_rct.py
    python run_lbp_valuation_rct.py --batch-size 60
    python run_lbp_valuation_rct.py --force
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
        BATCH_SIZE = 60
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

# Results file path (using dated output directory)
RESULTS_FILE = OUTPUT_DIR / "lbp_rct_valuation_results_uncertainty.obj"

# ============================================================================
# SIMULATION CREATION FUNCTIONS
# ============================================================================


def create_lbp_valuation_sims(
    calib_pars, scenario_list, n_agents=50e3, target_group="bv_women", seed_list=None
):
    """Create LBP valuation simulations with multiple random seeds for RCT-style analysis.

    Args:
        calib_pars: Calibrated parameters
        scenario_list: List of scenario dictionaries
        n_agents: Number of agents to simulate
        target_group: Target group for the intervention ('bv_women')
        seed_list: List of random seeds to run (default: SEED_LIST global variable)
    """
    if seed_list is None:
        seed_list = SEED_LIST

    if target_group == "bv_women":
        age_range = (18, 40)

        def inclusion_criteria(sim):
            """Women aged 18-40 with BV by Nugent score"""
            # Get women with BV by Nugent score
            nugent_intv = sim.interventions["nugent"]
            bv_nugent_uids = nugent_intv.outcomes[NugentScore.BV]

            # Filter by age range
            age_mask = (sim.people.age >= age_range[0]) & (
                sim.people.age < age_range[1]
            )
            age_uids = age_mask.uids

            # Return intersection of BV by Nugent and age range
            return ss.uids(np.intersect1d(bv_nugent_uids, age_uids))

    else:
        raise ValueError(f"Unknown target_group: {target_group}")

    to_treat = lambda sim: sim.interventions["mtz"].just_treated

    # Create baseline simulations (one per seed)
    sims = sc.autolist()

    for seed in seed_list:
        # Update calib_pars with the specified seed
        calib_pars_seed = sc.dcp(calib_pars)
        calib_pars_seed["seed"] = seed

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

        # Add RCT-specific Nugent screening: Test ALL women aged 18-40 in 2024
        from interventions import nugent

        def rct_screening_eligibility(sim):
            """All women aged 18-40 in 2024 (RCT screening)"""
            age_mask = (sim.people.age >= age_range[0]) & (
                sim.people.age < age_range[1]
            )
            return age_mask.uids

        rct_nugent = nugent(
            name="nugent",
            pars=calib_pars_seed.get("nugent_pars"),
            eligibility=rct_screening_eligibility,
            **time_units,
        )
        rct_nugent.pars.start_year = 2024
        rct_nugent.pars.stop_year = 2024
        sim_args["interventions"].append(rct_nugent)

        # Create a simple analyzer to capture and store baseline BV+ cohort UIDs
        # This stores UIDs persistently across timesteps (unlike intervention.outcomes which resets)
        class BaselineCohortCapture(ss.Analyzer):
            def __init__(self, name="baseline_cohort_capture", capture_year=2024):
                super().__init__()
                self.name = name
                self.capture_year = capture_year
                self.baseline_bv_uids = (
                    None  # Will store UIDs after baseline Nugent test
                )
                self.captured = False

            def step(self):
                # Capture the cohort right after the baseline Nugent test runs in 2024
                current_year = self.sim.t.yearvec[self.ti]
                if (
                    not self.captured and current_year >= self.capture_year + 0.1
                ):  # Just after 2024
                    nugent_intv = self.sim.interventions["nugent"]
                    # Get all women who tested BV+ at baseline
                    self.baseline_bv_uids = nugent_intv.outcomes[NugentScore.BV].copy()
                    self.captured = True
                    print(
                        f"Captured baseline cohort: {len(self.baseline_bv_uids)} women with BV at baseline"
                    )

        # Add the baseline cohort capture analyzer
        baseline_cohort_analyzer = BaselineCohortCapture(
            name="baseline_cohort_capture", capture_year=2024
        )
        sim_args["analyzers"] += [baseline_cohort_analyzer]

        def get_baseline_cohort(sim):
            """Get the cohort of women who tested BV+ at baseline"""
            # Find the baseline cohort capture analyzer by name
            for analyzer in sim.analyzers:
                if (
                    hasattr(analyzer, "name")
                    and analyzer.name == "baseline_cohort_capture"
                ):
                    if analyzer.baseline_bv_uids is not None:
                        return analyzer.baseline_bv_uids
            # Fallback if called before capture (shouldn't happen)
            return ss.uids()

        # Add cohort tracker analyzer that tracks women with BV by Nugent in 2024
        from analyzers import cohort_tracker

        cohort_tracker_analyzer = cohort_tracker(
            start_year=2024, start_beginning=False, who_to_track=get_baseline_cohort
        )
        sim_args["analyzers"] += [cohort_tracker_analyzer]

        # Add RCT MTZ treatment for women who tested BV+ in 2024 screening
        mtz = treat_BV(
            name="mtz",
            eligibility=get_baseline_cohort,
            pars=sc.mergedicts(
                calib_pars_seed["mtz_pars"],
                sc.objdict(
                    start_year=2025, stop_year=2025, p_seek_care=ss.bernoulli(p=1)
                ),
            ),
            **time_units,
        )
        sim_args["interventions"].append(mtz)

        # Add repeat Nugent testing at 6 months post-treatment (mid-2025)
        # Test the ORIGINAL cohort, regardless of current BV status
        nugent_6m = nugent(
            name="nugent_6m",
            pars=calib_pars_seed.get("nugent_pars"),
            eligibility=get_baseline_cohort,
            **time_units,
        )
        nugent_6m.pars.start_year = 2025.5
        nugent_6m.pars.stop_year = 2025.5
        sim_args["interventions"].append(nugent_6m)

        # Add repeat Nugent testing at 12 months post-treatment (early 2026)
        # Test the ORIGINAL cohort, regardless of current BV status
        nugent_12m = nugent(
            name="nugent_12m",
            pars=calib_pars_seed.get("nugent_pars"),
            eligibility=get_baseline_cohort,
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

            # Add RCT-specific Nugent screening: Test ALL women aged 18-40 in 2024
            from interventions import nugent

            def rct_screening_eligibility_lbp(sim):
                """All women aged 18-40 in 2024 (RCT screening)"""
                age_mask = (sim.people.age >= age_range[0]) & (
                    sim.people.age < age_range[1]
                )
                return age_mask.uids

            rct_nugent = nugent(
                name="nugent",
                pars=calib_pars_seed.get("nugent_pars"),
                eligibility=rct_screening_eligibility_lbp,
                **time_units,
            )
            rct_nugent.pars.start_year = 2024
            rct_nugent.pars.stop_year = 2024
            sim_args["interventions"].append(rct_nugent)

            # Create a simple analyzer to capture and store baseline BV+ cohort UIDs
            # This stores UIDs persistently across timesteps (unlike intervention.outcomes which resets)
            class BaselineCohortCapture(ss.Analyzer):
                def __init__(self, name="baseline_cohort_capture", capture_year=2024):
                    super().__init__()
                    self.name = name
                    self.capture_year = capture_year
                    self.baseline_bv_uids = (
                        None  # Will store UIDs after baseline Nugent test
                    )
                    self.captured = False

                def step(self):
                    # Capture the cohort right after the baseline Nugent test runs in 2024
                    current_year = self.sim.t.yearvec[self.ti]
                    if (
                        not self.captured and current_year >= self.capture_year + 0.1
                    ):  # Just after 2024
                        nugent_intv = self.sim.interventions["nugent"]
                        # Get all women who tested BV+ at baseline
                        self.baseline_bv_uids = nugent_intv.outcomes[
                            NugentScore.BV
                        ].copy()
                        self.captured = True
                        print(
                            f"Captured baseline cohort: {len(self.baseline_bv_uids)} women with BV at baseline"
                        )

            # Add the baseline cohort capture analyzer
            baseline_cohort_analyzer = BaselineCohortCapture(
                name="baseline_cohort_capture", capture_year=2024
            )
            sim_args["analyzers"] += [baseline_cohort_analyzer]

            def get_baseline_cohort_lbp(sim):
                """Get the cohort of women who tested BV+ at baseline"""
                # Find the baseline cohort capture analyzer by name
                for analyzer in sim.analyzers:
                    if (
                        hasattr(analyzer, "name")
                        and analyzer.name == "baseline_cohort_capture"
                    ):
                        if analyzer.baseline_bv_uids is not None:
                            return analyzer.baseline_bv_uids
                # Fallback if called before capture (shouldn't happen)
                return ss.uids()

            # Add cohort tracker analyzer that tracks women with BV by Nugent in 2024
            from analyzers import cohort_tracker

            cohort_tracker_analyzer = cohort_tracker(
                start_year=2024,
                start_beginning=False,
                who_to_track=get_baseline_cohort_lbp,
            )
            sim_args["analyzers"] += [cohort_tracker_analyzer]

            # Add RCT MTZ treatment for women who tested BV+ in 2024 screening
            mtz = treat_BV(
                name="mtz",
                eligibility=get_baseline_cohort_lbp,
                pars=sc.mergedicts(
                    calib_pars_seed["mtz_pars"],
                    sc.objdict(
                        start_year=2025, stop_year=2025, p_seek_care=ss.bernoulli(p=1)
                    ),
                ),
                **time_units,
            )
            sim_args["interventions"].append(mtz)

            # Add repeat Nugent testing at 6 months post-treatment (mid-2025)
            # Test the ORIGINAL cohort, regardless of current BV status
            nugent_6m = nugent(
                name="nugent_6m",
                pars=calib_pars_seed.get("nugent_pars"),
                eligibility=get_baseline_cohort_lbp,
                **time_units,
            )
            nugent_6m.pars.start_year = 2025.5
            nugent_6m.pars.stop_year = 2025.5
            sim_args["interventions"].append(nugent_6m)

            # Add repeat Nugent testing at 12 months post-treatment (early 2026)
            # Test the ORIGINAL cohort, regardless of current BV status
            nugent_12m = nugent(
                name="nugent_12m",
                pars=calib_pars_seed.get("nugent_pars"),
                eligibility=get_baseline_cohort_lbp,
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

        # Extract Nugent results from baseline (2024)
        nugent_baseline = sim.interventions["nugent"]
        n_tested_baseline = int(nugent_baseline.results["new_tests"][:].sum())
        n_normal_baseline = int(nugent_baseline.results["n_normal"][:].sum())
        n_intermediate_baseline = int(
            nugent_baseline.results["n_intermediate"][:].sum()
        )
        n_bv_baseline = int(nugent_baseline.results["n_bv"][:].sum())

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


def run_main_analysis(force=False):
    """Run main LBP valuation RCT analysis."""
    if not force and os.path.exists(RESULTS_FILE):
        print(f"Main analysis results already exist at {RESULTS_FILE}")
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

    sc.saveobj(RESULTS_FILE, extracted_results)
    print(f"Results saved to {RESULTS_FILE}")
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
  # Run the analysis
  python run_lbp_valuation_rct.py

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

    args = parser.parse_args()

    # Override BATCH_SIZE if specified
    if args.batch_size is not None:
        BATCH_SIZE = args.batch_size
        print(f"Batch size overridden to: {BATCH_SIZE}")

    print("\n" + "=" * 80)
    print("LBP VALUATION RCT SIMULATIONS")
    print("=" * 80)
    print(f"Number of seeds per scenario: {N_SEEDS}")
    print(f"Output directory: {OUTPUT_DIR.absolute()}")
    print(f"Results file: {RESULTS_FILE.name}")
    print("=" * 80)

    # Run the analysis
    run_main_analysis(force=args.force)

    print("\n" + "=" * 80)
    print("ANALYSIS COMPLETE")
    print("=" * 80)
    print(f"\nResults saved to: {OUTPUT_DIR.absolute()}")
    print(f"Results file: {RESULTS_FILE.name}")
    print(f"\nResults can be loaded in analysis notebooks with:")
    print(f"  results = sc.loadobj('{RESULTS_FILE}')")
    print("\n")


if __name__ == "__main__":
    main()
