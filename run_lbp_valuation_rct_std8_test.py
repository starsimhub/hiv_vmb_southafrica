"""
Run LBP valuation RCT simulations with std=8 (OLD VERSION) to test if this is the cause of difference.

This is a TEST VERSION to compare results with std=8 vs std=4.
Results will be saved to a different file: results/lbp_valuation_results_uncertainty_std8_test.obj

Usage:
    python run_lbp_valuation_rct_std8_test.py [--force] [--batch-size N]
"""

import argparse
import os
import time
import multiprocessing
import sciris as sc
import starsim as ss
import numpy as np
from model import make_sim_components
from interventions import lbp_treatment, treat_BV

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

# Uncertainty quantification parameters - REDUCED TO 3 SEEDS FOR QUICK TEST
N_SEEDS = 3  # Just 3 seeds for quick test
SEED_LIST = list(range(N_SEEDS))

# Define the parameter space for LBP valuation scenarios
scenario_params = sc.objdict()
scenario_params.efficacy_levels = [0.5, 0.65, 0.8]
scenario_params.duration_levels = [6, 12, 18]
scenario_params.duration_std = 8  # CHANGED FROM 4 TO 8 (OLD VERSION)
scenario_params.duration_threshold = 12
scenario_params.stability = 0.1

# Results file path - DIFFERENT FILE FOR TEST
RESULTS_FILE = "results/lbp_valuation_results_uncertainty_std8_test.obj"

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
        inclusion_criteria = lambda sim: ss.uids(
            np.intersect1d(
                sim.diseases.bv.cst4.uids,
                (
                    (sim.people.age >= age_range[0]) & (sim.people.age < age_range[1])
                ).uids,
            )
        )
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
            **calib_pars_seed,
        )

        # Add cohort tracker analyzer
        from analyzers import cohort_tracker

        cohort_tracker_analyzer = cohort_tracker(
            start_year=2024, start_beginning=False, who_to_track=inclusion_criteria
        )
        sim_args["analyzers"] += [cohort_tracker_analyzer]

        # Add MTZ treatment
        mtz = treat_BV(
            name="mtz",
            eligibility=inclusion_criteria,
            pars=sc.mergedicts(
                calib_pars_seed["mtz_pars"],
                sc.objdict(
                    start_year=2025, stop_year=2025, p_seek_care=ss.bernoulli(p=1)
                ),
            ),
            **time_units,
        )
        sim_args["interventions"][6] = mtz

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
                **calib_pars_seed,
            )

            # Add cohort tracker analyzer
            from analyzers import cohort_tracker

            cohort_tracker_analyzer = cohort_tracker(
                start_year=2024, start_beginning=False, who_to_track=inclusion_criteria
            )
            sim_args["analyzers"] += [cohort_tracker_analyzer]

            # Add MTZ treatment
            mtz = treat_BV(
                name="mtz",
                eligibility=inclusion_criteria,
                pars=sc.mergedicts(
                    calib_pars_seed["mtz_pars"],
                    sc.objdict(
                        start_year=2025, stop_year=2025, p_seek_care=ss.bernoulli(p=1)
                    ),
                ),
                **time_units,
            )
            sim_args["interventions"][6] = mtz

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
    """Extract full results from RCT simulations."""
    extracted_results = []
    for sim in sims:
        year_idx = sc.findfirst(sim.t.yearvec, 2025)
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
            "new_hiv_infections_population": sim.results.hiv.new_infections,
            "new_hiv_infections_0_15": sim.results.hiv.new_infections_0_15,
            "new_hiv_infections_15_20": sim.results.hiv.new_infections_15_20,
            "new_hiv_infections_20_25": sim.results.hiv.new_infections_20_25,
            "new_hiv_infections_25_30": sim.results.hiv.new_infections_25_30,
            "new_hiv_infections_30_35": sim.results.hiv.new_infections_30_35,
            "new_hiv_infections_35_50": sim.results.hiv.new_infections_35_50,
            "new_hiv_infections_50_65": sim.results.hiv.new_infections_50_65,
            "new_hiv_infections_65_100": sim.results.hiv.new_infections_65_100,
            "lbp_intervention": None,
        }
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
    print("RUNNING LBP VALUATION RCT ANALYSIS (STD=8 TEST VERSION)")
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
        description="Run LBP valuation RCT simulations with std=8 (TEST VERSION).",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Run the test analysis with std=8
  python run_lbp_valuation_rct_std8_test.py

  # Force rerun even if results exist
  python run_lbp_valuation_rct_std8_test.py --force

  # Override batch size for VM with many cores
  python run_lbp_valuation_rct_std8_test.py --batch-size 60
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

    # Create results directory if it doesn't exist
    os.makedirs("results", exist_ok=True)

    print("\n" + "=" * 80)
    print("LBP VALUATION RCT SIMULATIONS (STD=8 TEST VERSION)")
    print("=" * 80)
    print(f"Number of seeds per scenario: {N_SEEDS}")
    print(f"Duration std: {scenario_params.duration_std} (OLD VERSION)")
    print(f"Results will be saved to: {RESULTS_FILE}")
    print("=" * 80)

    # Run the analysis
    run_main_analysis(force=args.force)

    print("\n" + "=" * 80)
    print("ANALYSIS COMPLETE")
    print("=" * 80)
    print(f"\nResults saved to: {RESULTS_FILE}")
    print("This is a TEST VERSION with std=8 to compare against std=4 results.")
    print("\n")


if __name__ == "__main__":
    main()
