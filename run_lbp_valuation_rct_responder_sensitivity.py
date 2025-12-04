"""
Run LBP valuation RCT simulations comparing static vs dynamic responder modes.

This sensitivity analysis compares two responder mode settings:
- 'static': Responder status is set at birth and never changes
- 'dynamic': Responder status is re-sampled every timestep for all agents

The analysis runs a subset of scenarios:
- Efficacy: 65%, 80%
- Duration: 12, 18 months
- 25 random seeds per scenario

Usage:
    python run_lbp_valuation_rct_responder_sensitivity.py [--force] [--batch-size N]

Examples:
    python run_lbp_valuation_rct_responder_sensitivity.py
    python run_lbp_valuation_rct_responder_sensitivity.py --batch-size 60
    python run_lbp_valuation_rct_responder_sensitivity.py --force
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

# Uncertainty quantification parameters
N_SEEDS = 25  # Number of random seeds for uncertainty quantification
SEED_LIST = list(range(N_SEEDS))  # Seeds 0-24

# Define the parameter space for sensitivity analysis (subset of full scenarios)
scenario_params = sc.objdict()
scenario_params.efficacy_levels = [0.65, 0.8]  # Subset
scenario_params.duration_levels = [12, 18]  # Subset
scenario_params.duration_std = 4
scenario_params.duration_threshold = 12
scenario_params.stability = 0.1

# Responder modes to test
RESPONDER_MODES = ['static', 'dynamic']

# Results file paths
RESULTS_FILE_STATIC = "results/lbp_valuation_results_responder_static.obj"
RESULTS_FILE_DYNAMIC = "results/lbp_valuation_results_responder_dynamic.obj"

# ============================================================================
# SIMULATION CREATION FUNCTIONS
# ============================================================================


def create_lbp_valuation_sims(
    calib_pars, scenario_list, responder_mode, n_agents=50e3, target_group="bv_women", seed_list=None
):
    """Create LBP valuation simulations with specified responder mode.

    Args:
        calib_pars: Calibrated parameters
        scenario_list: List of scenario dictionaries
        responder_mode: 'static' or 'dynamic'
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

        # Update MTZ responder_mode to match
        calib_pars_seed["mtz_pars"]["responder_mode"] = responder_mode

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

        # Add MTZ treatment with specified responder_mode
        mtz = treat_BV(
            name="mtz",
            eligibility=inclusion_criteria,
            pars=sc.mergedicts(
                calib_pars_seed["mtz_pars"],
                sc.objdict(
                    start_year=2025,
                    stop_year=2025,
                    p_seek_care=ss.bernoulli(p=1),
                    responder_mode=responder_mode  # Set responder mode
                ),
            ),
            **time_units,
        )
        sim_args["interventions"][6] = mtz

        # Create baseline simulation (no LBP)
        sim = ss.Sim(**sim_args)
        sim.pars.rand_seed = seed
        sim.label = "No LBP"
        sim.meta = sc.objdict(
            efficacy=0,
            duration=0,
            stability=1.0,
            seed=seed,
            responder_mode=responder_mode
        )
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

            # Update MTZ responder_mode to match
            calib_pars_seed["mtz_pars"]["responder_mode"] = responder_mode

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

            # Add MTZ treatment with specified responder_mode
            mtz = treat_BV(
                name="mtz",
                eligibility=inclusion_criteria,
                pars=sc.mergedicts(
                    calib_pars_seed["mtz_pars"],
                    sc.objdict(
                        start_year=2025,
                        stop_year=2025,
                        p_seek_care=ss.bernoulli(p=1),
                        responder_mode=responder_mode  # Set responder mode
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
                efficacy=efficacy,
                duration=duration,
                stability=stability,
                seed=seed,
                responder_mode=responder_mode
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
                "responder_mode": sim.meta.responder_mode,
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


def create_sensitivity_scenarios():
    """Create sensitivity analysis scenarios (subset of full factorial design)."""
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


def run_responder_sensitivity_analysis(force=False):
    """Run responder mode sensitivity analysis."""
    scenario_list = create_sensitivity_scenarios()

    print("\n" + "=" * 80)
    print("RESPONDER MODE SENSITIVITY ANALYSIS")
    print("=" * 80)
    print(f"Scenarios: {len(scenario_list)} (efficacy × duration)")
    print(f"Seeds per scenario: {N_SEEDS}")
    print(f"Responder modes: {RESPONDER_MODES}")
    print(f"Total simulations per mode: {len(scenario_list)*N_SEEDS + N_SEEDS}")
    print("=" * 80 + "\n")

    for responder_mode in RESPONDER_MODES:
        results_file = RESULTS_FILE_STATIC if responder_mode == 'static' else RESULTS_FILE_DYNAMIC

        if not force and os.path.exists(results_file):
            print(f"Results for {responder_mode} mode already exist at {results_file}")
            print("Use --force to rerun.")
            continue

        print("\n" + "=" * 80)
        print(f"RUNNING ANALYSIS WITH RESPONDER_MODE = '{responder_mode}'")
        print("=" * 80)

        print(
            f"\nCreating {len(scenario_list)} scenarios × {N_SEEDS} seeds = {len(scenario_list)*N_SEEDS + N_SEEDS} simulations"
        )

        sims = create_lbp_valuation_sims(
            calib_pars,
            scenario_list,
            responder_mode=responder_mode,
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
        description="Run LBP valuation responder mode sensitivity analysis.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Run the sensitivity analysis
  python run_lbp_valuation_rct_responder_sensitivity.py

  # Force rerun even if results exist
  python run_lbp_valuation_rct_responder_sensitivity.py --force

  # Override batch size for VM with many cores
  python run_lbp_valuation_rct_responder_sensitivity.py --batch-size 60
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
    print("LBP VALUATION RESPONDER MODE SENSITIVITY ANALYSIS")
    print("=" * 80)
    print(f"Number of seeds per scenario: {N_SEEDS}")
    print(f"Responder modes: {RESPONDER_MODES}")
    print(f"Static mode results: {RESULTS_FILE_STATIC}")
    print(f"Dynamic mode results: {RESULTS_FILE_DYNAMIC}")
    print("=" * 80)

    # Run the sensitivity analysis
    run_responder_sensitivity_analysis(force=args.force)

    print("\n" + "=" * 80)
    print("SENSITIVITY ANALYSIS COMPLETE")
    print("=" * 80)
    print(f"\nResults have been saved to:")
    print(f"  - {RESULTS_FILE_STATIC}")
    print(f"  - {RESULTS_FILE_DYNAMIC}")
    print("\n")


if __name__ == "__main__":
    main()
