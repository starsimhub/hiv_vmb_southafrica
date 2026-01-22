"""
Run LBP valuation population simulations and save results.

This script runs all main and sensitivity analyses from lbp_valuation_population.qmd
and saves the results to .obj files that can be loaded by the Quarto document.

The script automatically detects CPU count and sets batch size:
- 60 for machines with 60+ cores (VM)
- CPU_COUNT // 2 for smaller machines (minimum 10)
- Can be overridden with --batch-size flag

Usage:
    python run_lbp_valuation_population.py [--run-all] [--run-main] [--run-stability]
                                            [--run-intro-year] [--run-prenatal-lbp]
                                            [--run-responder-mode] [--batch-size N] [--force]

Examples:
    python run_lbp_valuation_population.py --run-all
    python run_lbp_valuation_population.py --run-main --run-stability
    python run_lbp_valuation_population.py --run-all --batch-size 60
    python run_lbp_valuation_population.py --run-main --force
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
from interventions import lbp_treatment, NugentScore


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
# Determines how many simulations to run in parallel at once
# Adjust this based on available CPU cores and memory
# Default: 60 for VM with many cores, scaled down for local machines
try:
    CPU_COUNT = multiprocessing.cpu_count()
    # Use 60 for machines with 60+ cores (VM), otherwise use half the CPU count (min 10)
    if CPU_COUNT >= 60:
        BATCH_SIZE = 60
    else:
        BATCH_SIZE = max(10, CPU_COUNT // 2)
except:
    BATCH_SIZE = 10  # Fallback if CPU count detection fails
    CPU_COUNT = "unknown"

print(f"Detected {CPU_COUNT} CPUs, using batch size: {BATCH_SIZE}")

# Load calibrated parameters
calib_pars = sc.loadobj("results/calib_pars_oct6.obj")

# Uncertainty quantification parameters
N_SEEDS = 25  # Number of random seeds for uncertainty quantification
SEED_LIST = list(range(N_SEEDS))  # Seeds 0-49 for full analysis

# Define the parameter space for LBP valuation scenarios
scenario_params = sc.objdict()
scenario_params.efficacy_levels = [0.5, 0.65, 0.8]
scenario_params.duration_levels = [6, 12, 18]
scenario_params.duration_std = 4
scenario_params.duration_threshold = 12
scenario_params.stability = 0.1
scenario_params.intro_year = 2035

# Sensitivity analysis parameters
sensitivity_params = sc.objdict()
sensitivity_params.stability_sensitivity = 1.0  # (vs baseline 0.1)
sensitivity_params.improved_mtz_responder_cst3 = (
    0.92  # (vs baseline 0.82 from calib_pars) - improved MTZ response for durable_cst3
)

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

# Results file paths (using dated output directory)
RESULTS_FILE = OUTPUT_DIR / "lbp_population_valuation_results_uncertainty.obj"
STABILITY_RESULTS_FILE = (
    OUTPUT_DIR / "lbp_stability_sensitivity_results_uncertainty.obj"
)
INTRO_YEAR_RESULTS_FILE = (
    OUTPUT_DIR / "lbp_intro_year_sensitivity_results_uncertainty.obj"
)
PRENATAL_LBP_RESULTS_FILE = (
    OUTPUT_DIR / "lbp_prenatal_no_bv_sensitivity_results_uncertainty.obj"
)
IMPROVED_MTZ_RESULTS_FILE = (
    OUTPUT_DIR / "lbp_improved_mtz_sensitivity_results_uncertainty.obj"
)
CST4_RESPONDER_RESULTS_FILE = (
    OUTPUT_DIR / "lbp_cst4_responder_sensitivity_results_uncertainty.obj"
)
NON_BV_VDS_RESULTS_FILE = (
    OUTPUT_DIR / "lbp_non_bv_vds_sensitivity_results_uncertainty.obj"
)

# ============================================================================
# SIMULATION CREATION FUNCTIONS
# ============================================================================


def create_lbp_valuation_sims(
    calib_pars,
    scenario_list,
    n_agents=100e3,
    bv_required=True,
    responder_mode="dynamic",
    improved_mtz_responder_cst3=None,
    lbp_responder_cst4=None,
    p_non_bv_vds=0.2,
    seed_list=None,
):
    """Create LBP valuation simulations with CarePathway framework.

    Args:
        calib_pars: Calibrated parameters
        scenario_list: List of scenario dictionaries
        n_agents: Number of agents to simulate
        bv_required: If True (default), LBP only after MTZ treatment for BV.
                     If False, switches pregnancy_screening to routine (all pregnant)
                     at intro_year and gives LBP to INTERMEDIATE/NORMAL Nugent results.
        responder_mode: 'static' or 'dynamic' (default: 'dynamic') - controls how responder status is updated
        improved_mtz_responder_cst3: If provided, overrides the MTZ responder rate for durable_cst3 agents
        lbp_responder_cst4: If provided, sets the LBP responder rate for CST4 agents (default: 0.0)
        p_non_bv_vds: Prevalence of non-BV vaginal discharge symptoms (default: 0.2 = 20%)
        seed_list: List of random seeds to run (default: SEED_LIST global variable)
    """
    if seed_list is None:
        seed_list = SEED_LIST

    if len(scenario_list) > 0:
        intro_year = scenario_list[0]["intro_year"]
    else:
        intro_year = 2033

    # Determine whether to use routine prenatal screening
    routine_prenatal_start = intro_year if not bv_required else None

    sims = sc.autolist()

    # ========================================================================
    # BASELINE SIMULATIONS (No LBP)
    # ========================================================================
    for seed in seed_list:
        calib_pars_seed = sc.dcp(calib_pars)
        calib_pars_seed["seed"] = seed
        calib_pars_seed["mtz_pars"]["responder_mode"] = responder_mode

        sim_args_baseline = make_sim_components(
            n_agents=n_agents,
            verbose=-1,
            start=1990,
            stop=2050,
            use_pathways=True,  # Use CarePathway framework
            routine_prenatal_start_year=routine_prenatal_start,
            p_non_bv_vds=p_non_bv_vds,
            **calib_pars_seed,
        )

        # ================================================================
        # Improved MTZ (if specified): Replace standard MTZ starting at intro_year
        # ================================================================
        if improved_mtz_responder_cst3 is not None:
            # Stop standard MTZ interventions at intro_year
            for intv in sim_args_baseline["interventions"]:
                if intv.name == "mtz":
                    intv.pars.stop_year = intro_year
                elif intv.name == "mtz_prenatal_bv":
                    intv.pars.stop_year = intro_year

            # Create improved MTZ with higher responder rate
            from interventions import treat_BV

            improved_mtz_pars = sc.dcp(calib_pars_seed["mtz_pars"])
            improved_mtz_pars["responders"][
                "durable_cst3"
            ] = improved_mtz_responder_cst3

            # Improved MTZ for symptomatic (immediate treatment)
            improved_mtz_symptomatic = treat_BV(
                name="mtz_improved",
                pars=improved_mtz_pars,
                pathways=["symptomatic_screening", "pregnancy_symptomatic_screening"],
                require_nugent=False,  # Immediate treatment without nugent test
                **dict(dt=ss.months(1)),
            )
            improved_mtz_symptomatic.pars.start_year = intro_year
            sim_args_baseline["interventions"].append(improved_mtz_symptomatic)

            # Improved MTZ for asymptomatic prenatal (requires nugent BV+)
            improved_mtz_prenatal = treat_BV(
                name="mtz_improved_prenatal_bv",
                pars=improved_mtz_pars,
                pathways=["pregnancy_asymptomatic_screening"],
                require_nugent=True,  # Only treat if nugent test shows BV+
                **dict(dt=ss.months(1)),
            )
            improved_mtz_prenatal.pars.start_year = intro_year
            sim_args_baseline["interventions"].append(improved_mtz_prenatal)

        sim = ss.Sim(**sim_args_baseline)
        sim.pars.rand_seed = seed
        sim.label = "No LBP"
        sim.meta = sc.objdict(
            efficacy=0,
            duration=0,
            stability=1.0,
            intro_year=intro_year,
            bv_required=bv_required,
            seed=seed,
        )
        sims.append(sim)

    # ========================================================================
    # LBP SCENARIOS
    # ========================================================================
    for scenario in scenario_list:
        efficacy = scenario["efficacy"]
        duration = scenario["duration"]
        duration_std = scenario["duration_std"]
        duration_threshold = scenario["duration_threshold"]
        stability = scenario["stability"]
        intro_year = scenario["intro_year"]

        # Update routine prenatal start for this scenario
        routine_prenatal_start = intro_year if not bv_required else None

        for seed in seed_list:
            calib_pars_seed = sc.dcp(calib_pars)
            calib_pars_seed["seed"] = seed
            calib_pars_seed["mtz_pars"]["responder_mode"] = responder_mode

            sim_args = make_sim_components(
                n_agents=n_agents,
                verbose=-1,
                start=1990,
                stop=2050,
                use_pathways=True,
                routine_prenatal_start_year=routine_prenatal_start,
                p_non_bv_vds=p_non_bv_vds,
                **calib_pars_seed,
            )

            # ================================================================
            # Improved MTZ (if specified): Replace standard MTZ starting at intro_year
            # ================================================================
            if improved_mtz_responder_cst3 is not None:
                # Stop standard MTZ interventions at intro_year
                for intv in sim_args["interventions"]:
                    if intv.name == "mtz":
                        intv.pars.stop_year = intro_year
                    elif intv.name == "mtz_prenatal_bv":
                        intv.pars.stop_year = intro_year

                # Create improved MTZ with higher responder rate
                from interventions import treat_BV

                improved_mtz_pars = sc.dcp(calib_pars_seed["mtz_pars"])
                improved_mtz_pars["responders"][
                    "durable_cst3"
                ] = improved_mtz_responder_cst3

                # Improved MTZ for symptomatic (immediate treatment)
                improved_mtz_symptomatic = treat_BV(
                    name="mtz_improved",
                    pars=improved_mtz_pars,
                    pathways=[
                        "symptomatic_screening",
                        "pregnancy_symptomatic_screening",
                    ],
                    require_nugent=False,  # Immediate treatment without nugent test
                    **dict(dt=ss.months(1)),
                )
                improved_mtz_symptomatic.pars.start_year = intro_year
                sim_args["interventions"].append(improved_mtz_symptomatic)

                # Improved MTZ for asymptomatic prenatal (requires nugent BV+)
                improved_mtz_prenatal = treat_BV(
                    name="mtz_improved_prenatal_bv",
                    pars=improved_mtz_pars,
                    pathways=["pregnancy_asymptomatic_screening"],
                    require_nugent=True,  # Only treat if nugent test shows BV+
                    **dict(dt=ss.months(1)),
                )
                improved_mtz_prenatal.pars.start_year = intro_year
                sim_args["interventions"].append(improved_mtz_prenatal)

            # ================================================================
            # LBP Route 1: After MTZ treatment (always included)
            # ================================================================
            def lbp_post_mtz_eligibility(sim):
                """Women who just completed MTZ treatment (standard or improved)"""
                just_treated = ss.uids()

                # Check all MTZ treatment interventions
                if "mtz" in sim.interventions:
                    just_treated = just_treated.union(
                        sim.interventions["mtz"].just_treated
                    )
                if "mtz_prenatal_bv" in sim.interventions:
                    just_treated = just_treated.union(
                        sim.interventions["mtz_prenatal_bv"].just_treated
                    )
                if "mtz_improved" in sim.interventions:
                    just_treated = just_treated.union(
                        sim.interventions["mtz_improved"].just_treated
                    )
                if "mtz_improved_prenatal_bv" in sim.interventions:
                    just_treated = just_treated.union(
                        sim.interventions["mtz_improved_prenatal_bv"].just_treated
                    )

                return just_treated

            lbp_pars = sc.objdict(
                start_year=intro_year,
                p_seek_care=ss.bernoulli(
                    p=0.0
                ),  # Initialize at 0, will scale up over 5 years
                scaleup_duration=5,  # 5-year linear scale-up
                scaleup_start_year=intro_year,  # Start scale-up at intro year
                scaleup_max_coverage=1.0,  # Maximum coverage after scale-up
                tx_effectiveness={
                    "durable_cst1": 1.0,  # Keep default for CST1
                    "durable_cst3": efficacy,  # Variable efficacy for CST3
                },
                duration_threshold=ss.months(duration_threshold),
                baseline_dur_durable_cst_change=ss.lognorm_ex(
                    mean=duration, std=duration_std, unit="months", strict=False
                ),
                rr_durable_cst1=stability,
            )

            # Set LBP responder rates if custom CST4 rate provided
            if lbp_responder_cst4 is not None:
                lbp_pars.responders = {
                    "cst1": 1.0,
                    "cst3": 1.0,
                    "cst4": lbp_responder_cst4,
                }

            lbp = lbp_treatment(
                pars=lbp_pars,
                eligibility=lbp_post_mtz_eligibility,
                name="lbp",
            )

            sim_args["interventions"].append(lbp)

            # ================================================================
            # LBP Route 2: Pregnant INTERMEDIATE/NORMAL (only if bv_required=False)
            # ================================================================
            if not bv_required:

                def lbp_prenatal_non_bv_eligibility(sim):
                    """Pregnant women with INTERMEDIATE from asymptomatic pregnancy screening

                    Note: We only give LBP to INTERMEDIATE results. NORMAL results don't need treatment.
                    BV+ results already get MTZ+LBP via the mtz_prenatal_bv pathway.
                    """
                    nugent_intv = sim.interventions["nugent"]
                    pregnancy_asymptomatic_pathway = sim.interventions[
                        "pregnancy_asymptomatic_screening"
                    ]

                    # Only INTERMEDIATE results get LBP without MTZ
                    intermediate = (
                        pregnancy_asymptomatic_pathway.seeking_care.intersect(
                            nugent_intv.outcomes[NugentScore.INTERMEDIATE]
                        )
                    )

                    return intermediate

                lbp_prenatal_pars = sc.objdict(
                    start_year=intro_year,
                    p_seek_care=ss.bernoulli(
                        p=0.0
                    ),  # Initialize at 0, will scale up over 5 years
                    scaleup_duration=5,  # 5-year linear scale-up
                    scaleup_start_year=intro_year,  # Start scale-up at intro year
                    scaleup_max_coverage=1.0,  # Maximum coverage after scale-up
                    tx_effectiveness={
                        "durable_cst1": 1.0,  # Keep default for CST1
                        "durable_cst3": efficacy,  # Variable efficacy for CST3
                    },
                    duration_threshold=ss.months(duration_threshold),
                    baseline_dur_durable_cst_change=ss.lognorm_ex(
                        mean=duration, std=duration_std, unit="months", strict=False
                    ),
                    rr_durable_cst1=stability,
                )

                # Set LBP responder rates if custom CST4 rate provided
                if lbp_responder_cst4 is not None:
                    lbp_prenatal_pars.responders = {
                        "cst1": 1.0,
                        "cst3": 1.0,
                        "cst4": lbp_responder_cst4,
                    }

                lbp_prenatal_no_bv = lbp_treatment(
                    pars=lbp_prenatal_pars,
                    eligibility=lbp_prenatal_non_bv_eligibility,
                    name="lbp_prenatal_no_bv",
                )

                sim_args["interventions"].append(lbp_prenatal_no_bv)

            # ================================================================
            # Create simulation
            # ================================================================
            sim = ss.Sim(**sim_args)
            sim.pars.rand_seed = seed
            label_suffix = " +Routine Prenatal" if not bv_required else ""
            sim.label = f"Eff={int(efficacy*100)}%, Mean Dur={duration}m{label_suffix}"
            sim.meta = sc.objdict(
                efficacy=efficacy,
                duration=duration,
                stability=stability,
                intro_year=intro_year,
                bv_required=bv_required,
                seed=seed,
            )
            sims.append(sim)

    return sims


# ============================================================================
# RESULT EXTRACTION FUNCTIONS
# ============================================================================


def _extract_single_full_result(sim):
    """Extract results from a single simulation (for parallel processing)."""
    simres = sim.to_df(resample="year", use_years=True, sep="_")
    year_idx = sc.findfirst(simres.timevec, sim.meta.intro_year)

    # Extract LBP treatments once
    lbp_treatments = simres.lbp_new_treated if "lbp" in sim.interventions else None

    result_dict = {
        "label": sim.label,
        "seed": sim.meta.seed,
        "metadata": {
            "efficacy": sim.meta.efficacy,
            "duration": sim.meta.duration,
            "stability": sim.meta.stability,
            "intro_year": sim.meta.intro_year,
            "seed": sim.meta.seed,
        },
        "year_idx_intervention": year_idx,
        "years": simres.timevec,
        "yearvec": simres.timevec,
        "timevec": simres.timevec,
        "cst1_prevalence": simres.bv_cst1_prevalence,
        "cst3_prevalence": simres.bv_cst3_prevalence,
        "cst4_prevalence": simres.bv_cst4_prevalence,
        "new_symptomatic": simres.bv_new_symptomatic_bv,
        # Overall HIV infections
        "new_hiv_infections": simres.hiv_new_infections,
        "new_hiv_infections_0_15": simres.hiv_new_infections_0_15,
        "new_hiv_infections_15_20": simres.hiv_new_infections_15_20,
        "new_hiv_infections_20_25": simres.hiv_new_infections_20_25,
        "new_hiv_infections_25_30": simres.hiv_new_infections_25_30,
        "new_hiv_infections_30_35": simres.hiv_new_infections_30_35,
        "new_hiv_infections_35_50": simres.hiv_new_infections_35_50,
        "new_hiv_infections_50_65": simres.hiv_new_infections_50_65,
        "new_hiv_infections_65_100": simres.hiv_new_infections_65_100,
        # Female HIV infections
        "new_hiv_infections_f": simres.hiv_new_infections_f,
        "new_hiv_infections_f_0_15": simres.hiv_new_infections_f_0_15,
        "new_hiv_infections_f_15_20": simres.hiv_new_infections_f_15_20,
        "new_hiv_infections_f_20_25": simres.hiv_new_infections_f_20_25,
        "new_hiv_infections_f_25_30": simres.hiv_new_infections_f_25_30,
        "new_hiv_infections_f_30_35": simres.hiv_new_infections_f_30_35,
        "new_hiv_infections_f_35_50": simres.hiv_new_infections_f_35_50,
        "new_hiv_infections_f_50_65": simres.hiv_new_infections_f_50_65,
        "new_hiv_infections_f_65_100": simres.hiv_new_infections_f_65_100,
        # Male HIV infections
        "new_hiv_infections_m": simres.hiv_new_infections_m,
        "new_hiv_infections_m_0_15": simres.hiv_new_infections_m_0_15,
        "new_hiv_infections_m_15_20": simres.hiv_new_infections_m_15_20,
        "new_hiv_infections_m_20_25": simres.hiv_new_infections_m_20_25,
        "new_hiv_infections_m_25_30": simres.hiv_new_infections_m_25_30,
        "new_hiv_infections_m_30_35": simres.hiv_new_infections_m_30_35,
        "new_hiv_infections_m_35_50": simres.hiv_new_infections_m_35_50,
        "new_hiv_infections_m_50_65": simres.hiv_new_infections_m_50_65,
        "new_hiv_infections_m_65_100": simres.hiv_new_infections_m_65_100,
        "new_ptbs": simres.pregnancy_ptbs,
        "new_deliveries": simres.pregnancy_deliveries,
        "mtz_treatments": simres.mtz_new_treated,
        "mtz_coverage": simres.mtz_tx_coverage,
        "lbp_treatments": lbp_treatments,
    }

    # Add improved MTZ treatments if intervention exists
    if "mtz_improved" in sim.interventions:
        result_dict["mtz_improved_treatments"] = simres.mtz_improved_new_treated
    else:
        result_dict["mtz_improved_treatments"] = None

    return result_dict


def _extract_single_sensitivity_result(sim):
    """Extract sensitivity results from a single simulation (for parallel processing)."""
    simres = sim.to_df(resample="year", use_years=True, sep="_")
    year_idx = sc.findfirst(simres.timevec, sim.meta.intro_year)

    # Check columns once and extract data
    simres_cols = simres.columns
    if "lbp_new_treated" in simres_cols:
        lbp_treatments = simres.lbp_new_treated
    else:
        lbp_treatments = np.zeros(len(simres.timevec))

    if "lbp_prenatal_no_bv_new_treated" in simres_cols:
        lbp_prenatal_no_bv_treatments = simres.lbp_prenatal_no_bv_new_treated
    else:
        lbp_prenatal_no_bv_treatments = np.zeros(len(simres.timevec))

    result_dict = {
        "label": sim.label,
        "metadata": {
            "efficacy": sim.meta.efficacy,
            "duration": sim.meta.duration,
            "stability": sim.meta.stability,
            "intro_year": sim.meta.intro_year,
            "seed": sim.meta.seed,
        },
        "year_idx_intervention": year_idx,
        "yearvec": simres.timevec,
        "new_hiv_infections": simres.hiv_new_infections,
        "new_ptbs": simres.pregnancy_ptbs,
        "mtz_treatments": simres.mtz_new_treated,
        "lbp_treatments": lbp_treatments,
        "lbp_prenatal_no_bv_treatments": lbp_prenatal_no_bv_treatments,
    }

    # Add improved MTZ treatments if intervention exists
    if "mtz_improved_new_treated" in simres_cols:
        result_dict["mtz_improved_treatments"] = simres.mtz_improved_new_treated
    else:
        result_dict["mtz_improved_treatments"] = np.zeros(len(simres.timevec))

    return result_dict


def extract_full_results(sims, use_parallel=True):
    """Extract full results from main analysis simulations.

    Args:
        sims: List of simulations to extract from
        use_parallel: If True, use parallel processing (default). Set to False for debugging.
    """
    print(f"  Extracting results from {len(sims)} simulations...", end=" ", flush=True)
    start_time = time.time()

    if use_parallel:
        # Use multiprocessing to parallelize extraction
        with multiprocessing.Pool(processes=BATCH_SIZE) as pool:
            extracted_results = pool.map(_extract_single_full_result, sims)
    else:
        # Sequential extraction with progress tracking (for debugging)
        extracted_results = []
        for i, sim in enumerate(sims):
            if (i + 1) % 50 == 0:
                elapsed = time.time() - start_time
                rate = (i + 1) / elapsed
                remaining = (len(sims) - i - 1) / rate
                print(
                    f"\n  Progress: {i+1}/{len(sims)} ({elapsed:.1f}s elapsed, ~{remaining:.1f}s remaining)...",
                    end=" ",
                    flush=True,
                )
            extracted_results.append(_extract_single_full_result(sim))

    elapsed = time.time() - start_time
    print(
        f"\n  Extraction complete in {elapsed:.1f}s ({elapsed/len(sims):.2f}s per sim)"
    )
    return extracted_results


def extract_sensitivity_results(sims, use_parallel=True):
    """Extract results from sensitivity analysis simulations including treatment counts.

    Args:
        sims: List of simulations to extract from
        use_parallel: If True, use parallel processing (default). Set to False for debugging.
    """
    print(f"  Extracting results from {len(sims)} simulations...", end=" ", flush=True)
    start_time = time.time()

    if use_parallel:
        # Use multiprocessing to parallelize extraction
        with multiprocessing.Pool(processes=BATCH_SIZE) as pool:
            extracted_results = pool.map(_extract_single_sensitivity_result, sims)
    else:
        # Sequential extraction with progress tracking (for debugging)
        extracted_results = []
        for i, sim in enumerate(sims):
            if (i + 1) % 50 == 0:
                elapsed = time.time() - start_time
                rate = (i + 1) / elapsed
                remaining = (len(sims) - i - 1) / rate
                print(
                    f"\n  Progress: {i+1}/{len(sims)} ({elapsed:.1f}s elapsed, ~{remaining:.1f}s remaining)...",
                    end=" ",
                    flush=True,
                )
            extracted_results.append(_extract_single_sensitivity_result(sim))

    elapsed = time.time() - start_time
    print(
        f"\n  Extraction complete in {elapsed:.1f}s ({elapsed/len(sims):.2f}s per sim)"
    )
    return extracted_results


# Note: extract_intro_year_results and extract_prenatal_lbp_results removed
# All sensitivity analyses now use extract_sensitivity_results() for consistency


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
                    "intro_year": scenario_params.intro_year,
                }
            )
    return scenario_list


def create_sensitivity_scenario(efficacy=0.8, duration=12, **param_overrides):
    """Create a single sensitivity scenario with parameter overrides.

    Args:
        efficacy: LBP efficacy (default 0.8)
        duration: LBP duration in months (default 12)
        **param_overrides: Any parameter to override (e.g., stability=1.0, intro_year=2040)

    Returns:
        dict: Scenario dictionary with specified parameters
    """
    scenario = {
        "efficacy": efficacy,
        "duration": duration,
        "duration_std": scenario_params.duration_std,
        "duration_threshold": scenario_params.duration_threshold,
        "stability": scenario_params.stability,
        "intro_year": scenario_params.intro_year,
    }
    scenario.update(param_overrides)
    return scenario


def create_stability_scenarios():
    """Create stability sensitivity scenarios (80% efficacy, 12-month duration)."""
    return [
        create_sensitivity_scenario(stability=sensitivity_params.stability_sensitivity)
    ]


def create_intro_year_scenarios():
    """Create introduction year sensitivity scenarios (80% efficacy, 12-month duration)."""
    return [
        create_sensitivity_scenario(intro_year=2035),
        create_sensitivity_scenario(intro_year=2040),
    ]


def create_prenatal_lbp_scenarios():
    """Create prenatal LBP sensitivity scenarios (80% efficacy, 12-month duration, bv_required=False)."""
    return [create_sensitivity_scenario()]


def create_improved_mtz_scenarios():
    """Create improved MTZ sensitivity scenarios (80% efficacy, 12-month duration, improved MTZ response)."""
    return [create_sensitivity_scenario()]


def create_cst4_responder_scenarios():
    """Create CST4 responder sensitivity scenarios (80% efficacy, 12-month duration, varying CST4 responder rates)."""
    # Test CST4 responder rates of 0.25, 0.5, and 1.0 (default is 0.0)
    return [
        create_sensitivity_scenario(),  # One scenario for each CST4 rate
        create_sensitivity_scenario(),
        create_sensitivity_scenario(),
    ]


def create_non_bv_vds_scenarios():
    """Create non-BV VDS sensitivity scenarios (80% efficacy, 12-month duration, varying VDS prevalence)."""
    # Test VDS prevalence of 10%, 20%, 30% (default is 20%)
    return [create_sensitivity_scenario()]


# ============================================================================
# MAIN EXECUTION FUNCTIONS
# ============================================================================


def run_main_analysis(force=False):
    """Run main LBP valuation analysis."""
    if not force and os.path.exists(RESULTS_FILE):
        print(f"Main analysis results already exist at {RESULTS_FILE}")
        print("Use --force to rerun.")
        return

    print("\n" + "=" * 80)
    print("RUNNING MAIN ANALYSIS")
    print("=" * 80)

    scenario_list = create_main_scenarios()
    print(
        f"\nCreating {len(scenario_list)} scenarios × {N_SEEDS} seeds = {len(scenario_list)*N_SEEDS + N_SEEDS} simulations"
    )

    sims = create_lbp_valuation_sims(
        calib_pars, scenario_list, n_agents=100e3, seed_list=SEED_LIST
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

    extracted_results = extract_full_results(sims, use_parallel=False)

    sc.saveobj(RESULTS_FILE, extracted_results)
    print(f"Results saved to {RESULTS_FILE}")
    print("=" * 80 + "\n")


def run_sensitivity_analysis(
    name,
    results_file,
    scenario_fn,
    bv_required=True,
    responder_mode="dynamic",
    improved_mtz_responder_cst3=None,
    use_parallel_extraction=True,
    force=False,
):
    """Generic function to run sensitivity analysis.

    Args:
        name: Name of the sensitivity analysis (for display)
        results_file: Path to save results
        scenario_fn: Function that creates scenarios
        bv_required: Whether BV is required for LBP (default True)
        responder_mode: 'static' or 'dynamic' (default: 'dynamic')
        improved_mtz_responder_cst3: If provided, improved MTZ responder rate for durable_cst3
        use_parallel_extraction: If True, use parallel extraction (default). Set False if sims contain unpicklable objects.
        force: Force rerun even if results exist
    """
    if not force and os.path.exists(results_file):
        print(f"{name} results already exist at {results_file}")
        print("Use --force to rerun.")
        return

    print("\n" + "=" * 80)
    print(f"RUNNING {name.upper()} SENSITIVITY ANALYSIS")
    print("=" * 80)

    scenarios = scenario_fn()
    # Include baseline (No LBP) simulations for all except intro_year
    include_baseline = name.lower() != "introduction year"
    n_baseline = N_SEEDS if include_baseline else 0
    print(
        f"\nCreating {len(scenarios)} scenarios × {N_SEEDS} seeds = {len(scenarios)*N_SEEDS + n_baseline} simulations"
    )

    sims = create_lbp_valuation_sims(
        calib_pars,
        scenarios,
        n_agents=100e3,
        bv_required=bv_required,
        responder_mode=responder_mode,
        improved_mtz_responder_cst3=improved_mtz_responder_cst3,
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

    extracted_results = extract_sensitivity_results(
        sims, use_parallel=use_parallel_extraction
    )

    sc.saveobj(results_file, extracted_results)
    print(f"Results saved to {results_file}")
    print("=" * 80 + "\n")


def run_stability_sensitivity(force=False):
    """Run stability sensitivity analysis."""
    run_sensitivity_analysis(
        "Stability",
        STABILITY_RESULTS_FILE,
        create_stability_scenarios,
        use_parallel_extraction=False,
        force=force,
    )


def run_intro_year_sensitivity(force=False):
    """Run introduction year sensitivity analysis."""
    run_sensitivity_analysis(
        "Introduction Year",
        INTRO_YEAR_RESULTS_FILE,
        create_intro_year_scenarios,
        use_parallel_extraction=False,
        force=force,
    )


def run_prenatal_lbp_sensitivity(force=False):
    """Run prenatal LBP sensitivity analysis."""
    run_sensitivity_analysis(
        "Prenatal LBP",
        PRENATAL_LBP_RESULTS_FILE,
        create_prenatal_lbp_scenarios,
        bv_required=False,
        use_parallel_extraction=False,
        force=force,
    )


def run_improved_mtz_sensitivity(force=False):
    """Run improved MTZ sensitivity analysis (92% durable_cst3 responder rate vs baseline 82%)."""
    run_sensitivity_analysis(
        "Improved MTZ",
        IMPROVED_MTZ_RESULTS_FILE,
        create_improved_mtz_scenarios,
        improved_mtz_responder_cst3=sensitivity_params.improved_mtz_responder_cst3,
        use_parallel_extraction=False,  # Disable parallel extraction due to unpicklable lambda functions
        force=force,
    )


def _convert_full_result_to_sensitivity(full_result):
    """Convert a full result dict to sensitivity result format.

    This extracts only the minimal fields needed for sensitivity analysis.
    """
    n_years = len(full_result["yearvec"])

    # Handle LBP treatments (might be None for baseline)
    lbp_treatments = full_result.get("lbp_treatments")
    if lbp_treatments is None:
        lbp_treatments = np.zeros(n_years)

    # Handle prenatal LBP treatments
    lbp_prenatal_no_bv_treatments = full_result.get("lbp_prenatal_no_bv_treatments")
    if lbp_prenatal_no_bv_treatments is None:
        lbp_prenatal_no_bv_treatments = np.zeros(n_years)

    # Handle improved MTZ treatments
    mtz_improved_treatments = full_result.get("mtz_improved_treatments")
    if mtz_improved_treatments is None:
        mtz_improved_treatments = np.zeros(n_years)

    return {
        "label": full_result["label"],
        "metadata": {
            "efficacy": full_result["metadata"]["efficacy"],
            "duration": full_result["metadata"]["duration"],
            "stability": full_result["metadata"]["stability"],
            "intro_year": full_result["metadata"]["intro_year"],
            "seed": full_result["metadata"]["seed"],
        },
        "year_idx_intervention": full_result["year_idx_intervention"],
        "yearvec": full_result["yearvec"],
        "new_hiv_infections": full_result["new_hiv_infections"],
        "new_ptbs": full_result["new_ptbs"],
        "mtz_treatments": full_result["mtz_treatments"],
        "lbp_treatments": lbp_treatments,
        "lbp_prenatal_no_bv_treatments": lbp_prenatal_no_bv_treatments,
        "mtz_improved_treatments": mtz_improved_treatments,
    }


def run_cst4_responder_sensitivity(force=False):
    """Run CST4 responder sensitivity analysis (varying CST4 responder rates: 0.25, 0.5, 1.0).

    Note: This analysis reuses the baseline from the main analysis to ensure consistency.
    """
    if not force and os.path.exists(CST4_RESPONDER_RESULTS_FILE):
        print(f"CST4 responder results already exist at {CST4_RESPONDER_RESULTS_FILE}")
        print("Use --force to rerun.")
        return

    print("\n" + "=" * 80)
    print("RUNNING CST4 RESPONDER SENSITIVITY ANALYSIS")
    print("=" * 80)

    # Check if main analysis results exist (we need the baseline)
    if not os.path.exists(RESULTS_FILE):
        print(f"\nERROR: Main analysis results not found at {RESULTS_FILE}")
        print(
            "Please run the main analysis first: python run_lbp_valuation_population.py --run-main"
        )
        return

    # Load baseline and 80% efficacy, 12m scenario from main analysis
    print(f"\nLoading baseline from main analysis: {RESULTS_FILE}")
    main_results = sc.loadobj(RESULTS_FILE)

    # Extract baseline (No LBP) and the 80% efficacy, 12m scenario
    baseline_results_full = [r for r in main_results if r["metadata"]["efficacy"] == 0]
    lbp_80_12_results_full = [
        r
        for r in main_results
        if r["metadata"]["efficacy"] == 0.8 and r["metadata"]["duration"] == 12
    ]

    print(f"Found {len(baseline_results_full)} baseline simulations (No LBP)")
    print(
        f"Found {len(lbp_80_12_results_full)} LBP simulations (80% efficacy, 12m duration)"
    )

    if len(baseline_results_full) != N_SEEDS:
        print(
            f"WARNING: Expected {N_SEEDS} baseline simulations, found {len(baseline_results_full)}"
        )
    if len(lbp_80_12_results_full) != N_SEEDS:
        print(
            f"WARNING: Expected {N_SEEDS} LBP simulations, found {len(lbp_80_12_results_full)}"
        )

    # Convert full results to sensitivity format
    print("Converting full results to sensitivity format...")
    baseline_results = [
        _convert_full_result_to_sensitivity(r) for r in baseline_results_full
    ]
    lbp_80_12_results = [
        _convert_full_result_to_sensitivity(r) for r in lbp_80_12_results_full
    ]

    # CST4 responder rates to test
    cst4_rates = [0.25, 0.5, 1.0]

    print(f"\nTesting CST4 responder rates: {cst4_rates}")
    print(
        f"Creating {len(cst4_rates)} scenarios × {N_SEEDS} seeds = {len(cst4_rates)*N_SEEDS} NEW simulations"
    )
    print(
        f"Plus reusing {len(baseline_results) + len(lbp_80_12_results)} simulations from main analysis"
    )

    # Create sims only for CST4 rates > 0 (25%, 50%, 100%)
    new_sims = sc.autolist()
    for cst4_rate in cst4_rates:
        scenarios = [create_sensitivity_scenario()]
        sims = create_lbp_valuation_sims(
            calib_pars,
            scenarios,
            n_agents=100e3,
            lbp_responder_cst4=cst4_rate,
            seed_list=SEED_LIST,
        )
        # Update sim labels to indicate CST4 rate
        for sim in sims:
            if sim.label != "No LBP":
                sim.label = f"{sim.label}, CST4 Resp={int(cst4_rate*100)}%"
            sim.meta.cst4_responder_rate = cst4_rate
        new_sims.extend(sims)

    print(f"\nCreated {len(new_sims)} new simulations for CST4 rates > 0")
    print(f"Running new simulations in parallel...")

    # Run in batches
    total_batches = (len(new_sims) - 1) // BATCH_SIZE + 1
    total_start_time = time.time()

    for i in range(0, len(new_sims), BATCH_SIZE):
        batch = new_sims[i : i + BATCH_SIZE]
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
        f"Parallel execution complete in {total_elapsed:.1f}s ({total_elapsed/60:.1f} minutes)."
    )

    # Extract results from new simulations
    print("Extracting results from new simulations...")
    new_extracted_results = extract_sensitivity_results(new_sims, use_parallel=False)

    # Combine with baseline and 0% CST4 results from main analysis
    print("Combining with baseline and 0% CST4 results from main analysis...")
    all_extracted_results = baseline_results + lbp_80_12_results + new_extracted_results

    # Save combined results
    print(f"Saving combined results to {CST4_RESPONDER_RESULTS_FILE}...")
    sc.saveobj(CST4_RESPONDER_RESULTS_FILE, all_extracted_results)

    print(f"CST4 responder sensitivity analysis complete!")
    print(f"Results saved to: {CST4_RESPONDER_RESULTS_FILE}")


def run_non_bv_vds_sensitivity(force=False):
    """Run non-BV VDS sensitivity analysis (varying VDS prevalence: 10%, 20%, 30%).

    Note: This analysis reuses the baseline from the main analysis to ensure consistency.
    The 20% VDS prevalence scenario is also reused from the main analysis.
    """
    if not force and os.path.exists(NON_BV_VDS_RESULTS_FILE):
        print(f"Non-BV VDS results already exist at {NON_BV_VDS_RESULTS_FILE}")
        print("Use --force to rerun.")
        return

    print("\n" + "=" * 80)
    print("RUNNING NON-BV VDS SENSITIVITY ANALYSIS")
    print("=" * 80)

    # Check if main analysis results exist (we need the baseline and 20% VDS)
    if not os.path.exists(RESULTS_FILE):
        print(f"\nERROR: Main analysis results not found at {RESULTS_FILE}")
        print(
            "Please run the main analysis first: python run_lbp_valuation_population.py --run-main"
        )
        return

    # Load baseline and 80% efficacy, 12m scenario from main analysis
    print(f"\nLoading baseline and 20% VDS from main analysis: {RESULTS_FILE}")
    main_results = sc.loadobj(RESULTS_FILE)

    # Extract baseline (No LBP) and the 80% efficacy, 12m scenario (which has 20% VDS)
    baseline_results_full = [r for r in main_results if r["metadata"]["efficacy"] == 0]
    lbp_80_12_results_full = [
        r
        for r in main_results
        if r["metadata"]["efficacy"] == 0.8 and r["metadata"]["duration"] == 12
    ]

    print(f"Found {len(baseline_results_full)} baseline simulations (No LBP)")
    print(
        f"Found {len(lbp_80_12_results_full)} LBP simulations (80% efficacy, 12m duration, 20% VDS)"
    )

    if len(baseline_results_full) != N_SEEDS:
        print(
            f"WARNING: Expected {N_SEEDS} baseline simulations, found {len(baseline_results_full)}"
        )
    if len(lbp_80_12_results_full) != N_SEEDS:
        print(
            f"WARNING: Expected {N_SEEDS} LBP simulations, found {len(lbp_80_12_results_full)}"
        )

    # Convert full results to sensitivity format
    print("Converting full results to sensitivity format...")
    baseline_results = [
        _convert_full_result_to_sensitivity(r) for r in baseline_results_full
    ]
    lbp_20pct_vds_results = [
        _convert_full_result_to_sensitivity(r) for r in lbp_80_12_results_full
    ]

    # VDS prevalence rates to test (10% and 30% - we already have 20% from main)
    vds_rates = [0.10, 0.30]

    print(f"\nTesting VDS prevalence rates: {vds_rates}")
    print(
        f"Creating {len(vds_rates)} scenarios × {N_SEEDS} seeds = {len(vds_rates)*N_SEEDS} NEW simulations"
    )
    print(
        f"Plus reusing {len(baseline_results) + len(lbp_20pct_vds_results)} simulations from main analysis"
    )

    # Create sims for 10% and 30% VDS
    new_sims = sc.autolist()
    for vds_rate in vds_rates:
        scenarios = [create_sensitivity_scenario()]
        sims = create_lbp_valuation_sims(
            calib_pars,
            scenarios,
            n_agents=100e3,
            p_non_bv_vds=vds_rate,
            seed_list=SEED_LIST,
        )
        # Update sim labels to indicate VDS rate
        for sim in sims:
            if sim.label != "No LBP":
                sim.label = f"{sim.label}, VDS={int(vds_rate*100)}%"
            sim.meta.p_non_bv_vds = vds_rate
        new_sims.extend(sims)

    print(f"\nCreated {len(new_sims)} new simulations for VDS rates 10% and 30%")
    print(f"Running new simulations in parallel...")

    # Run in batches
    total_batches = (len(new_sims) - 1) // BATCH_SIZE + 1
    total_start_time = time.time()

    for i in range(0, len(new_sims), BATCH_SIZE):
        batch = new_sims[i : i + BATCH_SIZE]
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
        f"Parallel execution complete in {total_elapsed:.1f}s ({total_elapsed/60:.1f} minutes)."
    )

    # Extract results from new simulations
    print("Extracting results from new simulations...")
    new_extracted_results = extract_sensitivity_results(new_sims, use_parallel=False)

    # Combine with baseline and 20% VDS results from main analysis
    print("Combining with baseline and 20% VDS results from main analysis...")
    all_extracted_results = (
        baseline_results + lbp_20pct_vds_results + new_extracted_results
    )

    # Save combined results
    print(f"Saving combined results to {NON_BV_VDS_RESULTS_FILE}...")
    sc.saveobj(NON_BV_VDS_RESULTS_FILE, all_extracted_results)

    print(f"Non-BV VDS sensitivity analysis complete!")
    print(f"Results saved to: {NON_BV_VDS_RESULTS_FILE}")


# ============================================================================
# COMMAND LINE INTERFACE
# ============================================================================


def main():
    """Main entry point for command line execution."""
    global BATCH_SIZE

    parser = argparse.ArgumentParser(
        description="Run LBP valuation population simulations and save results.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Run all analyses
  python run_lbp_valuation_population.py --run-all

  # Run specific analyses
  python run_lbp_valuation_population.py --run-main --run-stability

  # Force rerun even if results exist
  python run_lbp_valuation_population.py --run-all --force

  # Override batch size for VM with many cores
  python run_lbp_valuation_population.py --run-all --batch-size 60
        """,
    )

    parser.add_argument(
        "--run-all",
        action="store_true",
        help="Run all analyses (main + all sensitivities)",
    )
    parser.add_argument(
        "--run-main", action="store_true", help="Run main LBP valuation analysis"
    )
    parser.add_argument(
        "--run-stability",
        action="store_true",
        help="Run stability sensitivity analysis",
    )
    parser.add_argument(
        "--run-intro-year",
        action="store_true",
        help="Run introduction year sensitivity analysis",
    )
    parser.add_argument(
        "--run-prenatal-lbp",
        action="store_true",
        help="Run prenatal LBP sensitivity analysis",
    )
    parser.add_argument(
        "--run-improved-mtz",
        action="store_true",
        help="Run improved MTZ sensitivity analysis",
    )
    parser.add_argument(
        "--run-cst4-responder",
        action="store_true",
        help="Run CST4 responder sensitivity analysis",
    )
    parser.add_argument(
        "--run-non-bv-vds",
        action="store_true",
        help="Run non-BV VDS sensitivity analysis",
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

    # If no specific analysis is selected, show help
    if not (
        args.run_all
        or args.run_main
        or args.run_stability
        or args.run_intro_year
        or args.run_prenatal_lbp
        or args.run_improved_mtz
        or args.run_cst4_responder
        or args.run_non_bv_vds
    ):
        parser.print_help()
        return

    # Create results directory if it doesn't exist
    os.makedirs("results", exist_ok=True)

    print("\n" + "=" * 80)
    print("LBP VALUATION POPULATION SIMULATIONS")
    print("=" * 80)
    print(f"Number of seeds per scenario: {N_SEEDS}")
    print(f"Results will be saved to: results/")
    print("=" * 80)

    # Run requested analyses
    if args.run_all or args.run_main:
        run_main_analysis(force=args.force)

    if args.run_all or args.run_stability:
        run_stability_sensitivity(force=args.force)

    if args.run_all or args.run_intro_year:
        run_intro_year_sensitivity(force=args.force)

    if args.run_all or args.run_prenatal_lbp:
        run_prenatal_lbp_sensitivity(force=args.force)

    if args.run_all or args.run_improved_mtz:
        run_improved_mtz_sensitivity(force=args.force)

    if args.run_all or args.run_cst4_responder:
        run_cst4_responder_sensitivity(force=args.force)

    if args.run_all or args.run_non_bv_vds:
        run_non_bv_vds_sensitivity(force=args.force)

    print("\n" + "=" * 80)
    print("ALL REQUESTED ANALYSES COMPLETE")
    print("=" * 80)
    print(f"\nAll results saved to: {OUTPUT_DIR.absolute()}")
    print("\nResults can be loaded by lbp_valuation_population.qmd")
    print(
        f"Update the RESULTS_FILE paths in the .qmd file to point to: {OUTPUT_DIR.name}/"
    )
    print("\n")


if __name__ == "__main__":
    main()
