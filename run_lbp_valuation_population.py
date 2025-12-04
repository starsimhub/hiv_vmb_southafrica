"""
Run LBP valuation population simulations and save results.

This script runs all main and sensitivity analyses from lbp_valuation_population.qmd
and saves the results to .obj files that can be loaded by the Quarto document.

The script automatically detects CPU count and sets batch size:
- 60 for machines with 60+ cores (VM)
- CPU_COUNT // 2 for smaller machines (minimum 10)
- Can be overridden with --batch-size flag

Usage:
    python run_lbp_valuation_population.py [--run-all] [--run-main] [--run-threshold]
                                            [--run-stability] [--run-intro-year] [--run-prenatal-lbp]
                                            [--run-responder-mode] [--batch-size N] [--force]

Examples:
    python run_lbp_valuation_population.py --run-all
    python run_lbp_valuation_population.py --run-main --run-threshold
    python run_lbp_valuation_population.py --run-all --batch-size 60
    python run_lbp_valuation_population.py --run-main --force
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
N_SEEDS = 50  # Number of random seeds for uncertainty quantification
SEED_LIST = list(range(N_SEEDS))  # Seeds 0-49 for full analysis

# Define the parameter space for LBP valuation scenarios
scenario_params = sc.objdict()
scenario_params.efficacy_levels = [0.5, 0.65, 0.8]
scenario_params.duration_levels = [6, 12, 18]
scenario_params.duration_std = 4
scenario_params.duration_threshold = 12
scenario_params.stability = 0.1
scenario_params.intro_year = 2033

# Sensitivity analysis parameters
sensitivity_params = sc.objdict()
sensitivity_params.duration_threshold_sensitivity = 120  # months (vs baseline 12)
sensitivity_params.stability_sensitivity = 1.0  # (vs baseline 0.1)
sensitivity_params.responder_mode_sensitivity = "dynamic"  # (vs baseline "static")

# Results file paths
RESULTS_FILE = "results/lbp_population_valuation_results_uncertainty.obj"
THRESHOLD_RESULTS_FILE = "results/lbp_threshold_sensitivity_results_uncertainty.obj"
STABILITY_RESULTS_FILE = "results/lbp_stability_sensitivity_results_uncertainty.obj"
INTRO_YEAR_RESULTS_FILE = "results/lbp_intro_year_sensitivity_results_uncertainty.obj"
PRENATAL_LBP_RESULTS_FILE = (
    "results/lbp_prenatal_no_bv_sensitivity_results_uncertainty.obj"
)
RESPONDER_MODE_RESULTS_FILE = "results/lbp_responder_mode_sensitivity_results_uncertainty.obj"

# ============================================================================
# SIMULATION CREATION FUNCTIONS
# ============================================================================


def create_lbp_valuation_sims(
    calib_pars, scenario_list, n_agents=100e3, bv_required=True, responder_mode="static", seed_list=None
):
    """Create LBP valuation simulations with multiple random seeds.

    Args:
        calib_pars: Calibrated parameters
        scenario_list: List of scenario dictionaries
        n_agents: Number of agents to simulate
        bv_required: If True (default), LBP is only given after MTZ treatment for BV.
                     If False, LBP is also given to pregnant women with CST1/CST3 (no BV).
        responder_mode: 'static' (default) or 'dynamic' - controls how responder status is updated
        seed_list: List of random seeds to run (default: SEED_LIST global variable)
    """
    if seed_list is None:
        seed_list = SEED_LIST

    # Determine intro_year
    if len(scenario_list) > 0:
        intro_year = scenario_list[0]["intro_year"]
    else:
        intro_year = 2033

    # Define eligibility function for CST4 pregnant women at month 3 of pregnancy
    # This will be used by both baseline and LBP scenarios
    pregnant_cst4_women = lambda sim: ss.uids(
        np.intersect1d(
            (sim.demographics.pregnancy.ti_pregnant == sim.ti - 3).uids,
            sim.diseases.bv.cst4.uids,
        )
    )

    # Define eligibility function for pregnant women without BV (CST1 or CST3)
    # This is used when bv_required=False
    pregnant_not_cst4_women = lambda sim: ss.uids(
        np.intersect1d(
            (sim.demographics.pregnancy.ti_pregnant == sim.ti - 3).uids,
            np.union1d(sim.diseases.bv.cst1.uids, sim.diseases.bv.cst3.uids),
        )
    )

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
            stop=2050,
            **calib_pars_seed,
        )

        sim_args_baseline = sc.dcp(sim_args)
        mtz_prenatal_baseline = treat_BV(
            name="prenatal mtz",
            eligibility=pregnant_cst4_women,
            pars=sc.mergedicts(
                calib_pars_seed["mtz_pars"],
                sc.objdict(
                    start_year=intro_year,
                    p_seek_care=ss.bernoulli(p=0.72),
                    responder_mode=responder_mode
                ),  # Using ANC syphilis screened and treated as a proxy (from LS)
            ),
            **time_units,
        )
        sim_args_baseline["interventions"] += [mtz_prenatal_baseline]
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

    # Create LBP scenarios (one per scenario per seed)
    for scenario in scenario_list:
        efficacy = scenario["efficacy"]
        duration = scenario["duration"]
        duration_std = scenario["duration_std"]
        duration_threshold = scenario["duration_threshold"]
        stability = scenario["stability"]
        intro_year = scenario["intro_year"]

        for seed in seed_list:
            # Update calib_pars with the specified seed
            calib_pars_seed = sc.dcp(calib_pars)
            calib_pars_seed["seed"] = seed

            sim_args = make_sim_components(
                n_agents=n_agents,
                verbose=-1,
                start=1990,
                stop=2050,
                **calib_pars_seed,
            )

            # Use the same prenatal MTZ eligibility function for CST4 pregnant women
            mtz_prenatal = treat_BV(
                name="prenatal mtz",
                eligibility=pregnant_cst4_women,
                pars=sc.mergedicts(
                    calib_pars_seed["mtz_pars"],
                    sc.objdict(
                        start_year=intro_year,
                        p_seek_care=ss.bernoulli(p=0.72),
                        responder_mode=responder_mode
                    ),  # Using ANC syphilis screened and treated as a proxy (from LS)
                ),
                **time_units,
            )

            to_treat_pregnant = lambda sim: sim.interventions[
                "prenatal mtz"
            ].just_treated
            to_treat_general = lambda sim: sim.interventions["mtz"].just_treated

            # Combine two arrays: to_treat_pregnant and to_treat_general
            to_treat = lambda sim: ss.uids(
                np.concatenate([to_treat_pregnant(sim), to_treat_general(sim)])
            )

            # LBP for women who received MTZ treatment (standard pathway)
            lbp = lbp_treatment(
                pars=sc.objdict(
                    start_year=intro_year,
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
            sim_args_copy["interventions"] += [lbp_copy, mtz_prenatal]

            # If bv_required=False, add additional LBP intervention for pregnant women without BV
            if not bv_required:
                lbp_pregnant_no_bv = lbp_treatment(
                    pars=sc.objdict(
                        start_year=intro_year,
                        p_seek_care=ss.bernoulli(
                            p=0.72
                        ),  # Same coverage as prenatal screening
                    ),
                    eligibility=pregnant_not_cst4_women,
                    name="lbp_prenatal_no_bv",
                )

                lbp_pregnant_no_bv_copy = sc.dcp(lbp_pregnant_no_bv)
                lbp_pregnant_no_bv_copy.pars["tx_effectiveness"][
                    "durable_cst3"
                ] = efficacy
                lbp_pregnant_no_bv_copy.pars["duration_threshold"] = ss.months(
                    duration_threshold
                )
                lbp_pregnant_no_bv_copy.pars["baseline_dur_durable_cst_change"] = (
                    ss.lognorm_ex(
                        mean=duration, std=duration_std, unit="months", strict=False
                    )
                )
                lbp_pregnant_no_bv_copy.pars["rr_durable_cst1"] = stability

                sim_args_copy["interventions"] += [lbp_pregnant_no_bv_copy]

            sim = ss.Sim(**sim_args_copy)
            sim.pars.rand_seed = seed
            label_suffix = " +Prenatal" if not bv_required else ""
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


def extract_full_results(sims):
    """Extract full results from main analysis simulations."""
    extracted_results = []
    for sim in sims:
        simres = sim.to_df(
            resample="year", use_years=True, sep="_"
        )  # Export results aggregated annually for comparability with data
        year_idx = sc.findfirst(simres.timevec, sim.meta.intro_year)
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
            "mtz_treatments_pregnant": None,
            "lbp_treatments": None,
        }
        if "lbp" in sim.interventions:
            result_dict["mtz_treatments_pregnant"] = simres["prenatal mtz_new_treated"]
            result_dict["lbp_treatments"] = simres.lbp_new_treated

        extracted_results.append(result_dict)

    return extracted_results


def extract_sensitivity_results(sims):
    """Extract minimal results from sensitivity analysis simulations."""
    extracted_results = []
    for sim in sims:
        simres = sim.to_df(resample="year", use_years=True, sep="_")
        year_idx = sc.findfirst(simres.timevec, sim.meta.intro_year)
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
        }
        extracted_results.append(result_dict)

    return extracted_results


def extract_intro_year_results(sims):
    """Extract results from introduction year sensitivity simulations."""
    extracted_results = []
    for sim in sims:
        # Skip the baseline (No LBP) scenario
        if sim.meta.efficacy == 0:
            continue

        simres = sim.to_df(resample="year", use_years=True, sep="_")
        year_idx = sc.findfirst(simres.timevec, sim.meta.intro_year)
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
        }
        extracted_results.append(result_dict)

    return extracted_results


def extract_prenatal_lbp_results(sims):
    """Extract full results from prenatal LBP sensitivity simulations."""
    extracted_results = []
    for sim in sims:
        simres = sim.to_df(resample="year", use_years=True, sep="_")
        year_idx = sc.findfirst(simres.timevec, sim.meta.intro_year)
        # Handle optional columns that may not exist for baseline scenarios
        if "lbp_new_treated" in simres.columns:
            lbp_treatments = simres.lbp_new_treated
        else:
            lbp_treatments = np.zeros(len(simres.timevec))

        if "lbp_prenatal_no_bv_new_treated" in simres.columns:
            lbp_prenatal_no_bv_treatments = simres.lbp_prenatal_no_bv_new_treated
        else:
            lbp_prenatal_no_bv_treatments = np.zeros(len(simres.timevec))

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
            "mtz_treatments_pregnant": simres["prenatal mtz_new_treated"],
            "lbp_treatments": lbp_treatments,
            "lbp_prenatal_no_bv_treatments": lbp_prenatal_no_bv_treatments,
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
                    "intro_year": scenario_params.intro_year,
                }
            )
    return scenario_list


def create_threshold_scenarios():
    """Create threshold sensitivity scenarios."""
    threshold_scenarios = []
    for eff in scenario_params.efficacy_levels:
        for dur in scenario_params.duration_levels:
            threshold_scenarios.append(
                {
                    "efficacy": eff,
                    "duration": dur,
                    "duration_std": scenario_params.duration_std,
                    "duration_threshold": sensitivity_params.duration_threshold_sensitivity,
                    "stability": scenario_params.stability,  # Keep baseline stability
                    "intro_year": scenario_params.intro_year,
                }
            )
    return threshold_scenarios


def create_stability_scenarios():
    """Create stability sensitivity scenarios."""
    stability_scenarios = []
    for eff in [0.5, 0.8]:  # Use efficacy values that exist in baseline
        for dur in [6, 18]:  # scenario_params.duration_levels:
            stability_scenarios.append(
                {
                    "efficacy": eff,
                    "duration": dur,
                    "duration_std": scenario_params.duration_std,
                    "duration_threshold": scenario_params.duration_threshold,  # Keep baseline threshold
                    "stability": sensitivity_params.stability_sensitivity,
                    "intro_year": scenario_params.intro_year,
                }
            )
    return stability_scenarios


def create_intro_year_scenarios():
    """Create introduction year sensitivity scenarios (optimal LBP only)."""
    intro_year_scenarios = []
    for intro_year in [2033, 2040]:
        intro_year_scenarios.append(
            {
                "efficacy": 0.8,
                "duration": 18,
                "duration_std": scenario_params.duration_std,
                "duration_threshold": scenario_params.duration_threshold,
                "stability": scenario_params.stability,
                "intro_year": intro_year,
            }
        )
    return intro_year_scenarios


def create_prenatal_lbp_scenarios():
    """Create prenatal LBP sensitivity scenarios (bv_required=False)."""
    prenatal_lbp_scenarios = []
    for eff in [0.5, 0.8]:  # Only 50% and 80% efficacy
        prenatal_lbp_scenarios.append(
            {
                "efficacy": eff,
                "duration": 12,  # Only 12-month duration
                "duration_std": scenario_params.duration_std,
                "duration_threshold": scenario_params.duration_threshold,
                "stability": scenario_params.stability,
                "intro_year": scenario_params.intro_year,
            }
        )
    return prenatal_lbp_scenarios


def create_responder_mode_scenarios():
    """Create responder mode sensitivity scenarios (dynamic vs static)."""
    responder_mode_scenarios = []
    for eff in [0.5, 0.8]:  # Subset of efficacy values
        for dur in [6, 18]:  # Subset of durations
            responder_mode_scenarios.append(
                {
                    "efficacy": eff,
                    "duration": dur,
                    "duration_std": scenario_params.duration_std,
                    "duration_threshold": scenario_params.duration_threshold,
                    "stability": scenario_params.stability,
                    "intro_year": scenario_params.intro_year,
                }
            )
    return responder_mode_scenarios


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

    extracted_results = extract_full_results(sims)

    sc.saveobj(RESULTS_FILE, extracted_results)
    print(f"Results saved to {RESULTS_FILE}")
    print("=" * 80 + "\n")


def run_threshold_sensitivity(force=False):
    """Run threshold sensitivity analysis."""
    if not force and os.path.exists(THRESHOLD_RESULTS_FILE):
        print(
            f"Threshold sensitivity results already exist at {THRESHOLD_RESULTS_FILE}"
        )
        print("Use --force to rerun.")
        return

    print("\n" + "=" * 80)
    print("RUNNING THRESHOLD SENSITIVITY ANALYSIS")
    print("=" * 80)

    threshold_scenarios = create_threshold_scenarios()
    print(
        f"\nCreating {len(threshold_scenarios)} scenarios × {N_SEEDS} seeds = {len(threshold_scenarios)*N_SEEDS + N_SEEDS} simulations"
    )

    threshold_sims = create_lbp_valuation_sims(
        calib_pars, threshold_scenarios, n_agents=100e3, seed_list=SEED_LIST
    )

    print(f"Created {len(threshold_sims)} total simulations")
    print(f"Running all simulations in parallel...")

    # Run in batches to reduce memory pressure and avoid buffer conflicts
    total_batches = (len(threshold_sims) - 1) // BATCH_SIZE + 1
    total_start_time = time.time()

    for i in range(0, len(threshold_sims), BATCH_SIZE):
        batch = threshold_sims[i : i + BATCH_SIZE]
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

    threshold_extracted_results = extract_sensitivity_results(threshold_sims)

    sc.saveobj(THRESHOLD_RESULTS_FILE, threshold_extracted_results)
    print(f"Results saved to {THRESHOLD_RESULTS_FILE}")
    print("=" * 80 + "\n")


def run_stability_sensitivity(force=False):
    """Run stability sensitivity analysis."""
    if not force and os.path.exists(STABILITY_RESULTS_FILE):
        print(
            f"Stability sensitivity results already exist at {STABILITY_RESULTS_FILE}"
        )
        print("Use --force to rerun.")
        return

    print("\n" + "=" * 80)
    print("RUNNING STABILITY SENSITIVITY ANALYSIS")
    print("=" * 80)

    stability_scenarios = create_stability_scenarios()
    print(
        f"\nCreating {len(stability_scenarios)} scenarios × {N_SEEDS} seeds = {len(stability_scenarios)*N_SEEDS + N_SEEDS} simulations"
    )

    stability_sims = create_lbp_valuation_sims(
        calib_pars, stability_scenarios, n_agents=100e3, seed_list=SEED_LIST
    )

    print(f"Created {len(stability_sims)} total simulations")
    print(f"Running all simulations in parallel...")

    # Run in batches to reduce memory pressure and avoid buffer conflicts
    total_batches = (len(stability_sims) - 1) // BATCH_SIZE + 1
    total_start_time = time.time()

    for i in range(0, len(stability_sims), BATCH_SIZE):
        batch = stability_sims[i : i + BATCH_SIZE]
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

    stability_extracted_results = extract_sensitivity_results(stability_sims)

    sc.saveobj(STABILITY_RESULTS_FILE, stability_extracted_results)
    print(f"Results saved to {STABILITY_RESULTS_FILE}")
    print("=" * 80 + "\n")


def run_intro_year_sensitivity(force=False):
    """Run introduction year sensitivity analysis."""
    if not force and os.path.exists(INTRO_YEAR_RESULTS_FILE):
        print(
            f"Introduction year sensitivity results already exist at {INTRO_YEAR_RESULTS_FILE}"
        )
        print("Use --force to rerun.")
        return

    print("\n" + "=" * 80)
    print("RUNNING INTRODUCTION YEAR SENSITIVITY ANALYSIS")
    print("=" * 80)

    intro_year_scenarios = create_intro_year_scenarios()
    print(
        f"\nCreating {len(intro_year_scenarios)} scenarios × {N_SEEDS} seeds = {len(intro_year_scenarios)*N_SEEDS} simulations"
    )

    intro_year_sims = create_lbp_valuation_sims(
        calib_pars, intro_year_scenarios, n_agents=100e3, seed_list=SEED_LIST
    )

    print(f"Created {len(intro_year_sims)} total simulations")
    print(f"Running all simulations in parallel...")

    # Run in batches to reduce memory pressure and avoid buffer conflicts
    total_batches = (len(intro_year_sims) - 1) // BATCH_SIZE + 1
    total_start_time = time.time()

    for i in range(0, len(intro_year_sims), BATCH_SIZE):
        batch = intro_year_sims[i : i + BATCH_SIZE]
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

    intro_year_extracted_results = extract_intro_year_results(intro_year_sims)

    sc.saveobj(INTRO_YEAR_RESULTS_FILE, intro_year_extracted_results)
    print(f"Results saved to {INTRO_YEAR_RESULTS_FILE}")
    print("=" * 80 + "\n")


def run_prenatal_lbp_sensitivity(force=False):
    """Run prenatal LBP sensitivity analysis."""
    if not force and os.path.exists(PRENATAL_LBP_RESULTS_FILE):
        print(
            f"Prenatal LBP sensitivity results already exist at {PRENATAL_LBP_RESULTS_FILE}"
        )
        print("Use --force to rerun.")
        return

    print("\n" + "=" * 80)
    print("RUNNING PRENATAL LBP SENSITIVITY ANALYSIS")
    print("=" * 80)

    prenatal_lbp_scenarios = create_prenatal_lbp_scenarios()
    print(
        f"\nCreating {len(prenatal_lbp_scenarios)} scenarios × {N_SEEDS} seeds = {len(prenatal_lbp_scenarios)*N_SEEDS + N_SEEDS} simulations"
    )

    prenatal_lbp_sims = create_lbp_valuation_sims(
        calib_pars,
        prenatal_lbp_scenarios,
        n_agents=100e3,
        bv_required=False,
        seed_list=SEED_LIST,
    )

    print(f"Created {len(prenatal_lbp_sims)} total simulations")
    print(f"Running all simulations in parallel...")

    # Run in batches to reduce memory pressure and avoid buffer conflicts
    total_batches = (len(prenatal_lbp_sims) - 1) // BATCH_SIZE + 1
    total_start_time = time.time()

    for i in range(0, len(prenatal_lbp_sims), BATCH_SIZE):
        batch = prenatal_lbp_sims[i : i + BATCH_SIZE]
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

    prenatal_lbp_extracted_results = extract_prenatal_lbp_results(prenatal_lbp_sims)

    sc.saveobj(PRENATAL_LBP_RESULTS_FILE, prenatal_lbp_extracted_results)
    print(f"Results saved to {PRENATAL_LBP_RESULTS_FILE}")
    print("=" * 80 + "\n")


def run_responder_mode_sensitivity(force=False):
    """Run responder mode sensitivity analysis (dynamic only - baseline is static)."""
    if not force and os.path.exists(RESPONDER_MODE_RESULTS_FILE):
        print(
            f"Responder mode sensitivity results already exist at {RESPONDER_MODE_RESULTS_FILE}"
        )
        print("Use --force to rerun.")
        return

    print("\n" + "=" * 80)
    print("RUNNING RESPONDER MODE SENSITIVITY ANALYSIS")
    print("=" * 80)

    responder_mode_scenarios = create_responder_mode_scenarios()
    print(
        f"\nCreating {len(responder_mode_scenarios)} scenarios × {N_SEEDS} seeds = {len(responder_mode_scenarios)*N_SEEDS} simulations"
    )
    print("NOTE: This only runs dynamic mode; baseline (static mode) results are in main analysis")

    responder_mode_sims = create_lbp_valuation_sims(
        calib_pars,
        responder_mode_scenarios,
        n_agents=100e3,
        bv_required=True,
        responder_mode="dynamic",  # Run only dynamic mode
        seed_list=SEED_LIST,
    )

    print(f"Created {len(responder_mode_sims)} total simulations")
    print(f"Running all simulations in parallel...")

    # Run in batches to reduce memory pressure and avoid buffer conflicts
    total_batches = (len(responder_mode_sims) - 1) // BATCH_SIZE + 1
    total_start_time = time.time()

    for i in range(0, len(responder_mode_sims), BATCH_SIZE):
        batch = responder_mode_sims[i : i + BATCH_SIZE]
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

    responder_mode_extracted_results = extract_sensitivity_results(responder_mode_sims)

    sc.saveobj(RESPONDER_MODE_RESULTS_FILE, responder_mode_extracted_results)
    print(f"Results saved to {RESPONDER_MODE_RESULTS_FILE}")
    print("=" * 80 + "\n")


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
  python run_lbp_valuation_population.py --run-main --run-threshold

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
        "--run-threshold",
        action="store_true",
        help="Run threshold sensitivity analysis",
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
        "--run-responder-mode",
        action="store_true",
        help="Run responder mode sensitivity analysis",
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
        or args.run_threshold
        or args.run_stability
        or args.run_intro_year
        or args.run_prenatal_lbp
        or args.run_responder_mode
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

    if args.run_threshold:
        run_threshold_sensitivity(force=args.force)

    if args.run_all or args.run_stability:
        run_stability_sensitivity(force=args.force)

    if args.run_all or args.run_intro_year:
        run_intro_year_sensitivity(force=args.force)

    if args.run_all or args.run_prenatal_lbp:
        run_prenatal_lbp_sensitivity(force=args.force)

    if args.run_all or args.run_responder_mode:
        run_responder_mode_sensitivity(force=args.force)

    print("\n" + "=" * 80)
    print("ALL REQUESTED ANALYSES COMPLETE")
    print("=" * 80)
    print("\nResults have been saved and can be loaded by lbp_valuation_population.qmd")
    print("\n")


if __name__ == "__main__":
    main()
