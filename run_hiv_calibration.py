"""
Run calibration for the HIV South Africa model
"""

# Additions to handle numpy multithreading
import os

os.environ.update(
    OMP_NUM_THREADS="1",
    OPENBLAS_NUM_THREADS="1",
    NUMEXPR_NUM_THREADS="1",
    MKL_NUM_THREADS="1",
)

# %% Imports and settings
import starsim as ss
import sciris as sc
import stisim as sti
import pandas as pd
from model import make_sim
import pylab as pl
import numpy as np

# Run settings
debug = (
    False  # If True, this will do smaller runs that can be run locally for debugging
)
n_trials = [1500, 20][debug]  # How many trials to run for calibration
n_workers = [100, 1][debug]  # How many cores to use
study_name = "vmb_calib"
storage = f"sqlite:///{study_name}.db?timeout=120"  # raises busy timeout to avoid workers writing at the same time


def extract_nested(calib_pars, prefix, default_key, default_value):
    """
    For handling nest dictionary parameters in calibration.
    """
    nested = {}
    # Loop over a copy of the keys to avoid modifying while iterating
    for key in list(calib_pars.keys()):
        if key.startswith(prefix):
            subkey = key.replace(prefix, "")
            nested[subkey] = calib_pars.pop(key)["value"]
    if nested:
        # Ensure the default key is present (for example, 'cst1')
        nested.setdefault(default_key, default_value)
    return nested


def build_sim(sim, calib_pars, **kwargs):
    diseases = ss.ndict(sim.pars.diseases)
    nets = ss.ndict(sim.pars.networks)
    connectors = ss.ndict(sim.pars.connectors)
    interventions = ss.ndict(sim.pars.interventions)
    hiv = diseases.hiv
    nw = nets.structuredsexual
    mtz = None
    hiv_bv = None
    vmb = None

    if "bv" in diseases and "hiv_bv" in connectors:
        vmb = diseases.bv
        hiv_bv = connectors.hiv_bv
        mtz = interventions.treat_bv
        default_cst1 = vmb.pars.p_cst_change.get("cst1", 0.1)
        new_vmb_p_cst_change = extract_nested(
            calib_pars, "vmb_p_cst_change_", "cst1", default_cst1
        )
        if new_vmb_p_cst_change:
            calib_pars["vmb_p_cst_change"] = {"value": new_vmb_p_cst_change}

    # Apply the calibration parameters
    for k, pars in calib_pars.items():  # Loop over the calibration parameters
        if k == "rand_seed":
            sim.pars.rand_seed = v
            continue
        v = pars["value"]
        if "nw_" in k:  # Network parameters
            k = k.replace("nw_", "")  # As above
            if "pair_form" in k:
                nw.pars[k].set(v)
            else:
                nw.pars[k] = v
        elif k.startswith("vmb_"):
            if vmb is None:
                continue  # or raise if you want it to fail loudly
            k = k.replace("vmb_", "")
            if k == "beta_m2f":
                vmb.pars[k].set(v)
            elif k in vmb.pars:
                vmb.pars[k] = v
        elif "hiv_bv_" in k and hiv_bv is not None:  # Connector parameters
            k = k.replace("hiv_bv_", "")  # As above
            hiv_bv.pars[k] = v
        elif "hiv_" in k:  # HIV parameters
            k = k.replace("hiv_", "")  # Strip off indentifying part of parameter name
            if k in hiv.pars:
                # if k == "beta":
                #     hiv.pars["beta_m2f"].set(v)
                # elif k in hiv.pars:
                hiv.pars[k] = v
            hiv.pars[k] = v
        elif k == "mtz_responders_stablecst4":  # MTZ parameters
            mtz.pars["responders"]["stable_cst4"] = v
        else:
            raise NotImplementedError(f"Parameter {k} not recognized")

    # Calculate CST III and CST IV stable distributions
    if "vmb_stable_cst_distribution_cst1" in calib_pars:
        cst1 = calib_pars.pop("vmb_stable_cst_distribution_cst1")["value"]
        cst3 = 0.7 * (1 - cst1)
        cst4 = 1 - cst1 - cst3
        calib_pars["vmb_stable_cst_distribution"] = {"value": [cst1, cst3, cst4]}

    return sim


def run_calibration(
    n_trials=None,
    n_workers=None,
    do_save=True,
    bv_enabled=False,
    nw_pars=None,
    filename=None,
):
    # Define the calibration parameters
    if not bv_enabled:
        # HIV calibration parameters
        calib_pars = dict(
            hiv_beta=dict(low=0.01, high=0.1, guess=0.046),
            nw_prop_f0=dict(low=0.7, high=0.95, guess=0.87),
            nw_prop_f2=dict(low=0.01, high=0.1, guess=0.05),
            nw_prop_m0=dict(low=0.7, high=0.95, guess=0.88),
            nw_prop_m2=dict(low=0.01, high=0.1, guess=0.01),
            nw_f1_conc=dict(low=0.01, high=0.3, guess=0.12),
            nw_m1_conc=dict(low=0.01, high=0.3, guess=0.03),
            nw_f2_conc=dict(low=0.01, high=0.8, guess=0.2),
            nw_m2_conc=dict(low=0.2, high=0.9, guess=0.43),
            nw_p_pair_form=dict(low=0.1, high=0.9, guess=0.22),
        )
    else:
        calib_pars = dict(
            hiv_beta=dict(low=0.025, high=0.025, guess=0.025),  # hiv
            hiv_bv_rel_sus_hiv_bv=dict(
                low=1.5, high=1.5, guess=1.5
            ),  # vmb hiv connector
            hiv_bv_rel_trans_hiv_bv=dict(low=2.5, high=2.5, guess=2.5),
            vmb_beta_m2f=dict(low=0.004, high=0.004, guess=0.004),
            vmb_rel_beta_f2m=dict(low=1.6, high=1.6, guess=1.6),
            vmb_p_cst_change_cst3=dict(low=0.01, high=0.3, guess=0.05),
            vmb_p_cst_change_cst1=dict(low=0.075, high=0.075, guess=0.075),
            vmb_stable_cst_distribution_cst1=dict(low=0.3, high=0.3, guess=0.3),
            mtz_responders_stablecst4=dict(low=0.1, high=0.9, guess=0.5),
        )

    # Make the sim
    sim_kwargs = dict(
        start=1990,
        stop=2025,
        verbose=-1,
        bv_enabled=bv_enabled,
    )

    if nw_pars is not None:
        sim_kwargs["nw_pars"] = nw_pars

    sim = make_sim(**sim_kwargs)
    data = pd.read_csv("data/southafrica_calib_data.csv")

    if not bv_enabled:
        data = data.drop(
            columns=[
                "n_alive",
                "calibresults_cst1_prevalence_hiv_neg",
                "calibresults_cst3_prevalence_hiv_neg",
                "calibresults_cst4_prevalence_hiv_neg",
                "calibresults_cst4_incidence_hiv_pos",
                "calibresults_cst4_incidence_3m_hiv_neg",
                "calibresults_cst4_prevalence_6m_hiv_neg",
            ]
        )
    else:
        data = data.drop(
            columns=[
                "n_alive",
                "hiv_n_infected",
                "hiv_new_deaths",
                "hiv_prevalence_15_49",
            ]
        )

    extra_results = [
        "hiv_n_diagnosed",
        "hiv_n_on_art",
        "n_alive",
        # "calibresults_hiv_incidence_bv_pos",
        # "calibresults_hiv_incidence_bv_neg",
        #  "calibresults_cst4_prevalence_hiv_pos",
    ]

    # Make the calibration
    calib = sti.Calibration(
        calib_pars=calib_pars,
        sim=sim,
        build_fn=build_sim,
        extra_results=extra_results,
        data=data,
        total_trials=n_trials,
        n_workers=n_workers,
        die=True,
        reseed=False,
        storage=storage,
        save_results=do_save,
        continue_db=False,
    )

    calib.calibrate(load=True)
    if do_shrink:
        cal = calib.shrink(n_results=5000)
        sc.saveobj(filename, cal)
    else:
        sc.saveobj(filename, calib)

    print(f"Best pars are {calib.best_pars}")
    return sim, calib


if __name__ == "__main__":
    run_stage1_network = True
    today = "sep25"
    if run_stage1_network:
        print(" Running Stage 1: HIV + sexual network calibration.")
        do_shrink = False
        filename = f"results/southafrica_calib_network_sep25.obj"
        sim1, calib1 = run_calibration(
            n_trials=n_trials, n_workers=n_workers, bv_enabled=False, filename=filename
        )
        for method in [
            "plot_optimization_history",
            "plot_param_importances",
            "plot_slice",
        ]:
            figs = calib1.plot_optuna(method)
            pl.savefig(f"figures/optuna_{method}.png")
    else:
        print("Running Stage 2: BV calibration using Stage 1 network parameters.")
        network_calibration = sc.loadobj("results/southafrica_calib_network_sep19.obj")
        do_shrink = False
        filename = "results/southafrica_calib_BV_sep24.obj"
        nw_pars = network_calibration.df.iloc[0].to_dict()
        sim2, calib2 = run_calibration(
            n_trials=n_trials,
            n_workers=n_workers,
            bv_enabled=True,
            nw_pars=nw_pars,
            filename=filename,
        )
