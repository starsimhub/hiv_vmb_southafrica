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
import numpy as np

# Run settings
debug = (
    False  # If True, this will do smaller runs that can be run locally for debugging
)
n_trials = [5000, 2][debug]  # How many trials to run for calibration
n_workers = [50, 1][debug]  # How many cores to use
storage = None
do_shrink = False  # Whether to shrink the calibration results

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
    hiv = diseases.hiv
    nw = nets.structuredsexual
    hiv_bv = None
    vmb = None

    if "vmb" in diseases and "hiv_bv" in connectors:
        vmb = diseases.vmb
        hiv_bv = connectors.hiv_bv
        default_cst1 = vmb.pars.p_cst_change.get("cst1", 0.1)
        new_vmb_p_cst_change = extract_nested(calib_pars, "vmb_p_cst_change_", "cst1", default_cst1)
        if new_vmb_p_cst_change:
            calib_pars["vmb_p_cst_change"] = {'value': new_vmb_p_cst_change}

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
            if "beta" in k and hasattr(vmb.pars.get(k, None), "set"):
                vmb.pars[k].set(v)
            elif k in vmb.pars:
                vmb.pars[k] = v
        elif "hiv_bv_" in k and hiv_bv is not None:  # Connector parameters
            k = k.replace("hiv_bv_", "")  # As above
            hiv_bv.pars[k] = v
        elif "hiv_" in k:  # HIV parameters
            k = k.replace("hiv_", "")  # Strip off indentifying part of parameter name
            hiv.pars[k] = v
        else:
            raise NotImplementedError(f"Parameter {k} not recognized")
        
    dirichlet_keys = ["vmb_stable_cst_distribution_cst1",
                "vmb_stable_cst_distribution_cst3",
                "vmb_stable_cst_distribution_cst4"]

    if all(k in calib_pars for k in dirichlet_keys):
        exp_vals = [-np.log(calib_pars.pop(k)["value"]) for k in dirichlet_keys]
        norm = sum(exp_vals)
        dirichlet = [v / norm for v in exp_vals]
        calib_pars["vmb_stable_cst_distribution"] = {"value": dirichlet}

    return sim

def run_calibration(n_trials=None, n_workers=None, do_save=True, bv_enabled=False, nw_pars=None):
    # Define the calibration parameters
    if not bv_enabled:
    # HIV calibration parameters
        calib_pars = dict(
            hiv_beta=dict(low=0.001, high=0.1, guess=0.035),
            nw_prop_f0=dict(low=0.55, high=0.9, guess=0.85),
            nw_prop_f2=dict(low=0.01, high=0.5, guess=0.05), 
            nw_prop_m0=dict(low=0.5, high=0.9, guess=0.81),
            nw_prop_m2=dict(low=0.01, high=0.2, guess=0.01),
            nw_f1_conc=dict(low=0.01, high=0.2, guess=0.01), 
            nw_m1_conc=dict(low=0.01, high=0.2, guess=0.01), 
            nw_f2_conc=dict(low=0.01, high=0.9, guess=0.25),
            nw_m2_conc=dict(low=0.01, high=0.9, guess=0.3),
            nw_p_pair_form=dict(low=0.4, high=0.9, guess=0.5), 
        )
    else:
        calib_pars = dict(
            hiv_beta=dict(low=0.001, high=0.1, guess=0.034), #hiv
            hiv_bv_rel_sus_hiv_bv=dict(low=1, high=10, guess=3), # vmb hiv connector
            hiv_bv_rel_trans_hiv_bv=dict(low=1, high=10, guess=3),
            vmb_beta_m2f=dict(low=0.001, high=0.2, guess=0.05), 
            vmb_rel_beta_f2m=dict(low=1, high=5, guess=1.5),
            vmb_p_cst_change_cst3=dict(low=0.001, high=0.1, guess=0.05),
            vmb_p_cst_change_cst1=dict(low=0.001, high=0.1, guess=0.05),
            vmb_stable_cst_distribution_cst1=dict(low=0.05, high=0.8),
            vmb_stable_cst_distribution_cst3=dict(low=0.05, high=0.8),
            vmb_stable_cst_distribution_cst4=dict(low=0.05, high=0.8),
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
        data = data.drop(columns=["calibresults_cst1_prevalence_hiv_neg",
                                  "calibresults_cst3_prevalence_hiv_neg",
                                  "calibresults_cst4_prevalence_hiv_neg",
                                  "calibresults_cst4_prevalence_hiv_pos",
                                  "calibresults_cst4_incidence_hiv_pos",
                                  "calibresults_cst4_incidence_3m_hiv_neg",
                                  "calibresults_cst4_prevalence_6m_hiv_neg"])
    extra_results = ["hiv_n_diagnosed",
                     "hiv_n_on_art",
                     "n_alive"]

    # Make the calibration
    calib = sti.Calibration(
        calib_pars=calib_pars,
        sim=sim,
        build_fn= build_sim,
        extra_results=extra_results,
        data=data,
        total_trials=n_trials,
        n_workers=n_workers,
        die=True,
        reseed=False,
        storage=storage,
        save_results=True,
    )

    calib.calibrate(load=True)
    print(f"Best pars are {calib.best_pars}")
    return sim, calib

if __name__ == "__main__":
    run_stage1_network = True
    if run_stage1_network:
        print(" Running Stage 1: HIV + sexual network calibration.")
        # Run the calibration for the network model
        sim1, calib1 = run_calibration(n_trials=n_trials, n_workers=n_workers, bv_enabled=False)
        cal = calib1.shrink()
        sc.saveobj("results/southafrica_calib_network_may20.obj", cal)
    else:
        print("Running Stage 2: BV calibration using Stage 1 network parameters.")
        network_calibration = sc.loadobj("results/southafrica_calib_network_may20.obj")
        nw_pars = network_calibration.df.iloc[0].to_dict()
        sim2, calib2 = run_calibration(
            n_trials=n_trials,
            n_workers=n_workers,
            bv_enabled=True,
            nw_pars=nw_pars,
        )
        sc.saveobj("results/southafrica_calib_BV_may20.obj", calib2)