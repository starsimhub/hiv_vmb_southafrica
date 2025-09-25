"""
Create a model of HIV and BV in South Africa
"""

# %% Imports and settings
import sciris as sc
import starsim as ss
import stisim as sti
import pandas as pd
import numpy as np
from bv import BV
from pregnancy import Pregnancy  # rel_sus_ptb patch for bug
from connectors import hiv_bv  # rel_sus rel_trans patch for bug
from interventions import make_intvs
from interventions import hiv_intvs
from analyzers import calibresults
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

time_units = dict(dt=ss.months(1))


def make_hiv(hiv_pars=None, time_units=None):
    """Make HIV arguments for sim"""
    hiv_pars = sc.mergedicts(
        dict(
            beta_m2f=0.04,
            beta_m2c=ss.permonth(0.2),
            eff_condom=0.95,
            rel_init_prev=0.02,
            dur_on_art=ss.lognorm_ex(ss.years(8), ss.years(5)),
            **time_units,
        ),
        hiv_pars,
    )
    hiv = sti.HIV(
        pars=hiv_pars,
        init_prev_data=pd.read_csv("data/init_prev_hiv.csv"),
    )
    return hiv


def make_vmb(pars=None, time_units=None):
    """Make VMB arguments for sim"""
    vmb_pars = sc.mergedicts(
        dict(
            sexual_transmission=True,
            beta_m2c=0,
            rel_beta_f2m=2,
            beta_m2f=ss.permonth(0.19),
            rr_concurrency=1,
            beta=dict(structuredsexual=[1, 1], maternal=[0, 0]),
            p_douching=ss.bernoulli(
                p=0.35
            ),  # https://pmc.ncbi.nlm.nih.gov/articles/PMC9635115/#:~:text=Results%3A
            p_poor_menstrual_hygiene=ss.bernoulli(
                p=0.32
            ),  # https://pmc.ncbi.nlm.nih.gov/articles/PMC7158143/
            p_circumcised=ss.bernoulli(
                p=0.45
            ),  # https://pophealthmetrics.biomedcentral.com/articles/10.1186/s12963-016-0073-5/tables/1
            **time_units,
        ),
        pars,
    )
    vmb = BV(pars=vmb_pars)
    return vmb


def make_sim_components(
    n_agents=1e4,
    start=1990,
    stop=2030,
    verbose=1 / 12,
    seed=1,
    vmb_pars=None,
    hiv_pars=None,
    nw_pars=None,
    mtz_pars=None,
    bv_enabled=True,
    art_coverage=0.8,
    mtz_coverage=0.5,
):

    total_pop = {
        1990: 40746267,
        2000: 47159718,
        2010: 52344051,
        2020: 60562381,
    }[start]
    sim_args = dict(
        total_pop=total_pop,
        start=ss.date(start),
        stop=ss.date(stop),
        **time_units,
        verbose=verbose,
        rand_seed=seed,
    )

    ####################################################################################################################
    # Demographic modules
    ####################################################################################################################
    fertility_data = pd.read_csv(f"data/asfr.csv")
    if bv_enabled:
        pregnancy = Pregnancy(
            fertility_rate=fertility_data, pars=sc.objdict(p_ptb=0.09), **time_units
        )
    else:
        pregnancy = ss.Pregnancy(fertility_rate=fertility_data, **time_units)
    death_data = pd.read_csv(f"data/deaths.csv")
    death = ss.Deaths(death_rate=death_data, rate_units=1, **time_units)
    demographics = [pregnancy, death]

    ####################################################################################################################
    # People and networks
    ####################################################################################################################
    ppl = ss.People(
        n_agents,
        age_data=pd.read_csv(f"data/age_dist_{start}.csv", index_col="age")["value"],
    )
    if bv_enabled and nw_pars is not None:
        nw_pars_clean = {
            k.replace("nw_", ""): v for k, v in nw_pars.items() if k.startswith("nw_")
        }
    else:
        nw_pars_clean = {}

    nw_pars = sc.mergedicts(
        dict(
            prop_f0=0.8,
            prop_f2=0.05,
            prop_m0=0.8,
            f1_conc=0.07,
            f2_conc=0.3,
            m1_conc=0.07,
            m2_conc=0.4,
            p_pair_form=0.5,
        ),
        nw_pars_clean,
    )
    sexual = sti.StructuredSexual(
        pars=nw_pars, condom_data=pd.read_csv(f"data/condom_use.csv"), **time_units
    )
    maternal = ss.MaternalNet(**time_units)
    networks = [sexual, maternal]

    ####################################################################################################################
    # Diseases
    ####################################################################################################################
    hiv = make_hiv(hiv_pars, time_units)
    diseases = [hiv]
    if bv_enabled:
        vmb = make_vmb(vmb_pars, time_units)
        diseases.append(vmb)

    ####################################################################################################################
    # Connectors
    ####################################################################################################################
    connectors = []
    if bv_enabled:
        connector = hiv_bv(hiv_module=hiv, bv_module=vmb, **time_units)
        connectors.append(connector)
    ####################################################################################################################
    # Interventions and analyzers
    ####################################################################################################################
    analyzer = []

    if bv_enabled:
        intvs = make_intvs(
            mtz_pars=mtz_pars,
            art_coverage=art_coverage,
            year_end=stop,
            time_units=time_units,
        )
        resultanalyzer = calibresults()
        analyzer.append(resultanalyzer)
    else:
        intvs = hiv_intvs(
            art_coverage=art_coverage, year_end=stop, time_units=time_units
        )

    return sim_args, demographics, ppl, networks, diseases, intvs, connectors, analyzer


def make_sim(
    start=1990,
    stop=2030,
    seed=1,
    vmb_pars=None,
    hiv_pars=None,
    nw_pars=None,
    mtz_pars=None,
    verbose=1 / 12,
    bv_enabled=True,
    art_coverage=0.9,  # 7,
    mtz_coverage=0.5,
):
    """Make the sim"""
    sim_args, demographics, ppl, networks, diseases, intvs, connectors, analyzer = (
        make_sim_components(
            start=start,
            stop=stop,
            seed=seed,
            verbose=verbose,
            vmb_pars=vmb_pars,
            hiv_pars=hiv_pars,
            nw_pars=nw_pars,
            mtz_pars=mtz_pars,
            bv_enabled=bv_enabled,
            art_coverage=art_coverage,
            mtz_coverage=mtz_coverage,
        )
    )
    sim = ss.Sim(
        **sim_args,
        people=ppl,
        diseases=diseases,
        networks=networks,
        demographics=demographics,
        interventions=intvs,
        connectors=connectors,
        analyzers=analyzer,
    )
    return sim


def load_calib_pars(calib, i=0):
    row = calib.df.iloc[i].to_dict()
    hiv_pars = {}
    nw_pars = {}
    vmb_pars = {}

    for k, v in row.items():
        if k == "hiv_beta":
            hiv_pars["beta_m2f"] = v
        elif k.startswith("hiv_"):
            hiv_pars[k.replace("hiv_", "")] = v
        elif k.startswith("nw_"):
            nw_pars[k.replace("nw_", "")] = v
        elif k.startswith("vmb_"):
            vmb_pars[k.replace("vmb_", "")] = v

    return dict(hiv_pars=hiv_pars, nw_pars=nw_pars, vmb_pars=vmb_pars)


if __name__ == "__main__":

    # SETTINGS
    seed = 1
    to_run = [
        "run_single",
        "plot_single",
    ]
    do_save = True
    use_calib = False

    if "run_single" in to_run:
        if use_calib:
            calib = sc.loadobj("results/southafrica_calib_BV_may27.obj")
            calib_pars = load_calib_pars(calib)
            sim = make_sim(seed=seed, start=1990, stop=2030, **calib_pars)
        else:
            sim = make_sim(seed=seed, start=1990, stop=2030, bv_enabled=True)
        sim.run()
        print("Susceptible remaining:", sim.results.hiv["n_susceptible"][-1])
        print("Prevalence at end:", sim.results.hiv["prevalence_15_49"][-1])
        df = sim.to_df(
            resample="year", use_years=True, sep="_"
        )  # Export results aggregated annually for comparability with data

        rr_bv = (
            df["calibresults_hiv_incidence_bv_pos"]
            / df["calibresults_hiv_incidence_bv_neg"]
        )
        if do_save:
            sc.saveobj("results/hiv_bv_sim.df", df)

    if "plot_single" in to_run:
        df = sc.loadobj("results/hiv_bv_sim.df")
        from plot_sims import plot_hiv_sims

        plot_hiv_sims(
            df, start_year=1990, end_year=2030, which="single", title="hiv_bv"
        )
        print("Done.")
