"""
Create a model of HIV and BV in South Africa
"""

# %% Imports and settings
import sciris as sc
import starsim as ss
import stisim as sti
import pandas as pd
import numpy as np
from pregnancy import Pregnancy  # rel_sus_ptb patch for bug
from connectors import hiv_bv # rel_sus rel_trans patch for bug
from interventions import make_intvs
from interventions import hiv_intvs
from analyzers import calibresults
import matplotlib.pyplot as plt


def make_hiv(hiv_pars=None):
    """Make HIV arguments for sim"""
    hiv_pars = sc.mergedicts(
        dict(
            beta_m2f = 0.035,
            eff_condom=0.95,
            rel_init_prev=1.0,
        ),
        hiv_pars,
    )
    hiv = sti.HIV(
        pars=hiv_pars,
        init_prev_data=pd.read_csv("data/init_prev_hiv.csv"),
    )
    return hiv


def make_vmb(pars=None):
    """Make VMB arguments for sim"""
    vmb_pars = sc.mergedicts(
        dict(
            sexual_transmission=True,
            beta_m2c=0,
            rel_beta_f2m=2,
            beta_m2f=ss.beta(0.15, "month"),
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

        ),
        pars,
    )
    vmb = sti.BV(pars=vmb_pars)
    return vmb

def make_sim_components(
    n_agents=2e4,
    start=1990,
    stop=2030,
    dt=1 / 12,
    verbose=1 / 12,
    seed=1,
    vmb_pars=None,
    hiv_pars=None,
    nw_pars=None,
    bv_enabled=False,
    art_coverage=0.97,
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
        start=start,
        stop=stop,
        dt=dt,
        verbose=verbose,
        rand_seed=seed,
    )

    ####################################################################################################################
    # Demographic modules
    ####################################################################################################################
    fertility_data = pd.read_csv(f"data/asfr.csv")
    pregnancy = Pregnancy(fertility_rate=fertility_data, unit="month")
    death_data = pd.read_csv(f"data/deaths.csv")
    death = ss.Deaths(death_rate=death_data, rate_units=1)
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
            prop_f0=0.78,
            prop_f2=0.05,
            prop_m0=0.72,
            f1_conc=0.09,
            f2_conc=0.25,
            m1_conc=0.07,
            m2_conc=0.3,
            p_pair_form=0.6,
        ),
        nw_pars_clean,
    )
    sexual = sti.FastStructuredSexual(
        pars=nw_pars,
        condom_data=pd.read_csv(f"data/condom_use.csv"),
    )
    maternal = ss.MaternalNet(unit="month")
    networks = [sexual, maternal]

    ####################################################################################################################
    # Diseases
    ####################################################################################################################
    hiv = make_hiv(hiv_pars)
    diseases = [hiv]
    if bv_enabled:
        vmb = make_vmb(vmb_pars)
        diseases.append(vmb)

    ####################################################################################################################
    # Connectors
    ####################################################################################################################
    connectors = []
    if bv_enabled:
        connector = hiv_bv(hiv_module=hiv, bv_module=vmb)
        connectors.append(connector)
    ####################################################################################################################
    # Interventions and analyzers
    ####################################################################################################################
    intvs = []
    analyzer = []

    if bv_enabled:
        intvs = make_intvs(art_coverage=art_coverage, mtz_coverage=mtz_coverage)
        resultanalyzer = calibresults()
        analyzer.append(resultanalyzer)
    else:
        intvs = hiv_intvs(art_coverage=art_coverage)

    return sim_args, demographics, ppl, networks, diseases, connectors, intvs, analyzer

def make_sim(
    start=1990,
    stop=2030,
    seed=1,
    vmb_pars=None,
    hiv_pars=None,
    nw_pars=None,
    verbose=1 / 12,
    bv_enabled=False,
    art_coverage=0.97,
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