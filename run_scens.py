import sciris as sc
import starsim as ss
import stisim as sti
import pandas as pd
import numpy as np
from interventions import make_intvs, treat_BV, lbp_treatment, prevent_BV
from analyzers import cst_distribution, cohort_tracker, pregnancy_tracker, cst_tracker
import analyzers as an
from bv import BV
from pregnancy import Pregnancy  # rel_sus_ptb patch for bug
from connectors import hiv_bv  # rel_sus rel_trans patch for bug
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import math
from collections import defaultdict
import seaborn as sns
from matplotlib.gridspec import GridSpec
import re
import matplotlib.lines as mlines
import matplotlib.patches as mpatches

time_units = dict(dt=ss.months(1))


def make_hiv(hiv_pars=None, time_units=None):
    """Make HIV arguments for sim"""
    hiv_pars = sc.mergedicts(
        dict(
            beta_m2f=ss.permonth(0.045),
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
            rel_beta_f2m=3.5,
            beta_m2f=ss.permonth(0.011),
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
    # vmb = sti.BV(pars=vmb_pars)
    vmb = BV(pars=vmb_pars)
    return vmb


def make_sim_components(
    n_agents=2e4,
    start=1990,
    stop=2030,
    verbose=1 / 12,
    seed=1,
    vmb_pars=None,
    hiv_pars=None,
    nw_pars=None,
    mtz_pars=None,
    hiv_enabled=False,
    art_coverage=None,
    connector_pars=None,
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
    pregnancy = Pregnancy(
        fertility_rate=fertility_data, pars=sc.objdict(p_ptb=0.09), **time_units
    )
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

    if nw_pars is None:
        network_calibration = sc.loadobj("results/southafrica_calib_network_may27.obj")
        nw_pars = network_calibration.df.iloc[0].to_dict()
        del network_calibration

    nw_pars_clean = {
        k.replace("nw_", ""): v for k, v in nw_pars.items() if k.startswith("nw_")
    }

    sexual = sti.StructuredSexual(
        pars=nw_pars_clean,
        condom_data=pd.read_csv(f"data/condom_use.csv"),
        **time_units,
    )
    maternal = ss.MaternalNet(**time_units)
    networks = [sexual, maternal]

    ####################################################################################################################
    # Diseases
    ####################################################################################################################
    vmb = make_vmb(vmb_pars, time_units)
    diseases = [vmb]
    if hiv_enabled:
        hiv = make_hiv(hiv_pars, time_units)
        diseases.append(hiv)

    ####################################################################################################################
    # Connectors
    ####################################################################################################################
    connectors = []
    if hiv_enabled:
        connector = hiv_bv(
            hiv_module=hiv, bv_module=vmb, pars=connector_pars, **time_units
        )
        connectors.append(connector)

    ####################################################################################################################
    # Interventions and analyzers
    ####################################################################################################################
    if hiv_enabled:
        intvs = make_intvs(
            mtz_pars=mtz_pars,
            art_coverage=art_coverage,
            time_units=time_units,
            year_end=stop,
        )
    else:
        intvs = [
            treat_BV(
                name="mtz",
                pars=mtz_pars,
                **time_units,
            )
        ]

    analyzer = [cst_distribution(), cohort_tracker()]

    sim_args.update(
        dict(
            people=ppl,
            demographics=demographics,
            diseases=diseases,
            networks=networks,
            connectors=connectors,
            analyzers=analyzer,
            interventions=intvs,
        )
    )
    return sim_args


def load_calib_pars(calib, i=0):
    row = calib.df.iloc[i].to_dict()
    hiv_pars = {}
    nw_pars = {}
    vmb_pars = {}
    connector_pars = {}
    mtz_pars = {}
    mtz_pars["responders"] = dict(
        stable_cst1=1,
        stable_cst3=1,
        stable_cst4=0.5,
    )

    p_cst_change = {}

    cst1 = None
    for k, v in row.items():
        if k == "hiv_beta":
            hiv_pars["beta_m2f"] = ss.permonth(v)
        elif k.startswith("hiv_bv_"):
            connector_pars[k.replace("hiv_bv_", "")] = v
        elif k.startswith("hiv_"):
            hiv_pars[k.replace("hiv_", "")] = v
        elif k.startswith("nw_"):
            nw_pars[k.replace("nw_", "")] = v
        elif k.startswith("vmb_"):
            key = k.replace("vmb_", "")
            if key.startswith("p_cst_change_"):
                cst = key.replace("p_cst_change_", "")
                p_cst_change[cst] = v
            elif key == "stable_cst_distribution_cst1":
                cst1 = v
            elif key == "beta_m2f":
                vmb_pars[key] = ss.permonth(v)
            else:
                vmb_pars[key] = v
        elif k.startswith("mtz_"):
            mtz_pars["responders"]["stable_cst4"] = v

    if p_cst_change:
        vmb_pars["p_cst_change"] = p_cst_change

    if cst1 is not None:
        cst3 = 0.7 * (1 - cst1)
        cst4 = 1 - cst1 - cst3
        vmb_pars["stable_cst_distribution"] = ss.choice([1, 3, 4], p=[cst1, cst3, cst4])

    return dict(
        hiv_pars=hiv_pars,
        nw_pars=nw_pars,
        vmb_pars=vmb_pars,
        connector_pars=connector_pars,
        mtz_pars=mtz_pars,
    )


def run_scenarios(use_calib=True, calib_file=None, stop_year=None, n_agents=10e3):
    if use_calib:
        if calib_file is None:
            calib_file = "southafrica_calib_BV_may29"

        calib = sc.loadobj(f"results/{calib_file}.obj")
        calib_pars = load_calib_pars(calib, i=0)
        vmb_pars = calib_pars["vmb_pars"]
        nw_pars = calib_pars["nw_pars"]
        mtz_pars = calib_pars["mtz_pars"]

    else:
        vmb_pars = None
        mtz_pars = None

    # Define eligibility criteria
    oleic_eligibility_prenatal = lambda sim: (
        (sim.demographics.pregnancy.ti_pregnant == sim.ti)
    ).uids

    oleic_eligibility_lbp = lambda sim: sim.interventions["LBP Treatment"].just_treated
    oleic_eligibility_mtz = lambda sim: sim.interventions["MTZ Treatment"].just_treated

    # Define interventions
    mtz = treat_BV(
        pars=sc.mergedicts(sc.objdict(start_year=2024, stop_year=stop_year), mtz_pars),
        name="MTZ Treatment",
    )

    lbp = treat_BV(
        pars=sc.mergedicts(
            sc.objdict(start_year=2024, stop_year=stop_year, durable_cst1_change=True),
            mtz_pars,
        ),
        name="LBP Treatment",
    )

    oleic_with_lbp = prevent_BV(
        pars=sc.objdict(
            start_year=2024,
            stop_year=(stop_year + 1 if stop_year is not None else stop_year),
            p_seek_care=ss.bernoulli(p=0.95),
        ),
        eligibility=oleic_eligibility_lbp,
        name="Oleic Acid with LBP Treatment",
    )

    oleic_with_mtz = prevent_BV(
        pars=sc.objdict(
            start_year=2024,
            stop_year=(stop_year + 1 if stop_year is not None else stop_year),
            p_seek_care=ss.bernoulli(p=0.95),
        ),
        eligibility=oleic_eligibility_mtz,
        name="Oleic Acid with MTZ Treatment",
    )

    oleic_prenatal = prevent_BV(
        pars=sc.objdict(
            start_year=2024,
            stop_year=stop_year + 1 if stop_year is not None else stop_year,
            p_seek_care=ss.bernoulli(p=0.9),
        ),
        eligibility=oleic_eligibility_prenatal,
        name="Oleic Acid Prenatal Prevention",
    )

    duration = [6, 12, 120]  # Only used for LBP
    simulations = {}

    # Create sim base
    sim_args = make_sim_components(
        n_agents=n_agents,
        start=1990,
        stop=2040,
        vmb_pars=vmb_pars,
        nw_pars=nw_pars,
        mtz_pars=mtz_pars,
        hiv_enabled=False,
    )

    sims = sc.autolist()

    # First is MTZ SoC
    sim_args_copy = sc.dcp(sim_args)
    sim_args_copy["interventions"] += [mtz]
    sim = ss.Sim(**sim_args_copy)
    sim.label = f"MTZ SOC"
    sims.append(sim)
    # sim.run()

    # Now LBP
    for dur in duration:
        lbp_copy = sc.dcp(lbp)
        lbp_copy.pars["baseline_dur_stable_cst_change"] = ss.months(dur)
        sim_args_copy = sc.dcp(sim_args)
        sim_args_copy["interventions"] += [lbp_copy]
        sim = ss.Sim(**sim_args_copy)
        sim.label = f"LBP - Duration {dur}"
        sims.append(sim)
        # sim.run()

    # Now Oleic Acid with MTZ
    sim_args_copy = sc.dcp(sim_args)
    sim_args_copy["interventions"] += [
        mtz,
        oleic_with_mtz,
    ]  # , oleic_prenatal, oleic_general]
    sim = ss.Sim(**sim_args_copy)
    sim.label = f"MTZ SOC - Oleic Acid w/ Tx"
    sims.append(sim)
    # sim.run()

    # Now Oleic Acid with LBP
    for dur in duration:
        lbp_copy = sc.dcp(lbp)
        lbp_copy.pars["baseline_dur_stable_cst_change"] = ss.months(dur)
        sim_args_copy = sc.dcp(sim_args)
        sim_args_copy["interventions"] += [
            lbp_copy,
            oleic_with_lbp,
        ]  # , oleic_prenatal, oleic_general]
        sim = ss.Sim(**sim_args_copy)
        sim.label = f"LBP - Duration {dur} - Oleic Acid w/ Tx"
        sims.append(sim)
        # sim.run()

    # Now Oleic Acid with MTZ and Prophylactically
    sim_args_copy = sc.dcp(sim_args)
    sim_args_copy["interventions"] += [mtz, oleic_with_mtz, oleic_prenatal]
    sim = ss.Sim(**sim_args_copy)
    sim.label = f"MTZ SOC - Oleic Acid w/ Tx and Px"
    sims.append(sim)
    # sim.run()

    # Now Oleic Acid with LBP and Prophylactically
    for dur in duration:
        lbp_copy = sc.dcp(lbp)
        lbp_copy.pars["baseline_dur_stable_cst_change"] = ss.months(dur)
        sim_args_copy = sc.dcp(sim_args)
        sim_args_copy["interventions"] += [lbp_copy, oleic_with_lbp, oleic_prenatal]
        sim = ss.Sim(**sim_args_copy)
        sim.label = f"LBP - Duration {dur} - Oleic Acid w/ Tx and Px"
        sims.append(sim)

    ss.parallel(sims)
    for sim in sims:
        label_parts = sim.label.split(" - ")
        tx_name = label_parts[0]
        if "LBP" in tx_name:
            dur = label_parts[1]
            if len(label_parts) > 2:
                px_name = label_parts[2]
            else:
                px_name = None
        else:
            dur = None
            if len(label_parts) > 1:
                px_name = label_parts[1]
            else:
                px_name = None

        simulations[(tx_name, dur, px_name)] = sim.to_df(
            resample="year", use_years=True, sep="_"
        )  # Export results aggregated annually for comparability with data
    return simulations


def run_single_pregnant_cohort_scenarios(calib_file=None, n_agents=10e3):
    if calib_file is None:
        calib_file = "southafrica_calib_BV_may29"

    calib = sc.loadobj(f"results/{calib_file}.obj")
    calib_pars = load_calib_pars(calib, i=0)
    vmb_pars = calib_pars["vmb_pars"]
    nw_pars = calib_pars["nw_pars"]
    mtz_pars = calib_pars["mtz_pars"]
    hiv_pars = calib_pars["hiv_pars"]
    del calib

    end_year = 2035
    # Create sim base
    sim_args = make_sim_components(
        n_agents=n_agents,
        start=1990,
        stop=end_year,
        vmb_pars=vmb_pars,
        nw_pars=nw_pars,
        mtz_pars=mtz_pars,
        hiv_pars=hiv_pars,
        hiv_enabled=True,
    )

    # Define eligibility criteria / who to track
    pregnant_women = lambda sim: (
        (sim.demographics.pregnancy.ti_pregnant == sim.ti)
    ).uids

    sim_args["analyzers"][1].pars["who_to_track"] = pregnant_women

    lbp_eligibility = lambda sim: sim.interventions["mtz pregnant"].just_treated

    # Define interventions
    mtz_pregnant = treat_BV(
        pars=sc.mergedicts(
            sc.objdict(start_year=2024, stop_year=2024),
            mtz_pars,
        ),
        eligibility=pregnant_women,
        name="mtz pregnant",
    )

    lbp = lbp_treatment(
        pars=sc.objdict(
            start_year=2024,
            stop_year=2024,
            p_seek_care=ss.bernoulli(p=1),
        ),
        eligibility=lbp_eligibility,
        name="lbp",
    )

    simulations = {}

    sims = sc.autolist()

    # First is MTZ SoC
    sim_args_copy = sc.dcp(sim_args)
    sim = ss.Sim(**sim_args_copy)
    sim.meta = sc.objdict(
        tx_name="MTZ SOC",
    )
    sims.append(sim)
    # sim.run()

    # Now MTZ Prenatally
    sim_args_copy = sc.dcp(sim_args)
    sim_args_copy["interventions"] += [mtz_pregnant]
    sim = ss.Sim(**sim_args_copy)
    sim.meta = sc.objdict(tx_name="MTZ Prenatal")
    sims.append(sim)

    duration = [6, 12, 24, 120]  # Only used for LBP
    lbp_stable_cst3_eff = [0.3, 0.5, 0.7, 0.9]  # Only used for LBP
    for dur in duration:
        for eff in lbp_stable_cst3_eff:
            lbp_copy = sc.dcp(lbp)
            lbp_copy.pars["tx_effectiveness"]["stable_cst3"] = eff
            lbp_copy.pars["tx_effectiveness"]["stable_cst4"] = eff
            lbp_copy.pars["baseline_dur_stable_cst_change"] = ss.months(dur)
            sim_args_copy = sc.dcp(sim_args)
            sim_args_copy["interventions"] += [mtz_pregnant, lbp_copy]
            sim = ss.Sim(**sim_args_copy)
            sim.meta = sc.objdict(tx_name=f"LBP, {dur}m, eff {eff}")
            sims.append(sim)

    ss.parallel(sims)
    for sim in sims:
        tx_name = sim.meta.tx_name
        simulations[tx_name] = sim.to_df(
            resample="year", use_years=True, sep="_"
        )  # Export results aggregated annually for comparability with data

    return simulations


def run_population_scenarios(calib_file=None, n_agents=10e3):
    if calib_file is None:
        calib_file = "southafrica_calib_BV_may29"
    calib = sc.loadobj(f"results/{calib_file}.obj")
    calib_pars = load_calib_pars(calib, i=0)
    vmb_pars = calib_pars["vmb_pars"]
    nw_pars = calib_pars["nw_pars"]
    mtz_pars = calib_pars["mtz_pars"]
    hiv_pars = calib_pars["hiv_pars"]
    del calib

    soc_coverage = 0.3
    anc_coverage = 0.72  # from lauren: WHO observatory data that I pulled down last year (or earlier this year?) and SA is at 72% screened and treated in ANC for syphilis
    mtz_pars["p_seek_care"] = ss.bernoulli(
        p=soc_coverage
    )  # Coverage/ care-seeking level

    def p_seek_care_scaleup(self, sim, uids):
        """
        Calculate the probability of care seeking
        """
        year = sim.t.yearvec[sim.ti]
        year_start = 2030
        year_reached = 2035

        # Linear scale-up from 0% in 2030 to 30% in 2035 and hold at 30% thereafter
        if year < year_start:
            p_seek_care = 0
        elif year > year_reached:
            p_seek_care = soc_coverage
        else:
            # Linear interpolation between 2030 and 2035
            p_seek_care = (
                soc_coverage * (year - year_reached) / (year_reached - year_start)
            )
        return p_seek_care

    end_year = 2050

    # Create sim base
    sim_args = make_sim_components(
        n_agents=n_agents,
        start=1990,
        stop=end_year,
        vmb_pars=vmb_pars,
        nw_pars=nw_pars,
        mtz_pars=mtz_pars,
        hiv_pars=hiv_pars,
        hiv_enabled=True,
    )

    # Define eligibility criteria
    lbp_eligibility = lambda sim: sim.interventions["mtz"].just_treated
    mtz_prenatal_eligibility = lambda sim: (
        (sim.demographics.pregnancy.ti_pregnant == sim.ti) & sim.diseases.bv.cst4
    ).uids
    lbp_prenatal_eligibility = lambda sim: ss.uids(
        np.concatenate(
            [
                sim.interventions["mtz prenatal"].just_treated,
                (
                    (sim.demographics.pregnancy.ti_pregnant == sim.ti)
                    & sim.diseases.bv.cst3
                ).uids,
            ]
        )
    )

    # Define interventions
    mtz_pregnant = treat_BV(
        pars=sc.mergedicts(
            sc.objdict(start_year=2030),
            mtz_pars,
        ),
        eligibility=mtz_prenatal_eligibility,
        name="mtz prenatal",
    )

    lbp = lbp_treatment(
        pars=sc.objdict(
            start_year=2030,
            p_seek_care=ss.bernoulli(p=p_seek_care_scaleup),
        ),
        eligibility=lbp_eligibility,
        name="lbp",
    )

    lbp_prenatal = lbp_treatment(
        pars=sc.objdict(
            start_year=2030,
            p_seek_care=ss.bernoulli(p=anc_coverage),
        ),
        eligibility=lbp_prenatal_eligibility,
        name="lbp prenatal",
    )

    duration = [6, 12, 24, 120]  # Only used for LBP
    lbp_stable_cst3_eff = [0.5, 0.7, 0.9, 0.95]  # Only used for LBP
    simulations = {}

    sims = sc.autolist()

    # First is MTZ SoC
    sim_args_copy = sc.dcp(sim_args)
    sim = ss.Sim(**sim_args_copy)
    sim.meta = sc.objdict(
        tx_name="MTZ SOC",
    )
    sims.append(sim)

    # Now LBP
    for dur in duration:
        for eff in lbp_stable_cst3_eff:
            lbp_copy = sc.dcp(lbp)
            lbp_copy.pars["tx_effectiveness"]["stable_cst3"] = eff
            lbp_copy.pars["tx_effectiveness"]["stable_cst4"] = eff
            lbp_copy.pars["baseline_dur_stable_cst_change"] = ss.months(dur)
            sim_args_copy = sc.dcp(sim_args)
            sim_args_copy["interventions"] += [lbp_copy]
            sim = ss.Sim(**sim_args_copy)
            sim.meta = sc.objdict(tx_name=f"LBP, {dur}m, eff {eff}")
            sims.append(sim)
            # sim.run()

    # Now MTZ Prenatally
    sim_args_copy = sc.dcp(sim_args)
    sim_args_copy["interventions"] += [mtz_pregnant]
    sim = ss.Sim(**sim_args_copy)
    sim.meta = sc.objdict(tx_name="MTZ Prenatal")
    sims.append(sim)

    # Now LBP Prenatally
    for dur in duration:
        for eff in lbp_stable_cst3_eff:
            lbp_prenatal_copy = sc.dcp(lbp_prenatal)
            lbp_prenatal_copy.pars["tx_effectiveness"]["stable_cst3"] = eff
            lbp_prenatal_copy.pars["tx_effectiveness"]["stable_cst4"] = eff
            lbp_prenatal_copy.pars["baseline_dur_stable_cst_change"] = ss.months(dur)
            lbp_copy = sc.dcp(lbp)
            lbp_copy.pars["tx_effectiveness"]["stable_cst3"] = eff
            lbp_copy.pars["tx_effectiveness"]["stable_cst4"] = eff
            lbp_copy.pars["baseline_dur_stable_cst_change"] = ss.months(dur)
            sim_args_copy = sc.dcp(sim_args)
            sim_args_copy["interventions"] += [
                lbp_copy,
                mtz_pregnant,
                lbp_prenatal_copy,
            ]
            sim = ss.Sim(**sim_args_copy)
            sim.meta = sc.objdict(
                tx_name=f"LBP Syndromic + Prenatal, {dur}m, eff {eff}"
            )
            sims.append(sim)
            # sim.run()

    ss.parallel(sims)
    for sim in sims:
        tx_name = sim.meta.tx_name
        simulations[tx_name] = sim.to_df(
            resample="year", use_years=True, sep="_"
        )  # Export results aggregated annually for comparability with data

    return simulations


def run_single_cohort_scenarios(calib_file=None, n_agents=10e3):
    if calib_file is None:
        calib_file = "southafrica_calib_BV_may29"

    calib = sc.loadobj(f"results/{calib_file}.obj")
    calib_pars = load_calib_pars(calib, i=0)
    vmb_pars = calib_pars["vmb_pars"]
    nw_pars = calib_pars["nw_pars"]
    mtz_pars = calib_pars["mtz_pars"]
    hiv_pars = calib_pars["hiv_pars"]
    del calib

    end_year = 2035
    # Create sim base
    sim_args = make_sim_components(
        n_agents=n_agents,
        start=1990,
        stop=end_year,
        vmb_pars=vmb_pars,
        nw_pars=nw_pars,
        mtz_pars=mtz_pars,
        hiv_pars=hiv_pars,
        hiv_enabled=True,
    )
    # sim_args["demographics"][0].pars["p_ptb"] = 0.09

    # Define eligibility criteria / who to track -- only those treated with MTZ who fall in age range
    age_range = (18, 45)
    inclusion_criteria = lambda sim: ss.uids(
        np.intersect1d(
            sim.interventions["mtz"].just_treated,
            ((sim.people.age >= age_range[0]) & (sim.people.age < age_range[1])).uids,
        )
    )

    sim_args["analyzers"][1].pars["who_to_track"] = inclusion_criteria

    # Define eligibility criteria
    lbp_eligibility = lambda sim: sim.interventions["mtz"].just_treated
    oleic_eligibility = lambda sim: sim.interventions["lbp"].just_treated

    # Define interventions
    lbp = lbp_treatment(
        pars=sc.objdict(
            start_year=2024,
            stop_year=2024,
            p_seek_care=ss.bernoulli(p=1),
        ),
        eligibility=lbp_eligibility,
        name="lbp",
    )

    duration = [6, 12, 24, 120]  # Only used for LBP
    lbp_stable_cst3_eff = [0.3, 0.5, 0.7, 0.9]  # Only used for LBP
    simulations = {}

    sims = sc.autolist()

    # First is MTZ SoC
    sim_args_copy = sc.dcp(sim_args)
    sim = ss.Sim(**sim_args_copy)
    sim.meta = sc.objdict(
        tx_name="MTZ SOC",
    )
    sims.append(sim)
    # sim.run()

    # Now LBP
    for dur in duration:
        for eff in lbp_stable_cst3_eff:
            lbp_copy = sc.dcp(lbp)
            lbp_copy.pars["tx_effectiveness"]["stable_cst3"] = eff
            lbp_copy.pars["tx_effectiveness"]["stable_cst4"] = eff
            lbp_copy.pars["baseline_dur_stable_cst_change"] = ss.months(dur)
            sim_args_copy = sc.dcp(sim_args)
            sim_args_copy["interventions"] += [lbp_copy]
            sim = ss.Sim(**sim_args_copy)
            sim.meta = sc.objdict(tx_name=f"LBP, {dur}m, eff {eff}")
            sims.append(sim)
            # sim.run()
        # lbp_copy = sc.dcp(lbp)
        # lbp_copy.pars["baseline_dur_stable_cst_change"] = ss.months(dur)
        # sim_args_copy = sc.dcp(sim_args)
        # sim_args_copy["interventions"] += [lbp_copy]
        # sim = ss.Sim(**sim_args_copy)
        # sim.meta = sc.objdict(tx_name=f"LBP, {dur}m")
        # sims.append(sim)
        # sim.run()

    # Now Oleic Acid with LBP (REMOVE THIS FOR NOW, FIRST FOCUS ON DURATION)
    # for dur in duration:
    #     lbp_copy = sc.dcp(lbp)
    #     lbp_copy.pars["baseline_dur_stable_cst_change"] = ss.months(dur)
    #     oleic_with_lbp_copy = sc.dcp(oleic_with_lbp)
    #     oleic_with_lbp_copy.pars["baseline_dur_stable_cst_change"] = ss.dur(
    #         dur, "month"
    #     )
    #     sim_args_copy = sc.dcp(sim_args)
    #     sim_args_copy["interventions"] += [lbp_copy, oleic_with_lbp_copy]
    #     sim = ss.Sim(**sim_args_copy)
    #     sim.meta = sc.objdict(
    #         tx_name=f"LBP w/ LCFA, {dur}m",
    #     )
    #     sims.append(sim)
    # sim.run()

    ss.parallel(sims)
    for sim in sims:
        tx_name = sim.meta.tx_name
        simulations[tx_name] = sim.to_df(
            resample="year", use_years=True, sep="_"
        )  # Export results aggregated annually for comparability with data

    return simulations


def save_sim_results(simulations, today="aug27"):
    # process results into a dataframe to print for IPM processing
    # Extract PTBs, HIV infections
    result_names = [
        "pregnancy_ptbs",
        "hiv_new_infections_0_15",
        "hiv_new_infections_15_25",
        "hiv_new_infections_25_35",
        "hiv_new_infections_35_50",
        "hiv_new_infections_50_100",
        "mtz_new_doses",
        "lbp_new_doses",
        "mtz prenatal_new_doses",
        "lbp prenatal_new_doses",
    ]
    results = sc.autolist()
    for tx_name, simres in simulations.items():
        result_df = pd.DataFrame()
        result_df["year"] = simres.timevec
        for res in result_names:
            if res in simres.columns:
                result_df[res] = simres[res]
            else:
                result_df[res] = 0
        result_df["tx_name"] = tx_name
        results.append(result_df)

    results_df = pd.concat(results, ignore_index=True)

    # Save results to a CSV file
    results_df.to_csv(f"results/hiv_vmb_results_{today}.csv", index=False)


def process_sim_results(simulations, today="aug27"):

    fig = plt.figure(figsize=(16, 10))

    gs = GridSpec(2, 6, height_ratios=[1, 1], figure=fig)

    # Top row: ax_topleft spans columns 0 and 1 (0:1.5), ax_topright spans column 2 (1.5:)
    ax_topleft = fig.add_subplot(gs[0, :3])  # columns 0 and 1
    ax_topright = fig.add_subplot(gs[0, 3:])  # column 2

    # Bottom row: three evenly split subplots
    ax_bottom1 = fig.add_subplot(gs[1, 0:2])
    ax_bottom2 = fig.add_subplot(gs[1, 2:4], sharey=ax_bottom1)
    ax_bottom3 = fig.add_subplot(gs[1, 4:], sharey=ax_bottom1)

    # Example plotting (replace with your actual data)
    for i, (tx_name, simres) in enumerate(simulations.items()):
        t_ind = sc.findfirst(simres.timevec, 2024)
        tvec = simres.timevec[t_ind:]
        ptb_prevalence = np.mean(simres.pregnancy_ptb_prevalence[t_ind:])

        new_infections = np.sum(simres.hiv_new_infections[t_ind:])
        ptbs = np.sum(simres.pregnancy_ptbs[t_ind:])

        ax_topleft.bar(i, ptbs, label=tx_name)
        ax_topleft.text(
            i, ptbs + 0.01 * ptbs, f"{ptb_prevalence:.1%}", ha="center", va="bottom"
        )
        ax_topright.bar(i, new_infections, label=tx_name)
        ax_topright.text(
            i,
            new_infections + 0.01 * new_infections,
            f"{new_infections/1e6:.2g}M",
            ha="center",
            va="bottom",
        )
        ax_bottom1.plot(
            tvec, 100 * simres.bv_cst1_prevalence[t_ind:], marker="o", label=tx_name
        )
        ax_bottom2.plot(
            tvec, 100 * simres.bv_cst3_prevalence[t_ind:], marker="o", label=tx_name
        )
        ax_bottom3.plot(
            tvec, 100 * simres.bv_cst4_prevalence[t_ind:], marker="o", label=tx_name
        )

    ax_topleft.set_title("PTBs (2025-2050)")
    ax_topleft.legend()
    ax_topright.set_title("Cumulative New HIV Infections (2025-2050)")
    sc.SIticks(ax_topleft)
    sc.SIticks(ax_topright)
    ax_bottom1.set_title("CST I Prevalence (%)")
    ax_bottom1.set_ylabel("Prevalence (%)")
    ax_bottom2.set_title("CST III Prevalence (%)")
    ax_bottom3.set_title("CST IV Prevalence (%)")
    ax_bottom2.set_xlabel("Year")
    plt.tight_layout()
    plt.savefig(f"figures/vmb_res_{today}.png", dpi=150)
    plt.close()

    return


def run_hiv_sim(calib_file=None, n_agents=50e3):
    if calib_file is None:
        calib_file = "southafrica_calib_BV_may29"

    calib = sc.loadobj(f"results/{calib_file}.obj")
    calib_pars = load_calib_pars(calib, i=0)
    vmb_pars = calib_pars["vmb_pars"]
    nw_pars = calib_pars["nw_pars"]
    mtz_pars = calib_pars["mtz_pars"]
    hiv_pars = calib_pars["hiv_pars"]
    del calib

    # Create sim base
    sim_args = make_sim_components(
        n_agents=n_agents,
        start=1990,
        stop=2050,
        vmb_pars=vmb_pars,
        nw_pars=nw_pars,
        mtz_pars=mtz_pars,
        hiv_pars=hiv_pars,
        hiv_enabled=True,
    )
    # sim_args["demographics"][0].pars["p_ptb"] = 0.09
    # sim_args["demographics"][0].pars["p_refractory"] = ss.bernoulli(p=0)

    # Define interventions
    # mtz is happening in background as part of standard of care

    # Now add in LBP
    lbp_eligibility = lambda sim: sim.interventions["mtz"].just_treated
    lbp = lbp_treatment(
        pars=sc.mergedicts(
            sc.objdict(start_year=2024),
            mtz_pars,
        ),
        eligibility=lbp_eligibility,
        name="lbp",
    )

    # Now LBP with Oleic Acid
    oleic_eligibility_lbp = lambda sim: sim.interventions["lbp"].just_treated
    oleic_with_lbp = prevent_BV(
        pars=sc.objdict(start_year=2024),
        eligibility=oleic_eligibility_lbp,
        name="lcfa",
    )

    simulations = {}

    sims = sc.autolist()

    # First SOC MTZ
    sim = ss.Sim(**sim_args)
    sim.meta = sc.objdict(
        tx_name="MTZ",
    )
    sims.append(sim)
    # sim.run()

    # Now LBP lasting 1, 10 years, w/ and without Oleic Acid
    durations = [9, 12, 120]  # in months
    for dur in durations:
        lbp_copy = sc.dcp(lbp)
        lbp_copy.pars["baseline_dur_stable_cst_change"] = ss.months(dur)
        sim_args_copy = sc.dcp(sim_args)
        sim_args_copy["interventions"] += [lbp_copy]
        sim = ss.Sim(**sim_args_copy)
        sim.meta = sc.objdict(tx_name=f"LBP, {dur}m")
        sims.append(sim)
        # sim.run()

    # Now Oleic Acid with LBP
    for dur in durations:
        lbp_copy = sc.dcp(lbp)
        lbp_copy.pars["baseline_dur_stable_cst_change"] = ss.months(dur)
        oleic_with_lbp_copy = sc.dcp(oleic_with_lbp)
        oleic_with_lbp_copy.pars["dur_stable_cst_change"] = ss.months(dur)
        sim_args_copy = sc.dcp(sim_args)
        sim_args_copy["interventions"] += [lbp_copy, oleic_with_lbp_copy]
        sim = ss.Sim(**sim_args_copy)
        sim.meta = sc.objdict(
            tx_name=f"LBP w/ LCFA, {dur}m",
        )
        sims.append(sim)

    ss.parallel(sims)
    for sim in sims:
        tx_name = sim.meta.tx_name
        simulations[tx_name] = sim.to_df(
            resample="year", use_years=True, sep="_"
        )  # Export results aggregated annually for comparability with data

    return simulations


def run_simple_sim(use_calib=True, calib_file=None, n_agents=50e3):
    if use_calib:
        if calib_file is None:
            calib_file = "southafrica_calib_BV_may29"

        calib = sc.loadobj(f"results/{calib_file}.obj")
        calib_pars = load_calib_pars(calib, i=0)
        vmb_pars = calib_pars["vmb_pars"]
        nw_pars = calib_pars["nw_pars"]
        mtz_pars = calib_pars["mtz_pars"]
        del calib

    else:
        vmb_pars = None
        mtz_pars = None

    # mtz_pars["responders"]["stable_cst4"] = 1  # Test setting MTZ responders to 100%
    # Create sim base
    sim_args = make_sim_components(
        n_agents=n_agents,
        start=2010,
        stop=2026,
        vmb_pars=vmb_pars,
        nw_pars=nw_pars,
        mtz_pars=mtz_pars,
        hiv_enabled=True,
    )
    # sim_args["demographics"][0].pars["p_ptb"] = 0.09

    age_range = (18, 45)

    females_18_45 = lambda sim: (
        (sim.people.female)
        & (sim.people.age >= age_range[0])
        & (sim.people.age < age_range[1])
    ).uids
    lbp_treated = lambda sim: sim.interventions["lbp"].just_treated

    sim_args["analyzers"][1].pars["start_year"] = 2010
    cst_analyzer = an.cst_tracker(who_to_track=lbp_treated)
    sim_args["analyzers"] += [cst_analyzer]

    lbp_eligibility = lambda sim: sim.interventions["mtz"].just_treated

    # Define interventions
    lbp = lbp_treatment(
        pars=sc.objdict(
            start_year=2024,
            stop_year=2024,
            p_seek_care=ss.bernoulli(p=1),
        ),
        eligibility=lbp_eligibility,
        name="lbp",
    )
    eff = 0.5
    dur = 6
    lbp.pars["tx_effectiveness"]["stable_cst3"] = eff
    lbp.pars["tx_effectiveness"]["stable_cst4"] = eff
    lbp.pars["baseline_dur_stable_cst_change"] = ss.months(dur)
    sim_args["interventions"] += [lbp]

    # sim_args["analyzers"] += [pregnancy_tracker()]
    sim_args["demographics"][0].pars["burnin"] = False
    sim = ss.Sim(sim_args)
    sim.run()

    cst_tracker = sim.analyzers["cst_tracker"].df
    plot_cst_sankey(
        cst_tracker,
        output_file="figures/cst_dynamics_post_lbp_50_6m.html",
        title=f"CST Transitions Across Years,\n Women treated with LBP (50% efficacy, 6m duration)",  # Random Sample of 18-45 yo women",
    )
    simres = sim.to_df(
        resample="year", use_years=True, sep="_"
    )  # Export results aggregated annually for comparability with data

    cum_ptb_prevalence_cst1 = np.sum(simres.pregnancy_ptbs_cst1) / np.sum(
        simres.pregnancy_deliveries_cst1
    )
    cum_ptb_prevalence_cst3 = np.sum(simres.pregnancy_ptbs_cst3) / np.sum(
        simres.pregnancy_deliveries_cst3
    )
    cum_ptb_prevalence_cst4 = np.sum(simres.pregnancy_ptbs_cst4) / np.sum(
        simres.pregnancy_deliveries_cst4
    )
    cum_ptb_prevalence = (
        np.sum(simres.pregnancy_ptbs_cst1)
        + np.sum(simres.pregnancy_ptbs_cst3)
        + np.sum(simres.pregnancy_ptbs_cst4)
    ) / np.sum(
        np.sum(simres.pregnancy_deliveries_cst1)
        + np.sum(simres.pregnancy_deliveries_cst3)
        + np.sum(simres.pregnancy_deliveries_cst4)
    )
    ptb_prevalence_cst1 = np.mean(simres.pregnancy_ptb_prevalence_cst1)
    ptb_prevalence_cst3 = np.mean(simres.pregnancy_ptb_prevalence_cst3)
    ptb_prevalence_cst4 = np.mean(simres.pregnancy_ptb_prevalence_cst4)

    ptb_prevalence_orig_cst1 = np.mean(simres.pregnancy_ptb_prevalence_orig_cst1)
    ptb_prevalence_orig_cst3 = np.mean(simres.pregnancy_ptb_prevalence_orig_cst3)
    ptb_prevalence_orig_cst4 = np.mean(simres.pregnancy_ptb_prevalence_orig_cst4)

    df_ptb_prev = pd.DataFrame(
        {
            "CST Type": ["CST1", "CST3", "CST4", "Overall"],
            "PTB Prevalence": [
                100 * cum_ptb_prevalence_cst1,
                100 * cum_ptb_prevalence_cst3,
                100 * cum_ptb_prevalence_cst4,
                100 * cum_ptb_prevalence,
                # 100*ptb_prevalence_orig_cst3,
                # 100*ptb_prevalence_orig_cst4
            ],
        }
    )
    fig, ax = plt.subplots(figsize=(6, 8))
    # Plot the bar chart for PTB prevalence by CST type horizontally
    sns.barplot(
        data=df_ptb_prev,
        x="PTB Prevalence",
        y="CST Type",
        ax=ax,
        palette=["#2ca02c", "#ff7f0e", "#1f77b4", "#d62728"],
    )
    # add text labels on the right side of the bars
    for i, v in enumerate(df_ptb_prev["PTB Prevalence"]):
        ax.text(v + 0.5, i, f"{v:.1f}%", ha="left", va="center")
    ax.set_title("PTB Prevalence by CST Type")
    ax.set_xlabel("PTB Prevalence (%)")
    ax.set_xlim(0, 40)
    plt.tight_layout()
    plt.savefig(f"figures/ptb_prev_cst_type.png", dpi=150)

    # pull out pregnancy dataframe
    pregnancy_df = sim.analyzers["pregnancy_tracker"].df

    # subset pregnancy_df to include columns 0 through 8 (gestational months 1-9)
    pregnancy_only_df = pregnancy_df.iloc[:, 0:9]

    postpartum_df = pregnancy_df.iloc[:, 8:]

    # pregnancy_only_df = pregnancy_df.dropna()

    plot_cst_sankey(pregnancy_only_df)
    plot_cst_sankey(postpartum_df, output_file="figures/postpartum_cst_dynamics.html")
    return sim


def plot_cst_sankey(
    pregnancy_df,
    output_file="figures/pregnancy_cst_sankey.html",
    title="CST Transitions Across Gestational Months",
):
    """
    Create a Sankey diagram from pregnancy_df showing CST transitions across gestational months,
    with consistent colors and node order (CST1, CST3, CST4) for each month.
    """
    import plotly.graph_objects as go

    # Define CSTs and colors
    cst_order = [1, 3, 4]
    cst_colors = {
        1: "rgba(44, 160, 44, 0.8)",  # Green
        3: "rgba(31, 119, 180, 0.8)",  # Blue
        4: "rgba(214, 39, 40, 0.8)",  # Red
    }

    months = list(pregnancy_df.columns)
    n_months = len(months)

    # Build ordered node labels and colors
    labels = []
    node_colors = []
    label_map = {}
    idx = 0
    for month in months:
        for cst in cst_order:
            label = f"{month}_CST{cst}"
            labels.append(label)
            node_colors.append(cst_colors[cst])
            label_map[label] = idx
            idx += 1

    # Prepare transitions
    sources = []
    targets = []
    values = []
    transition_counts = {}

    for i in range(n_months - 1):
        month_a = months[i]
        month_b = months[i + 1]
        for _, row in pregnancy_df.iterrows():
            if pd.isna(row[month_a]) or pd.isna(row[month_b]):
                pass
            else:
                cst_a = int(row[month_a])
                cst_b = int(row[month_b])

                # Only process if CSTs are in the defined order
                if cst_a in cst_order and cst_b in cst_order:
                    label_a = f"{month_a}_CST{cst_a}"
                    label_b = f"{month_b}_CST{cst_b}"
                    key = (label_a, label_b)
                    transition_counts[key] = transition_counts.get(key, 0) + 1

    # Convert transitions to Sankey format
    for (label_a, label_b), count in transition_counts.items():
        sources.append(label_map[label_a])
        targets.append(label_map[label_b])
        values.append(count)

    # Create Sankey diagram
    fig = go.Figure(
        data=[
            go.Sankey(
                node=dict(
                    pad=15,
                    thickness=20,
                    line=dict(color="black", width=0.5),
                    label=labels,
                    color=node_colors,
                ),
                link=dict(
                    source=sources,
                    target=targets,
                    value=values,
                ),
            )
        ]
    )

    fig.update_layout(title_text=title, font_size=10)
    fig.write_html(output_file)
    print(f"Sankey diagram saved to {output_file}")


# Example usage after pregnancy_df is created:
# plot_cst_sankey(pregnancy_df)


def run_sensitivity(use_calib=True, calib_file=None, n_agents=10e3):
    if use_calib:
        if calib_file is None:
            calib_file = "southafrica_calib_BV_may29"

        calib = sc.loadobj(f"results/{calib_file}.obj")
        calib_pars = load_calib_pars(calib, i=0)
        vmb_pars = calib_pars["vmb_pars"]
        nw_pars = calib_pars["nw_pars"]
        mtz_pars = calib_pars["mtz_pars"]

    else:
        vmb_pars = None
        mtz_pars = None

    # Define eligibility criteria
    oleic_eligibility_prenatal = lambda sim: sim.demographics.pregnancy.pregnant.uids

    # cst4_eligibility_prenatal = lambda sim: (
    #     (sim.demographics.pregnancy.ti_pregnant == sim.ti) &
    #     (sim.diseases.bv.cst4)
    #     ).uids

    oleic_eligibility_lbp = lambda sim: sim.interventions["LBP Treatment"].just_treated
    oleic_eligibility_mtz = lambda sim: sim.interventions["MTZ Treatment"].just_treated

    # Define interventions
    placebo_syndromic = treat_BV(
        pars=sc.mergedicts(sc.objdict(start_year=2024, stop_year=2024), mtz_pars),
        name="Placebo Syndromic Treatment",
    )

    placebo_prenatal = prevent_BV(
        pars=sc.objdict(
            start_year=2024,
            stop_year=2024,
            p_tx_effectiveness=ss.bernoulli(p=0.0),
            p_seek_care=ss.bernoulli(p=0.9),
        ),
        eligibility=oleic_eligibility_prenatal,
        name="Placebo Prenatal Prevention",
    )
    mtz = treat_BV(
        pars=sc.mergedicts(sc.objdict(start_year=2024, stop_year=2024), mtz_pars),
        name="MTZ Treatment",
    )

    lbp = treat_BV(
        pars=sc.mergedicts(
            sc.objdict(start_year=2024, stop_year=2024, durable_cst1_change=True),
            mtz_pars,
        ),
        name="LBP Treatment",
    )

    mtz_prenatal = treat_BV(
        pars=sc.mergedicts(sc.objdict(start_year=2024, stop_year=2024), mtz_pars),
        eligibility=oleic_eligibility_prenatal,
        name="MTZ Treatment Prenatally",
    )

    lbp_prenatal = treat_BV(
        pars=sc.mergedicts(
            sc.objdict(start_year=2024, stop_year=2024, durable_cst1_change=True),
            mtz_pars,
        ),
        eligibility=oleic_eligibility_prenatal,
        name="LBP Treatment Prenatally",
    )

    oleic_with_lbp = prevent_BV(
        pars=sc.objdict(
            start_year=2024, stop_year=2025, p_seek_care=ss.bernoulli(p=0.95)
        ),
        eligibility=oleic_eligibility_lbp,
        name="Oleic Acid with LBP Treatment",
    )

    oleic_with_mtz = prevent_BV(
        pars=sc.objdict(
            start_year=2024, stop_year=2025, p_seek_care=ss.bernoulli(p=0.95)
        ),
        eligibility=oleic_eligibility_mtz,
        name="Oleic Acid with MTZ Treatment",
    )

    oleic_prenatal = prevent_BV(
        pars=sc.objdict(
            start_year=2024, stop_year=2025, p_seek_care=ss.bernoulli(p=0.9)
        ),
        eligibility=oleic_eligibility_prenatal,
        name="Oleic Acid Prenatal Prevention",
    )

    duration = [3, 9]  # , 24, 120]  # Used for LBP and Oleic Acid
    simulations = {}

    # Create sim base
    sim_args = make_sim_components(
        n_agents=n_agents,
        start=2010,
        stop=2040,
        vmb_pars=vmb_pars,
        nw_pars=nw_pars,
        mtz_pars=mtz_pars,
        hiv_enabled=False,
    )
    # sim_args["demographics"][0].pars["p_ptb"] = 0.085

    sims = sc.autolist()

    # Now MTZ
    sim_args_copy = sc.dcp(sim_args)
    sim_args_copy["interventions"] += [mtz]
    sim = ss.Sim(**sim_args_copy)
    sim.meta = sc.objdict(
        tx_name="MTZ",
        duration_tx=None,
        px_name="No Oleic Acid",
        duration_px=None,
        prenatal_screening=False,
    )
    sims.append(sim)
    # sim.run()

    # Now LBP
    for dur_lbp in duration:
        lbp_copy = sc.dcp(lbp)
        lbp_copy.pars["baseline_dur_stable_cst_change"] = ss.months(dur_lbp)
        sim_args_copy = sc.dcp(sim_args)
        sim_args_copy["interventions"] += [lbp_copy]
        sim = ss.Sim(**sim_args_copy)
        sim.meta = sc.objdict(
            tx_name="LBP",
            duration_tx=dur_lbp,
            px_name="No Oleic Acid",
            duration_px=None,
            prenatal_screening=False,
        )
        sims.append(sim)

    # Now Oleic Acid with MTZ
    for dur_px in duration:
        oleic_with_mtz_copy = sc.dcp(oleic_with_mtz)
        oleic_with_mtz_copy.pars["dur_stable_cst_change"] = ss.months(dur_px)
        sim_args_copy = sc.dcp(sim_args)
        sim_args_copy["interventions"] += [mtz, oleic_with_mtz_copy]
        sim = ss.Sim(**sim_args_copy)
        sim.meta = sc.objdict(
            tx_name="MTZ",
            duration_tx=None,
            px_name="Oleic Acid w/ Tx",
            duration_px=dur_px,
            prenatal_screening=False,
        )
        sims.append(sim)
        # sim.run()

    # Now Oleic Acid with LBP
    for dur_tx in duration:
        for dur_px in duration:
            lbp_copy = sc.dcp(lbp)
            lbp_copy.pars["baseline_dur_stable_cst_change"] = ss.months(dur_tx)
            oleic_with_lbp_copy = sc.dcp(oleic_with_lbp)
            oleic_with_lbp_copy.pars["dur_stable_cst_change"] = ss.months(dur_px)
            sim_args_copy = sc.dcp(sim_args)
            sim_args_copy["interventions"] += [lbp_copy, oleic_with_lbp_copy]
            sim = ss.Sim(**sim_args_copy)
            sim.meta = sc.objdict(
                tx_name="LBP",
                duration_tx=dur_tx,
                px_name="Oleic Acid w/ Tx",
                duration_px=dur_px,
                prenatal_screening=False,
            )
            sims.append(sim)
            # sim.run()

    # Now Oleic Acid with MTZ Prenatal Screening+Tx
    for dur_px in duration:
        oleic_prenatal_copy = sc.dcp(oleic_prenatal)
        oleic_prenatal_copy.pars["dur_stable_cst_change"] = ss.months(dur_px)
        sim_args_copy = sc.dcp(sim_args)
        sim_args_copy["interventions"] += [mtz_prenatal, oleic_prenatal_copy]
        sim = ss.Sim(**sim_args_copy)
        sim.meta = sc.objdict(
            tx_name="MTZ",
            duration_tx=None,
            px_name="Oleic Acid w/ Tx and Px",
            duration_px=dur_px,
            prenatal_screening=True,
        )
        sims.append(sim)
        # sim.run()

    # Now Oleic Acid with LBP Prenatal Screening+Tx
    for dur_tx in duration:
        for dur_px in duration:
            lbp_prenatal_copy = sc.dcp(lbp_prenatal)
            lbp_prenatal_copy.pars["baseline_dur_stable_cst_change"] = ss.months(dur_tx)
            oleic_prenatal_copy = sc.dcp(oleic_prenatal)
            oleic_prenatal_copy.pars["dur_stable_cst_change"] = ss.months(dur_px)
            sim_args_copy = sc.dcp(sim_args)
            sim_args_copy["interventions"] += [lbp_prenatal_copy, oleic_prenatal_copy]
            sim = ss.Sim(**sim_args_copy)
            sim.meta = sc.objdict(
                tx_name="LBP",
                duration_tx=dur_tx,
                px_name="Oleic Acid w/ Tx and Px",
                duration_px=dur_px,
                prenatal_screening=True,
            )
            sims.append(sim)

    # Now Placebo Syndromic
    sim_args_copy = sc.dcp(sim_args)
    sim_args_copy["interventions"] += [placebo_syndromic]
    sim = ss.Sim(**sim_args_copy)
    sim.meta = sc.objdict(
        tx_name="Placebo",
        duration_tx=None,
        px_name="Placebo Tx",
        duration_px=None,
        prenatal_screening=False,
    )
    sims.append(sim)

    # Now Placebo Prenatal
    sim_args_copy = sc.dcp(sim_args)
    sim_args_copy["interventions"] += [placebo_prenatal]
    sim = ss.Sim(**sim_args_copy)
    sim.meta = sc.objdict(
        tx_name="Placebo",
        duration_tx=None,
        px_name="Placebo Tx/Px",
        duration_px=None,
        prenatal_screening=False,
    )
    sims.append(sim)

    ss.parallel(sims)
    for sim in sims:
        tx_name = sim.meta.tx_name
        dur_tx = sim.meta.duration_tx
        px_name = sim.meta.px_name
        dur_px = sim.meta.duration_px
        prenatal_screening = sim.meta.prenatal_screening
        simulations[(tx_name, dur_tx, px_name, dur_px, prenatal_screening)] = sim.to_df(
            resample="year", use_years=True, sep="_"
        )  # Export results aggregated annually for comparability with data
    return simulations


def plot_cohort_sims(sims, today="aug29", filestem=""):

    # Create figure with two rows and three columns
    fig, axes = plt.subplots(
        nrows=1, ncols=3, figsize=(12, 8), sharex=True, sharey=True
    )

    scens_to_plot = [
        "MTZ SOC",
        "LBP, 6m, eff 0.3",
        "LBP, 24m, eff 0.3",
        "LBP, 120m, eff 0.3",
        "LBP, 6m, eff 0.9",
        "LBP, 24m, eff 0.9",
        "LBP, 120m, eff 0.9",
    ]
    axes = axes.flatten()
    for i, (tx_name, simres) in enumerate(sims.items()):
        if tx_name in scens_to_plot:
            t_ind = sc.findfirst(simres.timevec, 2024)
            tvec = simres.timevec[t_ind:]
            axes[0].plot(
                tvec,
                100 * simres.cohort_tracker_cst1_prevalence[t_ind:],
                marker="o",
                label=tx_name,
            )
            axes[1].plot(
                tvec,
                100 * simres.cohort_tracker_cst3_prevalence[t_ind:],
                marker="o",
            )
            axes[2].plot(
                tvec,
                100 * simres.cohort_tracker_cst4_prevalence[t_ind:],
                marker="o",
            )
            # axes[3].plot(
            #     tvec,
            #     100 * simres.cohort_tracker_stablecst1_prevalence[t_ind:],
            #     marker="o",
            #     label=tx_name,
            # )
            # axes[4].plot(
            #     tvec,
            #     100 * simres.cohort_tracker_stablecst3_prevalence[t_ind:],
            #     marker="o",
            # )
            # axes[5].plot(
            #     tvec,
            #     100 * simres.cohort_tracker_stablecst4_prevalence[t_ind:],
            #     marker="o",
            # )
    axes[0].set_title("Current CST I")
    axes[1].set_title("Current CST III")
    axes[2].set_title("Current CST IV")

    # axes[3].set_title("Stable CST I")
    # axes[4].set_title("Stable CST III")
    # axes[5].set_title("Stable CST IV")
    axes[0].set_ylabel("Prevalence (%)")
    axes[0].set_ylabel("Prevalence (%)")
    axes[0].set_xlabel("Year")
    axes[0].set_ylim(0, 100)
    axes[0].legend()
    plt.tight_layout()
    plt.savefig(f"figures/vmb_res_singlecohort_cstprev_{filestem}{today}.png", dpi=150)

    # Pull out PTBs and HIV infections averted relative to 'MTZ SOC'
    ptbs_averted = []
    # Find reference PTBs for 'MTZ SOC'
    ref_ptbs = None
    ref_hiv_infs = None
    ref_hiv_infs_pop = None
    for tx_name, simres in sims.items():
        if tx_name == "MTZ SOC":
            t_ind = sc.findfirst(simres.timevec, 2024)
            ref_ptbs = np.sum(simres.cohort_tracker_ptbs[t_ind:])
            ref_hiv_infs = np.sum(
                simres.cohort_tracker_new_hiv_infections[t_ind : t_ind + 2]
            )
            ref_hiv_infs_pop = np.sum(simres.hiv_new_infections[t_ind : t_ind + 2])
            break

    for tx_name, simres in sims.items():
        t_ind = sc.findfirst(simres.timevec, 2024)
        tvec = simres.timevec[t_ind:]
        ptbs = np.sum(simres.cohort_tracker_ptbs[t_ind:])
        hiv_infs = np.sum(simres.cohort_tracker_new_hiv_infections[t_ind : t_ind + 2])
        hiv_infs_pop = np.sum(simres.hiv_new_infections[t_ind : t_ind + 2])
        n_treated = simres.cohort_tracker_n_treated[t_ind]
        n_pregnancies = simres.cohort_tracker_deliveries[t_ind:]
        total_pregnancies = np.sum(n_pregnancies)
        perc_pregnant = 100 * total_pregnancies / n_treated
        print(f"Number treated ({tx_name}): {n_treated}, {perc_pregnant:.1f}% pregnant")
        if ref_ptbs is not None:
            ptbs_averted_val = ref_ptbs - ptbs
            perc_ptbs_averted_val = 100 * (ref_ptbs - ptbs) / ref_ptbs
            hiv_infections_averted_val = ref_hiv_infs - hiv_infs
            hiv_infections_averted_pop_val = ref_hiv_infs_pop - hiv_infs_pop
            perc_hiv_infections_averted_val = (
                100 * (ref_hiv_infs_pop - hiv_infs_pop) / ref_hiv_infs_pop
            )
        else:
            ptbs_averted_val = np.nan
            hiv_infections_averted_val = np.nan
            hiv_infections_averted_pop_val = np.nan
            perc_ptbs_averted_val = np.nan
            perc_hiv_infections_averted_val = np.nan

        ptbs_averted.append(
            {
                "tx_name": tx_name,
                "ptbs_averted": ptbs_averted_val,
                "perc_ptbs_averted": perc_ptbs_averted_val,
                "hiv_infections_averted": hiv_infections_averted_val,
                "hiv_infections_averted_pop": hiv_infections_averted_pop_val,
                "perc_hiv_infections_averted": perc_hiv_infections_averted_val,
                "n_treated": n_treated,
            }
        )

    df_ptbs_averted = pd.DataFrame(ptbs_averted)
    df_ptbs_averted.to_csv(
        f"results/ptbs_averted_singlecohort_{filestem}{today}.csv", index=False
    )
    print(df_ptbs_averted)

    # Extract duration and efficacy from tx_name and create heatmap of PTBs averted

    # Prepare lists for heatmap
    durations = []
    efficacies = []
    ptbs_averted_vals = []
    perc_ptbs_averted_vals = []
    hiv_infs_averted_vals = []
    perc_hiv_infs_averted_vals = []

    for entry in ptbs_averted:
        tx_name = entry["tx_name"]
        ptbs_averted_val = entry["ptbs_averted"]
        perc_ptbs_averted_val = entry["perc_ptbs_averted"]
        hiv_infs_averted_val = entry["hiv_infections_averted_pop"]
        perc_hiv_infs_averted_val = entry["perc_hiv_infections_averted"]
        # Match pattern: "LBP, {duration}m, eff {efficacy}"
        match = re.match(r"LBP, (\d+)m, eff ([\d\.]+)", tx_name)
        if match:
            duration = int(match.group(1))
            efficacy = float(match.group(2))
            durations.append(duration)
            efficacies.append(efficacy)
            ptbs_averted_vals.append(ptbs_averted_val)
            perc_ptbs_averted_vals.append(perc_ptbs_averted_val)
            hiv_infs_averted_vals.append(hiv_infs_averted_val)
            perc_hiv_infs_averted_vals.append(perc_hiv_infs_averted_val)

    # Create DataFrame for heatmap
    heatmap_df = pd.DataFrame(
        {
            "Duration": durations,
            "Efficacy": efficacies,
            "PTBs Averted": ptbs_averted_vals,
        }
    )

    # Pivot for heatmap
    heatmap_df_sorted = heatmap_df.sort_values("Efficacy", ascending=False)
    heatmap_pivot = heatmap_df_sorted.pivot(
        index="Efficacy", columns="Duration", values="PTBs Averted"
    )

    plt.figure(figsize=(8, 6))
    sns.heatmap(heatmap_pivot, annot=True, fmt=".0f", cmap="viridis")
    plt.title(
        f"PTBs Averted by LBP Duration and Efficacy ({tvec.values[0]}-{tvec.values[-1]})"
    )
    plt.xlabel("Duration of L. crispatus-dominance (months)")
    plt.ylabel("Effectiveness Establishing L. crispatus-dominance")
    plt.tight_layout()
    plt.savefig(
        f"figures/vmb_res_singlecohort_ptbs_averted_heatmap_{filestem}{today}.png",
        dpi=150,
    )
    plt.close()

    # Create DataFrame for heatmap
    heatmap_df = pd.DataFrame(
        {
            "Duration": durations,
            "Efficacy": efficacies,
            "% PTBs Averted": perc_ptbs_averted_vals,
        }
    )

    # Pivot for heatmap
    heatmap_df_sorted = heatmap_df.sort_values("Efficacy", ascending=False)
    heatmap_pivot = heatmap_df_sorted.pivot(
        index="Efficacy", columns="Duration", values="% PTBs Averted"
    )

    plt.figure(figsize=(8, 6))
    sns.heatmap(heatmap_pivot, annot=True, fmt=".0f", cmap="viridis")
    plt.title(
        f"% PTBs Averted by LBP Duration and Efficacy ({tvec.values[0]}-{tvec.values[-1]})"
    )
    plt.xlabel("Duration of L. crispatus-dominance (months)")
    plt.ylabel("Effectiveness Establishing L. crispatus-dominance")
    plt.tight_layout()
    plt.savefig(
        f"figures/vmb_res_singlecohort_perc_ptbs_averted_heatmap_{filestem}{today}.png",
        dpi=150,
    )
    plt.close()

    # Create DataFrame for heatmap
    heatmap_df = pd.DataFrame(
        {
            "Duration": durations,
            "Efficacy": efficacies,
            "HIV Infections Averted": hiv_infs_averted_vals,
        }
    )

    # Pivot for heatmap
    heatmap_df_sorted = heatmap_df.sort_values("Efficacy", ascending=False)
    heatmap_pivot = heatmap_df_sorted.pivot(
        index="Efficacy", columns="Duration", values="HIV Infections Averted"
    )

    plt.figure(figsize=(8, 6))
    sns.heatmap(heatmap_pivot, annot=True, fmt=".0f", cmap="viridis")
    plt.title(
        f"HIV Infections Averted by LBP Duration and Efficacy ({tvec.values[0]}-{tvec.values[2]})"
    )
    plt.xlabel("Duration of L. crispatus-dominance (months)")
    plt.ylabel("Effectiveness Establishing L. crispatus-dominance")
    plt.tight_layout()
    plt.savefig(
        f"figures/vmb_res_singlecohort_hiv_infections_averted_heatmap_{filestem}{today}.png",
        dpi=150,
    )
    plt.close()

    # Create DataFrame for heatmap
    heatmap_df = pd.DataFrame(
        {
            "Duration": durations,
            "Efficacy": efficacies,
            "% HIV Infections Averted": perc_hiv_infs_averted_vals,
        }
    )

    # Pivot for heatmap
    heatmap_df_sorted = heatmap_df.sort_values("Efficacy", ascending=False)
    heatmap_pivot = heatmap_df_sorted.pivot(
        index="Efficacy", columns="Duration", values="% HIV Infections Averted"
    )

    plt.figure(figsize=(8, 6))
    sns.heatmap(heatmap_pivot, annot=True, fmt=".2f", cmap="viridis")
    plt.title(
        f"Percent of HIV Infections Averted by LBP Duration and Efficacy ({tvec.values[0]}-{tvec.values[2]})"
    )
    plt.xlabel("Duration of L. crispatus-dominance (months)")
    plt.ylabel("Effectiveness Establishing L. crispatus-dominance")
    plt.tight_layout()
    plt.savefig(
        f"figures/vmb_res_singlecohort_perc_hiv_infections_averted_heatmap_{filestem}{today}.png",
        dpi=150,
    )
    plt.close()
    # Create figure with two rows and three columns
    fig, axes = plt.subplots(nrows=1, ncols=2, figsize=(18, 10))
    axes = axes.flatten()
    for i, (tx_name, simres) in enumerate(sims.items()):
        t_ind = sc.findfirst(simres.timevec, 2024)
        tvec = simres.timevec[t_ind:]
        ptbs = np.sum(simres.cohort_tracker_ptbs[t_ind:])
        deliveries = np.sum(simres.cohort_tracker_deliveries[t_ind:])
        ptb_prev = 100 * ptbs / deliveries
        axes[0].bar(i, ptbs, label=tx_name)
        axes[1].bar(i, ptb_prev)
        axes[0].text(
            i, ptbs + 0.01 * ptbs, f"{ptbs/1e3:.1f}K", ha="center", va="bottom"
        )
        axes[1].text(i, ptb_prev + 0.1, f"{ptb_prev:.1f}%", ha="center", va="bottom")

    axes[0].set_xticks(range(len(sims)))
    axes[0].set_xticklabels(
        [tx_name for tx_name, _ in sims.items()], rotation=45, ha="right"
    )
    axes[1].set_xticks(range(len(sims)))
    axes[1].set_xticklabels(
        [tx_name for tx_name, _ in sims.items()], rotation=45, ha="right"
    )

    axes[0].set_title("PTBs")
    axes[1].set_title("PTB Prevalence")

    axes[0].legend()
    plt.tight_layout()
    plt.savefig(f"figures/vmb_res_singlecohort_ptbs_{filestem}{today}.png", dpi=150)

    # Create figure with two rows and three columns
    fig, ax = plt.subplots(figsize=(18, 10))
    for i, (tx_name, simres) in enumerate(sims.items()):
        t_ind = sc.findfirst(simres.timevec, 2024)
        tvec = simres.timevec[t_ind:]
        ptbs = simres.cohort_tracker_ptbs[t_ind:]
        ptbs_rolling = pd.Series(ptbs).rolling(window=5, min_periods=1).mean()
        ax.plot(tvec, ptbs_rolling, label=tx_name)

    ax.set_xlabel("Year")
    ax.set_ylabel("Number of PTBs")

    ax.legend()
    plt.tight_layout()
    plt.savefig(f"figures/vmb_res_singlecohort_ptbs_ts_{filestem}{today}.png", dpi=150)

    return


if __name__ == "__main__":

    # TODO: oleic acid can either enhance p_response for LBP or duration of LBP

    do_run = False
    do_load = True
    today = "sep16"
    run_pregnant = False
    run_population = True
    run_single = True
    n_agents = 300e3

    calib_file = "southafrica_calib_BV_may29"
    sim = run_simple_sim(use_calib=True, calib_file=calib_file, n_agents=10e3)

    if do_run:
        calib_file = "southafrica_calib_BV_may29"

        if run_single:
            if run_pregnant:
                sims = run_single_pregnant_cohort_scenarios(
                    calib_file=calib_file, n_agents=n_agents
                )
                sc.saveobj(f"results/sims_single_year_pregnant_{today}.obj", sims)

            sims = run_single_cohort_scenarios(calib_file=calib_file, n_agents=n_agents)
            sc.saveobj(f"results/sims_single_year_{today}.obj", sims)

        if run_population:
            sims = run_population_scenarios(calib_file=calib_file, n_agents=n_agents)
            sc.saveobj(f"results/sims_population_{today}.obj", sims)
        # sims = run_hiv_sim(calib_file=calib_file, n_agents=50e3)
        # sc.saveobj(f"results/sens_{today}.obj", sims)

    elif do_load:
        if run_population:
            today = "sep1"
            sims = sc.loadobj(f"results/sims_population_{today}.obj")
            save_sim_results(sims, today)
            process_sim_results(sims, today=today)
        else:
            # filestem = "pregnant_"

            filestem = ""
            # today = "aug30_sweep"

            today = "sep16"
            filestem = "pregnant_"
            sims = sc.loadobj(f"results/sims_single_year_{filestem}{today}.obj")
            plot_cohort_sims(sims, today, filestem=filestem)

            today = "sep16"
            filestem = ""
            sims = sc.loadobj(f"results/sims_single_year_{filestem}{today}.obj")
            plot_cohort_sims(sims, today, filestem=filestem)

        # sims = sc.loadobj(f"results/sens_{today}.obj")
        # process_sim_results(sims, today=today)

    # for calib_date in ["may29"]:  # , 'may29']:
    #     calib_file = f"southafrica_calib_BV_{calib_date}"
    #     sims = run_sensitivity(calib_file=calib_file, n_agents=50e3)
    #     today = "aug27"
    #     sc.saveobj(f"results/sens_{today}.obj", sims)

    # calib_dates = ['may29', 'jun24']
    # for calib_date in ['jun24']:#, 'may29']:
    #     calib_file = f'southafrica_calib_BV_{calib_date}'
    #     sims = run_scenarios(calib_file=calib_file, n_agents=50e3)
    #     sc.saveobj(f"results/sims_{calib_file}.obj", sims)

    # for calib_date in ['jun24']:
    #     calib_file = f'southafrica_calib_BV_{calib_date}'
    #     sims = run_single_cohort_scenarios(calib_file=calib_file, n_agents=50e3)
    #     sc.saveobj(f"results/sims_single_year_{calib_file}.obj", sims)
