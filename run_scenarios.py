import sciris as sc
import starsim as ss
import stisim as sti
import pandas as pd
import numpy as np
from interventions import make_intvs, treat_BV, prevent_BV
from analyzers import cst_distribution
from pregnancy import Pregnancy  # rel_sus_ptb patch for bug
from connectors import hiv_bv # rel_sus rel_trans patch for bug
import matplotlib
matplotlib.use('Agg') 
import matplotlib.pyplot as plt
import math
from collections import defaultdict
import seaborn as sns
import matplotlib.lines as mlines
import matplotlib.patches as mpatches
time_units = dict(unit='month', dt=1)

def make_hiv(hiv_pars=None, time_units=None):
    """Make HIV arguments for sim"""
    hiv_pars = sc.mergedicts(
        dict(
            beta_m2f=ss.beta(0.045, "month"),
            beta_m2c=ss.beta(0.2, "month"),
            eff_condom=0.95,
            rel_init_prev=0.02, 
            dur_on_art=ss.lognorm_ex(ss.years(8), ss.years(5)),
            **time_units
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
            beta_m2f=ss.beta(0.011,"month"),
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
            **time_units
        ),
        pars,
    )
    vmb = sti.BV(pars=vmb_pars)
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
    pregnancy = Pregnancy(fertility_rate=fertility_data, **time_units)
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
    
    nw_pars_clean = {k.replace("nw_", ""): v for k, v in nw_pars.items() if k.startswith("nw_")}

    sexual = sti.StructuredSexual(
        pars=nw_pars_clean,
        condom_data=pd.read_csv(f"data/condom_use.csv"),
        **time_units
    )
    maternal = ss.MaternalNet( **time_units)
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
        connector = hiv_bv(hiv_module=hiv, bv_module=vmb, pars=connector_pars, **time_units)
        connectors.append(connector)

    ####################################################################################################################
    # Interventions and analyzers
    ####################################################################################################################
    if hiv_enabled:
        intvs = make_intvs(mtz_pars=mtz_pars, art_coverage=art_coverage, time_units=time_units)
    else:
        intvs = [treat_BV(name="Default_Treatment", 
                         pars=sc.mergedicts(dict(stop_year=2024), mtz_pars), **time_units)]
        
    analyzer = [cst_distribution()]

    sim_args.update(dict(
        people=ppl,
        demographics=demographics,
        diseases=diseases,
        networks=networks,
        connectors=connectors,
        analyzers=analyzer,
        interventions=intvs,
    ))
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
            hiv_pars["beta_m2f"] = ss.beta(v, "month")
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
            elif key == 'beta_m2f':
                vmb_pars[key] = ss.beta(v, "month")
            else:
                vmb_pars[key] = v
        elif k.startswith("mtz_"):
            mtz_pars["responders"]['stable_cst4'] = v

    if p_cst_change:
        vmb_pars["p_cst_change"] = p_cst_change

    if cst1 is not None:
        cst3 = 0.7 * (1 - cst1)
        cst4 = 1 - cst1 - cst3
        vmb_pars["stable_cst_distribution"] = ss.choice( [1, 3, 4], p=[cst1, cst3, cst4])

    return dict(hiv_pars=hiv_pars, nw_pars=nw_pars, vmb_pars=vmb_pars, connector_pars=connector_pars, mtz_pars=mtz_pars)

def bv_cases_scenarios_v2(use_calib=True, calib_file=None, n_agents=10e3):
    if use_calib:
        if calib_file is None:
            calib_file = 'southafrica_calib_BV_may29'
            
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
    
    oleic_eligibility_general = lambda sim: sim.diseases.bv._get_uids(upper_age=50)
    oleic_eligibility_lbp = lambda sim: sim.interventions['LBP Treatment'].just_treated 
    oleic_eligibility_mtz = lambda sim: sim.interventions['MTZ Treatment'].just_treated 
    
    # Define interventions
    mtz = treat_BV(
        pars=sc.mergedicts(sc.objdict(start_year=2024), mtz_pars),
        name="MTZ Treatment",
    )
    
    lbp = treat_BV(
        pars=sc.mergedicts(sc.objdict(start_year=2024,
                        durable_cst1_change=True), mtz_pars),
        name="LBP Treatment",
    )
    
    oleic_with_lbp = prevent_BV(
        pars=sc.objdict(start_year=2024,
                        p_seek_care=ss.bernoulli(p=0.95)),
        eligibility=oleic_eligibility_lbp,
        name="Oleic Acid with LBP Treatment",
    )
    
    oleic_with_mtz = prevent_BV(
        pars=sc.objdict(start_year=2024,
                        p_seek_care=ss.bernoulli(p=0.95)),
        eligibility=oleic_eligibility_mtz,
        name="Oleic Acid with MTZ Treatment",
    )
        
    oleic_prenatal = prevent_BV(
        pars=sc.objdict(start_year=2024, 
                        p_seek_care=ss.bernoulli(p=0.9)),
        eligibility=oleic_eligibility_prenatal,
        name="Oleic Acid Prenatal Prevention",
    )
    
    oleic_general = prevent_BV(
        pars=sc.objdict(start_year=2024, 
                        p_seek_care=ss.bernoulli(p=0.25)),
        eligibility=oleic_eligibility_general,
        name="Oleic Acid General Prevention",
    )
    

    duration = [6, 100]  # Only used for LBP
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
        lbp_copy.pars["baseline_dur_stable_cst_change"] = ss.dur(dur, "month")
        sim_args_copy = sc.dcp(sim_args)
        sim_args_copy["interventions"] += [lbp_copy]
        sim = ss.Sim(**sim_args_copy)
        sim.label = f"LBP - Duration {dur}"
        sims.append(sim)
        
    
    # Now Oleic Acid with MTZ
    sim_args_copy = sc.dcp(sim_args)
    sim_args_copy["interventions"] += [mtz, oleic_with_mtz]#, oleic_prenatal, oleic_general]
    sim = ss.Sim(**sim_args_copy)
    sim.label = f"MTZ SOC - Oleic Acid w/ Tx"
    sims.append(sim)
    # sim.run()
    
    
    # Now Oleic Acid with LBP
    for dur in duration:
        lbp_copy = sc.dcp(lbp)
        lbp_copy.pars["baseline_dur_stable_cst_change"] = ss.dur(dur, "month")
        sim_args_copy = sc.dcp(sim_args)
        sim_args_copy["interventions"] += [lbp_copy, oleic_with_lbp]#, oleic_prenatal, oleic_general]
        sim = ss.Sim(**sim_args_copy)
        sim.label = f"LBP - Duration {dur} - Oleic Acid w/ Tx"
        sims.append(sim)
        # sim.run()
    
     # Now Oleic Acid with MTZ and Prophylactically
    sim_args_copy = sc.dcp(sim_args)
    sim_args_copy["interventions"] += [mtz, oleic_with_mtz, oleic_prenatal, oleic_general]
    sim = ss.Sim(**sim_args_copy)
    sim.label = f"MTZ SOC - Oleic Acid w/ Tx and Px"
    sims.append(sim)
    # sim.run()
    
    
    # Now Oleic Acid with LBP and Prophylactically
    for dur in duration:
        lbp_copy = sc.dcp(lbp)
        lbp_copy.pars["baseline_dur_stable_cst_change"] = ss.dur(dur, "month")
        sim_args_copy = sc.dcp(sim_args)
        sim_args_copy["interventions"] += [lbp_copy, oleic_with_lbp, oleic_prenatal, oleic_general]
        sim = ss.Sim(**sim_args_copy)
        sim.label = f"LBP - Duration {dur} - Oleic Acid w/ Tx and Px"
        sims.append(sim)
        
    
    ss.parallel(sims)
    for sim in sims:
        label_parts = sim.label.split(" - ")
        tx_name = label_parts[0]
        if 'LBP' in tx_name:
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
        
        
        simulations[(tx_name, dur, px_name)] = sim.to_df(resample='year', use_years=True, sep='_')  # Export results aggregated annually for comparability with data
    return simulations
    
def bv_cases_scenarios(use_calib=True):
    if use_calib:
        calib = sc.loadobj("results/southafrica_calib_BV_may29.obj")
        calib_pars = load_calib_pars(calib, i=0)
        vmb_pars = calib_pars["vmb_pars"]
        nw_pars = calib_pars["nw_pars"]
    else:
        vmb_pars = None

    # Define eligibility criteria
    asymptomatic_eligibility = lambda sim: (
        ~sim.diseases.bv.on_tx & sim.diseases.bv.cst4
    ).uids

    # Define interventions
    mtz = treat_BV(
        pars=sc.objdict(start_year=2024,
                        # HGT_decay=5,
                        ),
        name="MTZ Treatment",
    )
    lbp = treat_BV(
        pars=sc.objdict(start_year=2024, 
                        # HGT_decay=0, 
                        durable_cst1_change=True),
        name="LBP Treatment",
    )

    duration = [12, 100]  # Only used for LBP
    interventions = [mtz, lbp]
    eligibility_types = ["syndromic", "asymptomatic"]
    simulations = {}

    # Create sim base
    sim_args = make_sim_components(
        n_agents=2000,
        start=1990,
        stop=2030,
        vmb_pars=vmb_pars,
        nw_pars=nw_pars,
        hiv_enabled=False,
    )

    sims = sc.autolist()
    for intv in interventions:
        for eligibility_type in eligibility_types:
            intv_copy = sc.dcp(intv)

            # Update eligibility if asymptomatic
            if eligibility_type == "asymptomatic":
                intv_copy.eligibility = asymptomatic_eligibility

            if "LBP" in intv.name:
                for dur in duration:
                    intv_copy.pars["baseline_dur_stable_cst_change"] = ss.dur(dur, "month")
                    sim_args_copy = sc.dcp(sim_args)
                    sim_args_copy["interventions"] += [intv_copy]
                    sim = ss.Sim(**sim_args_copy)
                    sim.label = f"{intv.name} - {eligibility_type} - Duration {dur}"
                    sims.append(sim)
                    # sim.run()
                    # simulations[(intv.name, eligibility_type, dur)] = sim
            else:
                # No duration loop for MTZ
                sim_args_copy = sc.dcp(sim_args)
                sim_args_copy["interventions"] += [intv_copy]
                sim = ss.Sim(**sim_args_copy)
                sim.label = f"{intv.name} - {eligibility_type}"
                sims.append(sim)
                # sim.run()
                # simulations[(intv.name, eligibility_type, None)] = sim
    ss.parallel(sims)
    for sim in sims:
        label_parts = sim.label.split(" - ")
        intv_name = label_parts[0]
        eligibility = label_parts[1]
        dur = label_parts[2] if len(label_parts) > 2 else None
        simulations[(intv_name, eligibility, dur)] = sim.to_df(resample='year', use_years=True, sep='_')  # Export results aggregated annually for comparability with data
    return simulations

def pregnancy_prenatal_scenario(use_calib=True):
    if use_calib:
        calib = sc.loadobj("results/southafrica_calib_BV_may29.obj")
        calib_pars = load_calib_pars(calib, i=0)
        vmb_pars = calib_pars["vmb_pars"]
        nw_pars = calib_pars["nw_pars"]
    else:
        vmb_pars = None

    # Define eligibility criteria
    pregnancy_eligibility = lambda sim: (
        (sim.demographics.pregnancy.ti_pregnant == sim.ti)
        # ~sim.diseases.bv.on_tx & (sim.demographics.pregnancy.ti_pregnant == sim.ti)
        ).uids

    # treatments
    mtz_prenatal= treat_BV(
                pars=sc.objdict(start_year=2024),
                eligibility= pregnancy_eligibility,
                name="MTZ Pre-natal Treatment",
            )
    lbp_prenatal = treat_BV(
                pars=sc.objdict(start_year=2024,
                                durable_cst1_change=True),
                eligibility= pregnancy_eligibility,
                name="LBP Pre-natal Treatment",
            )
    mtz_syndromic = treat_BV(
                pars=sc.objdict(start_year=2024),
                name="MTZ Syndromic Treatment",
            )
    lbp_syndromic = treat_BV(
            pars=sc.objdict(start_year=2024,
                            durable_cst1_change=True),
            name="LBP Syndromic Treatment",
        )

    # Define clusters, coverage, and duration
    duration = [12, 100]  # months for LBP treatment
    interventions = [mtz_syndromic, lbp_syndromic]
    pregnancy = ["not_pregnant", "pregnant"]
    simulations = {}

    # Create sim base
    sim_args = make_sim_components(
        n_agents=2e4,
        start=1990,
        stop=2030,
        vmb_pars=vmb_pars,
        hiv_enabled=False,
        nw_pars=nw_pars,
    )
    sims = sc.autolist()
    for intv in interventions:
        for preg in pregnancy:
            if "LBP" in intv.name:
                for dur in duration:
                    intv.pars["baseline_dur_stable_cst_change"] = ss.dur(dur, "month")
                    intvs = [intv]
                    if preg == "pregnant":
                        lbp_prenatal_copy = sc.dcp(lbp_prenatal)  # We mutate its .pars
                        lbp_prenatal_copy.pars["baseline_dur_stable_cst_change"] = ss.dur(dur, "month")
                        intvs.append(lbp_prenatal_copy)

                    sim_args_copy = sc.dcp(sim_args)  # Always safe to copy this for interventions
                    sim_args_copy["interventions"] += intvs
                    sim = ss.Sim(**sim_args_copy)
                    sim.label = f"{intv.name} - {preg} - Duration {dur}"
                    sims.append(sim)
                    # sim.run()
                    # simulations[(intv.name, preg, dur)] = sim
            else:
                intvs = [intv]
                if preg == "pregnant":
                    mtz_prenatal_copy = sc.dcp(mtz_prenatal)  # Mutating .pars here is common
                    intvs.append(mtz_prenatal_copy)

                sim_args_copy = sc.dcp(sim_args)
                sim_args_copy["interventions"] += intvs
                sim = ss.Sim(**sim_args_copy)
                sim.label = f"{intv.name} - {preg}"
                sims.append(sim)
                # sim.run()
                # simulations[(intv.name, preg, None)] = sim
    
    ss.parallel(sims)
    for sim in sims:
        results = sim.to_df(resample='year', use_years=True, sep='_')  # Export results aggregated annually for comparability with data
        simulations[(sim.label.split(" - ")[0], sim.label.split(" - ")[1], sim.label.split(" - ")[2] if len(sim.label.split(" - ")) > 2 else None)] = results
    
    return simulations

def hiv_scenario(use_calib=True):
    """Run a scenario for HIV interventions"""
    if use_calib:
        calib = sc.loadobj("results/southafrica_calib_BV_may29.obj")
        calib_pars = load_calib_pars(calib, i=0)
        vmb_pars = calib_pars["vmb_pars"]
        hiv_pars = calib_pars["hiv_pars"]
        nw_pars = calib_pars["nw_pars"]
        connector_pars = calib_pars["connector_pars"]
    else:
        vmb_pars, hiv_pars, nw_pars, connector_pars = None, None, None, None

    # Define eligibility criteria
    asymptomatic_eligibility = lambda sim: (sim.diseases.bv.cst4 & (~sim.diseases.bv.on_tx)
                                    ).uids
    mtz = treat_BV(
                pars=sc.objdict(start_year=2024,
                                # HGT_decay=10
                                ),
                name="MTZ Treatment"
            )
    lbp = treat_BV(
                pars=sc.objdict(start_year=2024,
                                # HGT_decay=0,
                                durable_cst1_change=True),
                name="LBP Treatment",
            )
    
    art_coverage = [0.0, 0.9]
    interventions = [mtz, lbp]
    durations = [3, 12]  # Only used for LBP
    eligibility_types = ['syndromic', 'cst4']

    sims = sc.autolist()
    simulations = {}
    for art in art_coverage:
        sim_args = make_sim_components(
            n_agents=2e4,
            start=1990,
            stop=2030,
            vmb_pars=vmb_pars,
            hiv_pars=hiv_pars,
            nw_pars=nw_pars,
            connector_pars=connector_pars,
            hiv_enabled=True,
            art_coverage=art,
        )
        for intv in interventions:
            for eligibility_type in eligibility_types:
                intv_copy = sc.dcp(intv)
                # Update eligibility if asymptomatic
                if eligibility_type == "cst4":
                    intv_copy.eligibility = asymptomatic_eligibility
            if "LBP" in intv.name:
                for dur in durations:
                    intv_copy.pars["baseline_dur_stable_cst_change"] = ss.dur(dur, "month")
                    sim_args_copy = sc.dcp(sim_args)
                    sim_args_copy["interventions"].append(intv_copy)
                    sim = ss.Sim(**sim_args_copy)
                    sim.label = f"ART {art} - LBP - {eligibility_type} - Dur {dur}"
                    sims.append(sim)
                    # sim.run()
                    # simulations[("LBP", eligibility_type, art, dur)] = sim
            else:
                # MTZ gets no duration loop
                sim_args_copy = sc.dcp(sim_args)
                sim_args_copy["interventions"].append(intv_copy)
                sim = ss.Sim(**sim_args_copy)
                sim.label = f"ART {art} - MTZ - {eligibility_type}"
                sims.append(sim)
                # sim.run()
                    # simulations[("MTZ", eligibility_type, art, None)] = sim
    
    ss.parallel(sims)
    for sim in sims:
        label_parts = sim.label.split(" - ")
        intv_name = label_parts[1]
        eligibility = label_parts[2]
        art_coverage = float(label_parts[0].split(" ")[1])
        dur = label_parts[3] if len(label_parts) > 3 else None
        simulations[(intv_name, eligibility, art_coverage, dur)] = sim.to_df(resample='year', use_years=True, sep='_')  # Export results aggregated annually for comparability with data
    
    return simulations

def plot_ptbs(do_run=True, do_save=True, start_year=2025, end_year=2026):
    if do_run:
        sims = pregnancy_prenatal_scenario()
        if do_save:
            sc.saveobj("results/pretermbirth_sims.obj", sims)
    else:
        sims = sc.loadobj("results/pretermbirth_sims.obj")

    rows = []

    for (intv_name, preg, dur), sim in sims.items():
        yearvec = sim.timevec
        t_start = sc.findfirst(yearvec, start_year)
        t_end = sc.findlast(yearvec, end_year)
        ptbs = np.sum(sim.pregnancy_ptbs[t_start:t_end + 1])
        print(f"PTBs for {intv_name} ({preg}, {dur}): {ptbs}")
        
        rows.append(dict(
            eligibility=preg,
            intervention=intv_name,
            duration=dur.replace("Duration ", "") if dur else None,
            ptbs=ptbs,
        ))

    df = pd.DataFrame(rows)

     # Label for color
    df["label"] = df.apply(
        lambda row: f"{row['intervention'].replace('Syndromic Treatment', '').strip()} {int(row['duration'])}m"
        if pd.notnull(row['duration'])
        else row['intervention'].replace('Syndromic Treatment', '').strip(),
        axis=1
    )

    # Rename eligibility categories for x-axis
    df["eligibility"] = df["eligibility"].map({
        "not_pregnant": "Syndromic",
        "pregnant": "Prenatal"
    })

    # Plot
    plt.figure(figsize=(10, 6))
    sns.barplot(data=df, x="eligibility", y="ptbs", hue="label", palette="Set2")
    plt.ylabel("Preterm Births (2025–2026)")
    plt.xlabel(None)
    plt.legend(title="Treatment", bbox_to_anchor=(1.05, 1), loc="upper left")
    plt.tight_layout()

    if do_save:
        plt.savefig("figures/ptbs.png", dpi=150)
    
    return

def plot_bv_cases_v2(do_run=True, do_save=True, start_year=2025, end_year=2040, calib_file=None, n_agents=10e3):
    if do_run:
        sims = bv_cases_scenarios_v2(calib_file=calib_file, n_agents=n_agents)
        if do_save:
            sc.saveobj(f"results/sim_{calib_file}.obj", sims)
    else:
        sims = sc.loadobj(f"results/sims_{calib_file}.obj")
    
    rows = []
    
    fig, axes = plt.subplots(ncols=2, figsize=(10, 6), sharey=True)
    sim = sims[("MTZ SOC", None, None)]
    axes[1].plot(sim.timevec, sim.cst_distribution_stablecst1_prevalence_cst4, label="Stable CST1")
    axes[1].plot(sim.timevec, sim.cst_distribution_stablecst3_prevalence_cst4, label="Stable CST3")
    axes[1].plot(sim.timevec, sim.cst_distribution_stablecst4_prevalence_cst4, label="Stable CST4")
    axes[1].set_title("CST 4")
    axes[0].plot(sim.timevec, sim.cst_distribution_stablecst1_prevalence_cst3, label="Stable CST1")
    axes[0].plot(sim.timevec, sim.cst_distribution_stablecst3_prevalence_cst3, label="Stable CST3")
    axes[0].plot(sim.timevec, sim.cst_distribution_stablecst4_prevalence_cst3, label="Stable CST4")
    axes[0].set_title("CST 3")
    axes[0].legend(title=f"Stable CST Type", loc="upper left")
    fig.suptitle(calib_file)
    plt.savefig(f"figures/cst_type_dist_{calib_file}.png", dpi=150)

    fig, ax = plt.subplots(figsize=(10, 6))
    sim = sims[("MTZ SOC", None, None)]
    ax.plot(sim.timevec, sim.bv_new_infections, label="Total new BV infections")
    ax.plot(sim.timevec, sim.bv_new_sexually_acquired_infections, label="New sexually-acquired BV infections")
    ax.legend(title=f"Infection type", loc="upper left")
    fig.suptitle(calib_file)
    plt.savefig(f"figures/BV_infection_type_{calib_file}.png", dpi=150)

    fig, axes = plt.subplots(ncols=3, figsize=(10, 6), sharey=True)

    for (tx_name, dur, px_name), sim in sims.items():
        label =  f'{tx_name} {dur.strip('Duration ')+'m' if dur is not None else ''}{', ' + px_name if px_name is not None else ''}' 
        axes[0].plot(sim.timevec[30:], sim.bv_cst1_prevalence[30:], label=label)
        axes[1].plot(sim.timevec[30:], sim.bv_cst3_prevalence[30:], label=label)#, label=f"{tx_name} ({dur}, {px_name})")
        axes[2].plot(sim.timevec[30:], sim.bv_cst4_prevalence[30:], label=label)#, label=f"{tx_name} ({dur}, {px_name})")
        yearvec = sim.timevec
        t_start = sc.findfirst(yearvec, start_year)
        t_end = sc.findlast(yearvec, end_year)
        bv_cases = np.sum(sim.bv_new_infections[t_start:t_end])
        treated = np.sum(sim.bv_new_treated[t_start:t_end])
        ptbs = np.sum(sim.pregnancy_ptbs[t_start:t_end])

        rows.append(dict(
            tx=tx_name,
            duration=dur.replace("Duration ", "") if dur else None,
            px=px_name if px_name else "No Oleic Acid",
            bv_cases=bv_cases,
            new_treatments=treated,
            ptbs=ptbs,
        ))
    
    axes[2].legend(title="Intervention", loc="upper right", ncols=3)
    # axes[1].set_xlabel("Year")
    axes[0].set_ylabel("Prevalence")
    axes[0].set_title("CST1")
    axes[1].set_title("CST3")
    axes[2].set_title("CST4")
    for ax in axes:
        ax.set_xlabel("Year")
        ax.set_ylim(0, 1)
        sc.SIticks(ax)
    plt.savefig(f"figures/cst_prev_ts_{calib_file}.png", dpi=150)

    fig, ax = plt.subplots(figsize=(10, 6))
    for (tx_name, dur, px_name), sim in sims.items():
        label =  f'{tx_name} {dur.strip('Duration ')+'m' if dur is not None else ''}{', ' + px_name if px_name is not None else ''}' 
        ax.plot(sim.timevec[20:-1], sim.pregnancy_ptbs[20:-1], label=label)
    ax.legend(title="Intervention", loc="upper right", ncols=3)
    ax.set_xlabel("Year")
    ax.set_ylabel("Total PTBs")
    ax.set_ylim(top=22e3)
    sc.SIticks(ax)
    plt.savefig(f"figures/ptbs_ts_{calib_file}.png", dpi=150)
    
    df = pd.DataFrame(rows)

    df["label"] = df.apply(
        lambda row: f"{row['tx'].replace('Treatment', '').strip()} {int(row['duration'])}m"
        if pd.notnull(row['duration'])
        else row['tx'].replace('Treatment', '').strip(),
        axis=1
    )

    # Plot
    plt.figure(figsize=(10, 6))
    sns.barplot(data=df, x="px", y="bv_cases", hue="label", palette="Set2")
    plt.ylabel(f"New BV Cases ({start_year}–{end_year})")
    plt.xlabel(None)
    plt.legend(title="Treatment", bbox_to_anchor=(1.05, 1), loc="upper left")
    plt.tight_layout()

    if do_save:
        plt.savefig(f"figures/bv_cases_{calib_file}.png", dpi=150)
        
    plt.figure(figsize=(10, 6))
    sns.barplot(data=df, x="px", y="ptbs", hue="label", palette="Set2")
    plt.ylabel(f"Total PTBs ({start_year}–{end_year})")
    plt.xlabel(None)
    plt.legend(title="Treatment", bbox_to_anchor=(1.05, 1), loc="upper left")
    plt.tight_layout()

    if do_save:
        plt.savefig(f"figures/ptbs_{calib_file}.png", dpi=150)
        
    print('iamhere')
    
def plot_bv_cases(do_run=True, do_save=True, start_year=2025, end_year=2026):
    if do_run:
        sims = bv_cases_scenarios()
        if do_save:
            sc.saveobj("results/bv_cases_sims.obj", sims)
    else:
        sims = sc.loadobj("results/bv_cases_sims.obj")

    rows = []
    
    fig, ax = plt.subplots(figsize=(10, 6))

    for (intv_name, elig, dur), sim in sims.items():
        ax.plot(sim.timevec[20:], sim.bv_new_treated[20:], label=f"{intv_name} ({elig}, {dur})")
        yearvec = sim.timevec
        t_start = sc.findfirst(yearvec, start_year)
        t_end = sc.findlast(yearvec, end_year)
        bv_cases_2026 = sim.bv_n_infected[t_end + 1]
        bv_cases = np.sum(sim.bv_new_infections[t_start:t_end + 1])
        treated = np.sum(sim.bv_new_treated[t_start:t_end + 1])
        bv_prevalence = sim.bv_prevalence[t_end+1]
        print(f"BV prevalence for {intv_name} ({elig}, {dur}): {bv_prevalence}")
        print(f"Number of new treatments for {intv_name} ({elig}, {dur}): {treated}")
        print(f"BV cases for {intv_name} ({elig}, {dur}): {bv_cases}")
        print(f'BV cases in 2026 for {intv_name} ({elig}, {dur}): {bv_cases_2026}')
        rows.append(dict(
            eligibility=elig,
            intervention=intv_name,
            duration=dur.replace("Duration ", "") if dur else None,
            bv_cases=bv_cases,
            new_treatments=treated,
            bv_prevalence=bv_prevalence,
            bv_cases_2026=bv_cases_2026
        ))
    
    ax.legend(title="Intervention", loc="upper left")
    ax.set_xlabel("Year")
    ax.set_ylabel("New BV Cases Over Time")
    plt.savefig("figures/bv_cases_ts.png", dpi=150)

    df = pd.DataFrame(rows)

    df["label"] = df.apply(
        lambda row: f"{row['intervention'].replace('Treatment', '').strip()} {int(row['duration'])}m"
        if pd.notnull(row['duration'])
        else row['intervention'].replace('Treatment', '').strip(),
        axis=1
    )

    df["eligibility"] = df["eligibility"].map({
        "syndromic": "Syndromic",
        "asymptomatic": "Syndromic + Asymptomatic"
    })

    # Plot
    plt.figure(figsize=(10, 6))
    sns.barplot(data=df, x="eligibility", y="bv_cases", hue="label", palette="Set2")
    plt.ylabel("New BV Cases (2025–2026)")
    plt.xlabel(None)
    plt.legend(title="Treatment", bbox_to_anchor=(1.05, 1), loc="upper left")
    plt.tight_layout()

    if do_save:
        plt.savefig("figures/bv_cases.png", dpi=150)
        
        # Plot
    plt.figure(figsize=(10, 6))
    sns.barplot(data=df, x="eligibility", y="new_treatments", hue="label", palette="Set2")
    plt.ylabel("New BV treatments (2025–2026)")
    plt.xlabel(None)
    plt.legend(title="Treatment", bbox_to_anchor=(1.05, 1), loc="upper left")
    plt.tight_layout()

    if do_save:
        plt.savefig("figures/bv_treatments.png", dpi=150)
    
    plt.figure(figsize=(10, 6))
    sns.barplot(data=df, x="eligibility", y="bv_prevalence", hue="label", palette="Set2")
    plt.ylabel("BV prevalence (2026)")
    plt.xlabel(None)
    plt.legend(title="Treatment", bbox_to_anchor=(1.05, 1), loc="upper left")
    plt.tight_layout()

    if do_save:
        plt.savefig("figures/bv_prevalence.png", dpi=150)
    
    return

def plot_hiv_scenarios(do_run=True, do_save=True, start_year=2025, end_year=2030):
    if do_run:
        sims = hiv_scenario()
        if do_save:
            sc.saveobj("results/hiv_scenarios.obj", sims)
    else:
        sims = sc.loadobj("results/hiv_scenarios.obj")

    rows = []
    for (intv, eligibility, art, dur), sim in sims.items():
        yearvec = sim.timevec
        t_start = sc.findfirst(yearvec, start_year)
        t_end = sc.findlast(yearvec, end_year)
        infections = np.sum(sim.hiv_new_infections[t_start:t_end + 1])
        rows.append(dict(
            art_coverage=art,
            intervention=intv,
            eligibility=eligibility,
            duration=dur.replace("Dur ", "") if dur else None,
            new_infections=infections
        ))
    df = pd.DataFrame(rows)

    # Format labels for hue
    df["label"] = df.apply(
        lambda row: f"{row['intervention']} {row['eligibility']}" +
                    (f" {int(row['duration'])}m" if pd.notnull(row['duration']) else ""),
        axis=1
    )

    # Convert ART coverage to readable %
    df["ART Coverage"] = df["art_coverage"].map({0.0: "0%", 0.9: "90%"})

    # Plot
    plt.figure(figsize=(10, 6))
    sns.barplot(data=df, x="ART Coverage", y="new_infections", hue="label", palette="Set2")

    plt.title("New HIV Infections (2025–2030) by ART Coverage")
    plt.ylabel("New HIV Infections")
    plt.xlabel("ART Coverage")
    plt.legend(title="Treatment + Eligibility", bbox_to_anchor=(1.05, 1), loc="upper left")
    plt.tight_layout()

    if do_save:
        plt.savefig("figures/hiv_new_infections_by_art.png", dpi=150)

    plt.show()


if __name__ == "__main__":
    # plot_ptbs(do_run=True)
    # plot_bv_cases(do_run=False)
    # sims = bv_cases_scenarios_v2(calib_file='southafrica_calib_BV_may29', n_agents=10e3)
    # sc.saveobj("results/bv_cases_sims_v2.obj", sims)
    
    plot_bv_cases_v2(do_run=False, calib_file='southafrica_calib_BV_may29')
    
    # plot_bv_cases_v2(do_run=True, calib_file='southafrica_calib_BV_jun24')
    # plot_bv_cases_v2(do_run=True, calib_file='southafrica_calib_BV_jun23')
    
    # plot_hiv_scenarios(do_run=True)
    
    
    