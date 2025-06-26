import sciris as sc
import starsim as ss
import stisim as sti
import pandas as pd
import numpy as np
from interventions import make_intvs, treat_BV, prevent_BV
from analyzers import cst_distribution, cohort_tracker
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
        
    analyzer = [cst_distribution(), cohort_tracker()]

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

def run_scenarios(use_calib=True, calib_file=None, stop_year=None, n_agents=10e3):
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
    
    oleic_eligibility_lbp = lambda sim: sim.interventions['LBP Treatment'].just_treated 
    oleic_eligibility_mtz = lambda sim: sim.interventions['MTZ Treatment'].just_treated 
    
    # Define interventions
    mtz = treat_BV(
        pars=sc.mergedicts(sc.objdict(start_year=2024, stop_year=stop_year), mtz_pars),
        name="MTZ Treatment",
    )
    
    lbp = treat_BV(
        pars=sc.mergedicts(sc.objdict(start_year=2024, stop_year=stop_year,
                        durable_cst1_change=True), mtz_pars),
        name="LBP Treatment",
    )
    
    oleic_with_lbp = prevent_BV(
        pars=sc.objdict(start_year=2024, stop_year=(stop_year+1 if stop_year is not None else stop_year),
                        p_seek_care=ss.bernoulli(p=0.95)),
        eligibility=oleic_eligibility_lbp,
        name="Oleic Acid with LBP Treatment",
    )
    
    oleic_with_mtz = prevent_BV(
        pars=sc.objdict(start_year=2024, stop_year=(stop_year+1 if stop_year is not None else stop_year),
                        p_seek_care=ss.bernoulli(p=0.95)),
        eligibility=oleic_eligibility_mtz,
        name="Oleic Acid with MTZ Treatment",
    )
        
    oleic_prenatal = prevent_BV(
        pars=sc.objdict(start_year=2024, stop_year=stop_year,
                        p_seek_care=ss.bernoulli(p=0.9)),
        eligibility=oleic_eligibility_prenatal,
        name="Oleic Acid Prenatal Prevention",
    )
    

    duration = [6, 24]  # Only used for LBP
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
        # sim.run()
        
    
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
    sim_args_copy["interventions"] += [mtz, oleic_with_mtz, oleic_prenatal]
    sim = ss.Sim(**sim_args_copy)
    sim.label = f"MTZ SOC - Oleic Acid w/ Tx and Px"
    sims.append(sim)
    # sim.run()
    
    
    # Now Oleic Acid with LBP and Prophylactically
    for dur in duration:
        lbp_copy = sc.dcp(lbp)
        lbp_copy.pars["baseline_dur_stable_cst_change"] = ss.dur(dur, "month")
        sim_args_copy = sc.dcp(sim_args)
        sim_args_copy["interventions"] += [lbp_copy, oleic_with_lbp, oleic_prenatal]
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

def run_single_cohort_scenarios(use_calib=True, calib_file=None, n_agents=10e3):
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
    
    oleic_eligibility_lbp = lambda sim: sim.interventions['LBP Treatment'].just_treated 
    oleic_eligibility_mtz = lambda sim: sim.interventions['MTZ Treatment'].just_treated 
    
    # Define interventions
    placebo_syndromic = treat_BV(
        pars=sc.objdict(start_year=2024, stop_year=2024,
                        tx_effectiveness=0.0),
        name="Placebo Syndromic Treatment",
    )
    
    placebo_prenatal = prevent_BV(
        pars=sc.objdict(start_year=2024, stop_year=2024,
                        p_tx_effectiveness=ss.bernoulli(p=0.0),
                        p_seek_care=ss.bernoulli(p=0.9)),
        eligibility=oleic_eligibility_prenatal,
        name="Placebo Prenatal Prevention",
    )
    mtz = treat_BV(
        pars=sc.mergedicts(sc.objdict(start_year=2024, stop_year=2024), mtz_pars),
        name="MTZ Treatment",
    )
    
    lbp = treat_BV(
        pars=sc.mergedicts(sc.objdict(start_year=2024, stop_year=2024,
                        durable_cst1_change=True), mtz_pars),
        name="LBP Treatment",
    )
    
    oleic_with_lbp = prevent_BV(
        pars=sc.objdict(start_year=2024, stop_year=2025,
                        p_seek_care=ss.bernoulli(p=0.95)),
        eligibility=oleic_eligibility_lbp,
        name="Oleic Acid with LBP Treatment",
    )
    
    oleic_with_mtz = prevent_BV(
        pars=sc.objdict(start_year=2024, stop_year=2025,
                        p_seek_care=ss.bernoulli(p=0.95)),
        eligibility=oleic_eligibility_mtz,
        name="Oleic Acid with MTZ Treatment",
    )
        
    oleic_prenatal = prevent_BV(
        pars=sc.objdict(start_year=2024, stop_year=2024,
                        p_seek_care=ss.bernoulli(p=0.9)),
        eligibility=oleic_eligibility_prenatal,
        name="Oleic Acid Prenatal Prevention",
    )
    

    duration = [6, 24]  # Only used for LBP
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
        # sim.run()
        
    # Now Oleic Acid with MTZ
    sim_args_copy = sc.dcp(sim_args)
    sim_args_copy["interventions"] += [mtz, oleic_with_mtz]
    sim = ss.Sim(**sim_args_copy)
    sim.label = f"MTZ SOC - Oleic Acid w/ Tx"
    sims.append(sim)
    # sim.run()
    
    # Now Oleic Acid with LBP
    for dur in duration:
        lbp_copy = sc.dcp(lbp)
        lbp_copy.pars["baseline_dur_stable_cst_change"] = ss.dur(dur, "month")
        sim_args_copy = sc.dcp(sim_args)
        sim_args_copy["interventions"] += [lbp_copy, oleic_with_lbp]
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
        lbp_copy.pars["baseline_dur_stable_cst_change"] = ss.dur(dur, "month")
        sim_args_copy = sc.dcp(sim_args)
        sim_args_copy["interventions"] += [lbp_copy, oleic_with_lbp, oleic_prenatal]
        sim = ss.Sim(**sim_args_copy)
        sim.label = f"LBP - Duration {dur} - Oleic Acid w/ Tx and Px"
        sims.append(sim)
    
    # Now Placebo Syndromic
    sim_args_copy = sc.dcp(sim_args)
    sim_args_copy["interventions"] += [placebo_syndromic]
    sim = ss.Sim(**sim_args_copy)
    sim.label = f"Placebo"
    sims.append(sim)
    
    # Now Placebo Syndromic w/ Oleic Acid
    sim_args_copy = sc.dcp(sim_args)
    sim_args_copy["interventions"] += [placebo_syndromic, placebo_prenatal]
    sim = ss.Sim(**sim_args_copy)
    sim.label = f"Placebo - Placebo Tx/Px"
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


def run_sensitivity(use_calib=True, calib_file=None, n_agents=10e3):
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
    
    oleic_eligibility_lbp = lambda sim: sim.interventions['LBP Treatment'].just_treated 
    oleic_eligibility_mtz = lambda sim: sim.interventions['MTZ Treatment'].just_treated 
    
    # Define interventions
    placebo_syndromic = treat_BV(
        pars=sc.objdict(start_year=2024, stop_year=2024,
                        tx_effectiveness=0.0),
        name="Placebo Syndromic Treatment",
    )
    
    placebo_prenatal = prevent_BV(
        pars=sc.objdict(start_year=2024, stop_year=2024,
                        p_tx_effectiveness=ss.bernoulli(p=0.0),
                        p_seek_care=ss.bernoulli(p=0.9)),
        eligibility=oleic_eligibility_prenatal,
        name="Placebo Prenatal Prevention",
    )
    mtz = treat_BV(
        pars=sc.mergedicts(sc.objdict(start_year=2024, stop_year=2024), mtz_pars),
        name="MTZ Treatment",
    )
    
    lbp = treat_BV(
        pars=sc.mergedicts(sc.objdict(start_year=2024, stop_year=2024,
                        durable_cst1_change=True), mtz_pars),
        name="LBP Treatment",
    )
    
    oleic_with_lbp = prevent_BV(
        pars=sc.objdict(start_year=2024, stop_year=2025,
                        p_seek_care=ss.bernoulli(p=0.95)),
        eligibility=oleic_eligibility_lbp,
        name="Oleic Acid with LBP Treatment",
    )
    
    oleic_with_mtz = prevent_BV(
        pars=sc.objdict(start_year=2024, stop_year=2025,
                        p_seek_care=ss.bernoulli(p=0.95)),
        eligibility=oleic_eligibility_mtz,
        name="Oleic Acid with MTZ Treatment",
    )
        
    oleic_prenatal = prevent_BV(
        pars=sc.objdict(start_year=2024, stop_year=2024,
                        p_seek_care=ss.bernoulli(p=0.9)),
        eligibility=oleic_eligibility_prenatal,
        name="Oleic Acid Prenatal Prevention",
    )
    

    duration = [6, 24]  # Only used for LBP
    simulations = {}

    # Create sim base
    sim_args = make_sim_components(
        n_agents=n_agents,
        start=2010,
        stop=2035,
        vmb_pars=vmb_pars,
        nw_pars=nw_pars,
        mtz_pars=mtz_pars,
        hiv_enabled=False,
    )

    sims = sc.autolist()
    
    for p_responder_tx in [0.1, 0.3, 0.5, 0.7, 0.9]:
        # First is MTZ SoC
        mtz_copy = sc.dcp(mtz)
        mtz_copy.pars["responders"]["stable_cst4"] = p_responder_tx
        sim_args_copy = sc.dcp(sim_args)
        sim_args_copy["interventions"] += [mtz_copy]
        sim = ss.Sim(**sim_args_copy)
        sim.label = f"MTZ SOC"
        sim.meta = sc.objdict(
                tx_name="MTZ",
                duration=None,
                px_name=None,
                p_responder_tx=p_responder_tx,
                p_responder_px=None,
            )
        sims.append(sim)

        # Now LBP
        for dur in duration:
            lbp_copy = sc.dcp(lbp)
            lbp_copy.pars['responders']['stable_cst4'] = p_responder_tx
            lbp_copy.pars["baseline_dur_stable_cst_change"] = ss.dur(dur, "month")
            sim_args_copy = sc.dcp(sim_args)
            sim_args_copy["interventions"] += [lbp_copy]
            sim = ss.Sim(**sim_args_copy)
            sim.label = f"LBP - Duration {dur}"
            sim.meta = sc.objdict(
                    tx_name="LBP",
                    duration=dur,
                    px_name=None,
                    p_responder_tx=p_responder_tx,
                    p_responder_px=None,
                )
            
            sims.append(sim)

        for p_responder_px in [0.1, 0.3, 0.5, 0.7, 0.9]:
                
            # Now Oleic Acid with MTZ
            mtz_copy = sc.dcp(mtz)
            mtz_copy.pars["responders"]["stable_cst4"] = p_responder_tx
            oleic_with_mtz_copy = sc.dcp(oleic_with_mtz)
            oleic_with_mtz_copy.pars['responders']['stable_cst4'] = p_responder_px
            sim_args_copy = sc.dcp(sim_args)
            sim_args_copy["interventions"] += [mtz_copy, oleic_with_mtz_copy]
            sim = ss.Sim(**sim_args_copy)
            sim.label = f"MTZ SOC - Oleic Acid w/ Tx"
            sim.meta = sc.objdict(
                tx_name="MTZ",
                duration=None,
                px_name='Oleic Acid w/ Tx',
                p_responder_tx=p_responder_tx,
                p_responder_px=p_responder_px,
            )
            sims.append(sim)
            # sim.run()
            
            # Now Oleic Acid with LBP
            for dur in duration:
                lbp_copy = sc.dcp(lbp)
                lbp_copy.pars['responders']['stable_cst4'] = p_responder_tx
                oleic_with_lbp_copy = sc.dcp(oleic_with_lbp)
                oleic_with_lbp_copy.pars['responders']['stable_cst4'] = p_responder_px
                lbp_copy.pars["baseline_dur_stable_cst_change"] = ss.dur(dur, "month")
                sim_args_copy = sc.dcp(sim_args)
                sim_args_copy["interventions"] += [lbp_copy, oleic_with_lbp]
                sim = ss.Sim(**sim_args_copy)
                sim.label = f"LBP - Duration {dur} - Oleic Acid w/ Tx"
                sim.meta = sc.objdict(
                    tx_name="LBP",
                    duration=dur,
                    px_name='Oleic Acid w/ Tx',
                    p_responder_tx=p_responder_tx,
                    p_responder_px=p_responder_px,
                )
                sims.append(sim)
                # sim.run()
            
            # Now Oleic Acid with MTZ and Prophylactically
            mtz_copy = sc.dcp(mtz)
            mtz_copy.pars["responders"]["stable_cst4"] = p_responder_tx
            oleic_with_mtz_copy = sc.dcp(oleic_with_mtz)
            oleic_with_mtz_copy.pars['responders']['stable_cst4'] = p_responder_px
            oleic_prenatal_copy = sc.dcp(oleic_prenatal)
            oleic_prenatal_copy.pars['responders']['stable_cst4'] = p_responder_px
            sim_args_copy = sc.dcp(sim_args)
            sim_args_copy["interventions"] += [mtz_copy, oleic_with_mtz_copy, oleic_prenatal_copy]
            sim = ss.Sim(**sim_args_copy)
            sim.label = f"MTZ SOC - Oleic Acid w/ Tx and Px"
            sim.meta = sc.objdict(
                tx_name="MTZ",
                duration=None,
                px_name='Oleic Acid w/ Tx and Px',
                p_responder_tx=p_responder_tx,
                p_responder_px=p_responder_px,
            )
            sims.append(sim)
            # sim.run() 
            
            # Now Oleic Acid with LBP and Prophylactically
            for dur in duration:
                lbp_copy = sc.dcp(lbp)
                lbp_copy.pars['responders']['stable_cst4'] = p_responder_tx
                oleic_with_lbp_copy = sc.dcp(oleic_with_lbp)
                oleic_with_lbp_copy.pars['responders']['stable_cst4'] = p_responder_px
                oleic_prenatal_copy = sc.dcp(oleic_prenatal)
                oleic_prenatal_copy.pars['responders']['stable_cst4'] = p_responder_px
                lbp_copy.pars["baseline_dur_stable_cst_change"] = ss.dur(dur, "month")
                sim_args_copy = sc.dcp(sim_args)
                sim_args_copy["interventions"] += [lbp_copy, oleic_with_lbp_copy, oleic_prenatal_copy]
                sim = ss.Sim(**sim_args_copy)
                sim.label = f"LBP - Duration {dur} - Oleic Acid w/ Tx and Px"
                sim.meta = sc.objdict(
                    tx_name="LBP",
                    duration=dur,
                    px_name='Oleic Acid w/ Tx and Px',
                    p_responder_tx=p_responder_tx,
                    p_responder_px=p_responder_px,
                )
                sims.append(sim)
    
    # Now Placebo Syndromic
    sim_args_copy = sc.dcp(sim_args)
    sim_args_copy["interventions"] += [placebo_syndromic]
    sim = ss.Sim(**sim_args_copy)
    sim.label = f"Placebo"
    sim.meta = sc.objdict(
        tx_name="Placebo",
        duration=None,
        px_name=None,
        p_responder_tx=None,
        p_responder_px=None,
    )
    sims.append(sim)
    
    # Now Placebo Syndromic w/ Oleic Acid
    sim_args_copy = sc.dcp(sim_args)
    sim_args_copy["interventions"] += [placebo_syndromic, placebo_prenatal]
    sim = ss.Sim(**sim_args_copy)
    sim.label = f"Placebo - Placebo Tx/Px"
    sim.meta = sc.objdict(
        tx_name="Placebo",
        duration=None,
        px_name='Placebo Tx/Px',
        p_responder_tx=None,
        p_responder_px=None,
    )
    sims.append(sim)
    
    ss.parallel(sims)
    for sim in sims:
        tx_name = sim.meta.tx_name
        dur = sim.meta.duration
        px_name = sim.meta.px_name
        p_responder_tx = sim.meta.p_responder_tx
        p_responder_px = sim.meta.p_responder_px
        simulations[(tx_name, dur, px_name, p_responder_tx, p_responder_px)] = sim.to_df(resample='year', use_years=True, sep='_')  # Export results aggregated annually for comparability with data
    return simulations
    
    

if __name__ == "__main__":
    for calib_date in ['may29']:#, 'may29']:
        calib_file = f'southafrica_calib_BV_{calib_date}'
        sims = run_sensitivity(calib_file=calib_file, n_agents=5e3)
        sc.saveobj(f"results/sens_{calib_file}.obj", sims)
    
    
    # for calib_date in ['jun24']:#, 'may29']:
    #     calib_file = f'southafrica_calib_BV_{calib_date}'
    #     sims = run_scenarios(calib_file=calib_file, n_agents=50e3)
    #     sc.saveobj(f"results/sims_{calib_file}.obj", sims)
        
        
    # for calib_date in ['jun24']:
    #     calib_file = f'southafrica_calib_BV_{calib_date}'
    #     sims = run_single_cohort_scenarios(calib_file=calib_file, n_agents=50e3)
    #     sc.saveobj(f"results/sims_single_year_{calib_file}.obj", sims)
    
    
    
    