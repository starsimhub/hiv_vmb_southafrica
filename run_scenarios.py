import sciris as sc
import starsim as ss
import stisim as sti
import pandas as pd
import numpy as np
from interventions import make_intvs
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
            beta_m2f=0.045,
            beta_m2c=0.2,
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
    dt=1 / 12,
    verbose=1 / 12,
    seed=1,
    vmb_pars=None,
    hiv_pars=None,
    nw_pars=None,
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
        intvs = make_intvs(art_coverage=art_coverage, time_units=time_units)
    else:
        intvs = [sti.treat_BV(name="Default_Treatment", 
                         pars=dict(stop_year=2024))]
        
    analyzer = []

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

    p_cst_change = {}

    cst1_val = None
    for k, v in row.items():
        if k == "hiv_beta":
            hiv_pars["beta_m2f"] = v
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
            else:
                vmb_pars[key] = v

    if p_cst_change:
        vmb_pars["p_cst_change"] = p_cst_change

    if cst1 is not None:
        cst3 = 0.7 * (1 - cst1)
        cst4 = 1 - cst1 - cst3
        vmb_pars["stable_cst_distribution"] = ss.choice([cst1, cst3, cst4])

    return dict(hiv_pars=hiv_pars, nw_pars=nw_pars, vmb_pars=vmb_pars, connector_pars=connector_pars)

def bv_cases_scenarios(use_calib=True):
    if use_calib:
        calib = sc.loadobj("results/southafrica_calib_BV_may27.obj")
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
    mtz = sti.treat_BV(
        pars=sc.objdict(start_year=2024),
        name="MTZ Treatment",
    )
    lbp = sti.treat_BV(
        pars=sc.objdict(start_year=2024, durable_cst1_change=True),
        name="LBP Treatment",
    )

    duration = [3, 12]  # Only used for LBP
    interventions = [mtz, lbp]
    eligibility_types = ["syndromic", "asymptomatic"]
    simulations = {}

    # Create sim base
    sim_args = make_sim_components(
        n_agents=200,
        start=1990,
        stop=2030,
        vmb_pars=vmb_pars,
        nw_pars=nw_pars,
        hiv_enabled=False,
    )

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
                    sim_args_copy["interventions"] = [intv_copy]
                    sim = ss.Sim(**sim_args_copy)
                    sim.label = f"{intv.name} - {eligibility_type} - Duration {dur}"
                    sim.run()
                    simulations[(intv.name, eligibility_type, dur)] = sim
            else:
                # No duration loop for MTZ
                sim_args_copy = sc.dcp(sim_args)
                sim_args_copy["interventions"] = [intv_copy]
                sim = ss.Sim(**sim_args_copy)
                sim.label = f"{intv.name} - {eligibility_type}"
                sim.run()
                simulations[(intv.name, eligibility_type, None)] = sim

    return simulations

def pregnancy_prenatal_scenario(use_calib=True):
    if use_calib:
        calib = sc.loadobj("results/southafrica_calib_BV_may27.obj")
        calib_pars = load_calib_pars(calib, i=0)
        vmb_pars = calib_pars["vmb_pars"]
        nw_pars = calib_pars["nw_pars"]
    else:
        vmb_pars = None

    # Define eligibility criteria
    pregnancy_eligibility = lambda sim: (
        ~sim.diseases.bv.on_tx & (sim.demographics.pregnancy.ti_pregnant == sim.ti)
        ).uids

    # treatments
    mtz_prenatal= sti.treat_BV(
                pars=sc.objdict(start_year=2024),
                eligibility= pregnancy_eligibility,
                name="MTZ Pre-natal Treatment",
            )
    lbp_prenatal = sti.treat_BV(
                pars=sc.objdict(start_year=2024,
                                durable_cst1_change=True),
                eligibility= pregnancy_eligibility,
                name="LBP Pre-natal Treatment",
            )
    mtz_syndromic = sti.treat_BV(
                pars=sc.objdict(start_year=2024),
                name="MTZ Syndromic Treatment",
            )
    lbp_syndromic = sti.treat_BV(
            pars=sc.objdict(start_year=2024,
                            durable_cst1_change=True),
            name="LBP Syndromic Treatment",
        )

    # Define clusters, coverage, and duration
    duration = [3, 12]  # months for LBP treatment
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
                    sim_args_copy["interventions"] = intvs
                    sim = ss.Sim(**sim_args_copy)
                    sim.label = f"{intv.name} - {preg} - Duration {dur}"
                    sim.run()
                    simulations[(intv.name, preg, dur)] = sim
            else:
                intvs = [intv]
                if preg == "pregnant":
                    mtz_prenatal_copy = sc.dcp(mtz_prenatal)  # Mutating .pars here is common
                    intvs.append(mtz_prenatal_copy)

                sim_args_copy = sc.dcp(sim_args)
                sim_args_copy["interventions"] = intvs
                sim = ss.Sim(**sim_args_copy)
                sim.label = f"{intv.name} - {preg}"
                sim.run()
                simulations[(intv.name, preg, None)] = sim
    return simulations

def hiv_scenario(use_calib=True):
    """Run a scenario for HIV interventions"""
    if use_calib:
        calib = sc.loadobj("results/southafrica_calib_BV_may27.obj")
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
    mtz = sti.treat_BV(
                pars=sc.objdict(start_year=2024),
                name="MTZ Treatment"
            )
    lbp = sti.treat_BV(
                pars=sc.objdict(start_year=2024,
                                durable_cst1_change=True),
                name="LBP Treatment",
            )
    
    art_coverage = [0.0, 0.95]
    interventions = [mtz, lbp]
    durations = [3, 12]  # Only used for LBP
    eligibility_types = ['syndromic', 'cst4']

    simulations = {}
    for art in art_coverage:
        sim_args = make_sim_components(
            n_agents=200,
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
                if eligibility_type == "asymptomatic":
                    intv_copy.eligibility = asymptomatic_eligibility
            if "LBP" in intv.name:
                for dur in durations:
                    intv_copy.pars["baseline_dur_stable_cst_change"] = ss.dur(dur, "month")
                    sim_args_copy = sc.dcp(sim_args)
                    sim_args_copy["interventions"] = [intv_copy]
                    sim = ss.Sim(**sim_args_copy)
                    sim.label = f"ART {art} - LBP - {eligibility_type} - Dur {dur}m"
                    sim.run()
                    simulations[("LBP", eligibility_type, art, dur)] = sim
                else:
                    # MTZ gets no duration loop
                    sim_args_copy = sc.dcp(sim_args)
                    sim_args_copy["interventions"] = [intv_copy]
                    sim = ss.Sim(**sim_args_copy)
                    sim.label = f"ART {art} - MTZ - {eligibility_type}"
                    sim.run()
                    simulations[("MTZ", eligibility_type, art, None)] = sim
    return simulations

def plot_ptb_averted_scenarios(do_run=True, do_save=True):
    if do_run:
        sims = pregnancy_prenatal_scenario()
        if do_save:
            sc.saveobj("results/pretermbirth_sims.obj", sims)
    else:
        sims = sc.loadobj("results/pretermbirth_sims.obj")

    # Extract PTB data
    rows = []
    for key, sim in sims.items():
        cluster, intv, cov, dur = key
        intv_name = intv if isinstance(intv, str) else intv.name
        yearvec = sim.diseases.bv.t.yearvec
        t_2025 = sc.findfirst(yearvec, 2025)
        ptbs = np.sum(sim.results.pregnancy.ptbs.values[t_2025:])
        rows.append(dict(
            cluster=cluster,
            intervention=intv_name,
            coverage=cov,
            duration=dur,
            ptbs=ptbs,
        ))

    df = pd.DataFrame(rows)

    # Get baseline PTBs and compute averted
    baselines = df[df["intervention"] == "MTZ_baseline"].set_index("cluster")["ptbs"].to_dict()
    df["baseline_ptbs"] = df["cluster"].map(baselines)
    df["ptbs_averted"] = df["baseline_ptbs"] - df["ptbs"]
    df = df[df["intervention"] != "MTZ_baseline"].copy()

    # Classify treatment and duration
    def classify_treatment(name):
        if "LBP" in name:
            return "LBP"
        elif "MTZ" in name:
            return "MTZ"
        else:
            return name

    df["treatment"] = df["intervention"].apply(classify_treatment)
    df["treatment_full"] = df.apply(
        lambda row: "LBP 3m" if row["treatment"] == "LBP" and row["duration"] == 3 else
                    "LBP 12m" if row["treatment"] == "LBP" and row["duration"] == 12 else
                    "MTZ",
        axis=1
    )

    treatment_palette = {
        "MTZ": "skyblue",
        "LBP 3m": "salmon",
        "LBP 12m": "seagreen"
    }

    # Plot per cluster
    for cluster, cluster_df in df.groupby("cluster"):
        plt.figure(figsize=(10, 6))
        ax = plt.gca()

        cluster_df = cluster_df.sort_values(by=["coverage", "treatment_full"])
        sns.barplot(
            data=cluster_df,
            x="coverage",
            y="ptbs_averted",
            hue="treatment_full",
            hue_order=["MTZ", "LBP 3m", "LBP 12m"],
            palette=treatment_palette,
            ax=ax
        )

        # Extract and match bar patches to data - still not matching need to fix
        patch_data = []
        hue_order = ["MTZ", "LBP 3m", "LBP 12m"]
        x_order = sorted(cluster_df["coverage"].unique())
        bar_tuples = [(x, h) for x in x_order for h in hue_order]

        for bar, (coverage, treatment_full) in zip(ax.patches, bar_tuples):
            y = bar.get_height()
            x = bar.get_x() + bar.get_width() / 2

            # Find the matching row in cluster_df
            match = cluster_df[
                (np.isclose(cluster_df['coverage'], coverage)) &
                (cluster_df['treatment_full'] == treatment_full)
            ]
            if not match.empty:
                ptbs_averted = int(match['ptbs_averted'].values[0])
                ax.text(x, y + 0.02 * ax.get_ylim()[1],
                        f"{ptbs_averted:,}",
                        ha="center", va="bottom", fontsize=9, fontweight="bold")

        ax.set_title(f"Cluster {cluster} — PTBs Averted by Coverage")
        ax.set_xlabel("Coverage Level")
        ax.set_ylabel("PTBs Averted (2025–2030)")
        ax.set_ylim(0, cluster_df["ptbs_averted"].max() * 1.3)
        ax.set_xticklabels([f"{int(float(x.get_text()) * 100)}%" for x in ax.get_xticklabels()])
        ax.legend(title="Treatment Type & Duration")

        plt.tight_layout()
        if do_save:
            plt.savefig(f"figures/ptbs_averted_cluster{cluster}.png", dpi=150)

def plot_hiv_scenarios(do_run=True, do_save=True, start_year=2023, end_year=2030):
    if do_run:
        sims = hiv_scenario()
        if do_save:
            sc.saveobj("results/hiv_scenarios.obj", sims)
    else:
        sims = sc.loadobj("results/hiv_scenarios.obj")

    treatment_colors = {
        "MTZ Treatment": "blue",
        "LBP Treatment": "red",
    }

    # Group all simulations by cluster
    clustered_sims = {}
    for (cluster, art, intv_name), sim in sims.items():
        clustered_sims.setdefault(cluster, []).append((intv_name, art, sim))

    for cluster, sim_list in clustered_sims.items():
        plt.figure(figsize=(10, 6))

        for intv_name, art, sim in sim_list:
            color = treatment_colors.get(intv_name, "black")
            years = sim.diseases.hiv.t.yearvec
            values = sim.diseases.hiv.results["new_infections"]
            t_start = sc.findfirst(years, start_year)
            t_end = sc.findlast(years, end_year)
            sub_years = years[t_start:t_end + 1]
            sub_values = values[t_start:t_end + 1]

            label = f"{intv_name}, ART {int(art * 100)}%"
            plt.plot(sub_years, sub_values, label=label, color=color, alpha=0.8)

        handles = []
        for (intv_name, art, _) in sim_list:
            label = f"{intv_name}, ART {int(art * 100)}%"
            color = treatment_colors.get(intv_name, "black")
            line_style = '-' if art == 0 else '--'
            handles.append(mlines.Line2D([], [], color=color, label=label, linewidth=2, linestyle=line_style))

        plt.title(f"Cluster {cluster} — New HIV Infections (2023–2030)")
        plt.xlabel("Year")
        plt.ylabel("New HIV Infections")
        plt.legend(handles=handles, loc="upper right", fontsize=9)
        plt.tight_layout()

        if do_save:
            plt.savefig(f"figures/hiv_new_infections_cluster{cluster}.png", dpi=150)

if __name__ == "__main__":
    # plot_ptb_averted_scenarios(do_run=True)
    # plot_hiv_scenarios(do_run=False, start_year=2023, end_year=2030)
    # bv_cases_scenarios(use_calib=True)
    hiv_scenario(use_calib=True)
