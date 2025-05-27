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

def make_hiv(hiv_pars=None):
    """Make HIV arguments for sim"""
    hiv_pars = sc.mergedicts(
        dict(
            eff_condom=0.95,
            rel_init_prev=5.0,
        ),
        hiv_pars,
    )
    hiv = sti.HIV(
        pars=hiv_pars,
        init_prev_data=pd.read_csv("kenya_data/init_prev_hiv.csv"),
    )
    return hiv

def make_cst(pars=None):
    """Make CST arguments for sim"""

    vmb_pars = sc.mergedicts(
        dict(
            sexual_transmission=True,
            beta_m2c=0,
            rel_beta_f2m=2,
            beta_m2f=ss.beta(0.019, "month"),
            rr_concurrency=1,
            beta=dict(structuredsexual=[1, 1], maternal=[0, 0]),
            stable_cst_distribution=ss.choice([1, 3, 4], p=[0.3, 0.6, 0.1]),
            p_douching=ss.bernoulli(p=0.35), #https://pmc.ncbi.nlm.nih.gov/articles/PMC9635115/#:~:text=Results%3A
            p_poor_menstrual_hygiene=ss.bernoulli(p=0.25), #https://pubmed.ncbi.nlm.nih.gov/26296186/#:~:text=Results%3A%20%20Overall%2C%2075,pad%20users%20received%20them%20from
            p_circumcised=ss.bernoulli(p=0.91), #https://pmc.ncbi.nlm.nih.gov/articles/PMC4794989/#:~:text=Overall%2C%2091.2%25%20of%20men%20(,%3D%2020)%20had%20missing%20data.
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
    rr_sus=None,
    rr_trans=None,
):

    total_pop = {
        1990: 22771593,
        2000: 30397514,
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
    fertility_data = pd.read_csv(f"kenya_data/asfr.csv")
    pregnancy = Pregnancy(fertility_rate=fertility_data, unit="month")
    death_data = pd.read_csv(f"kenya_data/deaths.csv")
    death = ss.Deaths(death_rate=death_data, rate_units=1)
    demographics = [pregnancy, death]

    ####################################################################################################################
    # People and networks
    ####################################################################################################################
    ppl = ss.People(
        n_agents,
        age_data=pd.read_csv(f"kenya_data/age_dist_{start}.csv", index_col="age")["value"],
    )

    if nw_pars is None:
        network_calibration = sc.loadobj("results/kenya_calib_network.obj")
        nw_pars = network_calibration.df.iloc[0].to_dict()
        nw_pars_clean = {k.replace("nw_", ""): v for k, v in nw_pars.items() if k.startswith("nw_")}

    sexual = sti.FastStructuredSexual(
        pars=nw_pars_clean,
        condom_data=pd.read_csv(f"kenya_data/condom_use.csv"),
    )
    maternal = ss.MaternalNet(unit="month")
    networks = [sexual, maternal]

    ####################################################################################################################
    # Diseases
    ####################################################################################################################
    vmb = make_cst(vmb_pars)
    diseases = [vmb]
    if hiv_enabled:
        hiv = make_hiv(hiv_pars)
        diseases.append(hiv)

    ####################################################################################################################
    # Connectors
    ####################################################################################################################
    connectors = []
    if hiv_enabled:
        connector = hiv_bv(hiv_module=hiv, bv_module=vmb)
        connectors.append(connector)

    ####################################################################################################################
    # Interventions and analyzers
    ####################################################################################################################
    if hiv_enabled:
        intvs = make_intvs(art_coverage=art_coverage)
    else:
        intvs = [sti.treat_BV(name="Default_Treatment", 
                         pars=dict(p_seek_care=ss.bernoulli(p=0.5), stop_year=2024))]
        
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

def pregnancy_prenatal_scenario():
    df = pd.read_csv("results/modal_parameters_bv.csv")
    vmb_cols = [col for col in df.columns if col.startswith("vmb_")]
    vmb_df = df[["cluster"] + vmb_cols]

    # Define eligibility criteria
    pregnancy_eligibility = lambda sim: (
        ~sim.diseases.bv.on_tx & (sim.demographics.pregnancy.ti_pregnant == sim.ti)
        ).uids

    # treatments
    mtz_treatment= sti.treat_BV(
                pars=sc.objdict(start_year=2024),
                eligibility= pregnancy_eligibility,
                name="MTZ Pre-natal Treatment",
            )
    lbp_treatment = sti.treat_BV(
                pars=sc.objdict(start_year=2024,
                                durable_cst1_change=True),
                eligibility= pregnancy_eligibility,
                name="LBP Pre-natal Treatment",
            )
    mtz_syndromic = sti.treat_BV(
                pars=sc.objdict(start_year=2024,
                                p_seek_care=ss.bernoulli(p=0.5)),
                name="MTZ Syndromic Treatment",
            )
    
    # Define clusters, coverage, and duration
    clusters = [3,4]
    coverage = [0.5, 0.9]
    duration = [3, 12]  # months for LBP treatment
    interventions = [mtz_treatment, lbp_treatment]

    # Create simulations for each cluster, coverage, intervention, and duration
    simulations = {}
    for cluster in clusters:
        cluster_row = vmb_df[vmb_df["cluster"] == cluster].iloc[0]  # Get the first row for that cluster
        vmb_pars = {k.replace("vmb_", ""): cluster_row[k] for k in vmb_cols}
        if "p_cst_change_cst3" in vmb_pars:
            value = vmb_pars.pop("p_cst_change_cst3")
            vmb_pars["p_cst_change"] = {"cst3": value}
        if "cst1" not in vmb_pars["p_cst_change"]:
            vmb_pars["p_cst_change"]["cst1"] = 0.1
        # Create a simulation using these CST parameters from the clusters
        sim_args = make_sim_components(
            n_agents=2e4,
            start=1990,
            stop=2030,
            vmb_pars=vmb_pars,
            hiv_enabled=False,
        )
        # run baseline simulation of MTZ Syndromic treatment 50% coverage
        syndromic_copy = sc.dcp(mtz_syndromic)
        sim_args_copy = sc.dcp(sim_args)
        sim_args_copy['interventions'] = [syndromic_copy]
        sim = ss.Sim(**sim_args_copy)
        sim.label = f"Cluster {cluster} - MTZ Syndromic Only"
        sim.run()
        simulations[(cluster, "MTZ_baseline", None, None)] = sim

        for intv in interventions:
            for cov in coverage:
                for dur in duration:
                    intv_copy = sc.dcp(intv)  # Make a copy per scenario
                    intv_copy.pars['p_seek_care'] = ss.bernoulli(p=cov)
                    intv_copy.pars['baseline_dur_stable_cst_change'] = ss.dur(dur, "month")
                    syndromic_copy = sc.dcp(mtz_syndromic) # continue syndromic treatment in the intervention
                    sim_args_copy = sc.dcp(sim_args)
                    sim_args_copy['interventions'] = [intv_copy, syndromic_copy]
                    sim = ss.Sim(**sim_args_copy)
                    sim.label = f"Simulation for Cluster {cluster} - {intv_copy.name} - Coverage {cov} - Duration {dur}"
                    sim.run()
                    simulations[(cluster, intv, cov, dur)] = sim
    return simulations

def hiv_scenario():
    """Run a scenario for HIV interventions"""
    df = pd.read_csv("results/modal_parameters_bv.csv")
    vmb_cols = [col for col in df.columns if col.startswith("vmb_")]

    # Define eligibility criteria
    cst4_eligibility = lambda sim: (sim.diseases.bv.cst4 & (~sim.diseases.bv.on_tx)
                                    ).uids
    mtz_treatment= sti.treat_BV(
                pars=sc.objdict(start_year=2024),
                name="MTZ Treatment"
            )
    lbp_treatment = sti.treat_BV(
                pars=sc.objdict(start_year=2024,
                                p_seek_care=ss.bernoulli(p=0.9),
                                durable_cst1_change=True,
                                baseline_dur_stable_cst_change=ss.dur(12, "month")),
                eligibility=cst4_eligibility,
                name="LBP Treatment",
            )
    
    clusters = [3,4]
    art_coverage = [0.0, 0.95]
    interventions = [mtz_treatment, lbp_treatment]

    simulations = {}

    # loop through and add the parameters to the simulation
    for cluster in clusters:
        cluster_row = df[df["cluster"] == cluster].iloc[0]  # Get the first row for that cluster
        vmb_pars = {k.replace("vmb_", ""): cluster_row[k] for k in vmb_cols}
        hiv_pars = dict(beta_m2f=cluster_row["hiv_beta"])
        rr_sus= cluster_row["cst_hiv_rr_sus"]
        rr_trans = cluster_row['cst_hiv_rr_trans']
        if "p_cst_change_cst3" in vmb_pars:
            value = vmb_pars.pop("p_cst_change_cst3")
            vmb_pars["p_cst_change"] = {"cst3": value}
        if "cst1" not in vmb_pars["p_cst_change"]:
            vmb_pars["p_cst_change"]["cst1"] = 0.1
            # loop through ART coverage
        for art in art_coverage:
        # Create a simulation using these CST parameters from the clusters
            sim_args = make_sim_components(
                n_agents=2e4,
                start=1990,
                stop=2030,
                vmb_pars=vmb_pars,
                hiv_pars=hiv_pars,
                hiv_enabled=True,
                art_coverage=art,
                rr_sus=rr_sus,
                rr_trans=rr_trans,
            )
            for intv in interventions:
                intv_copy = sc.dcp(intv)
                sim_args_copy = sc.dcp(sim_args)
                sim_args_copy['interventions'] = [intv_copy]
                sim = ss.Sim(**sim_args_copy)
                sim.label = f"Cluster {cluster} - ART Coverage {art} - Treatment {intv_copy.name}"
                sim.run()
                simulations[(cluster, art, intv_copy.name)] = sim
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
    #plot_ptb_averted_scenarios(do_run=True)
    plot_hiv_scenarios(do_run=False, start_year=2023, end_year=2030)
