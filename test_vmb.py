import sciris as sc
import starsim as ss
import stisim as sti
import pandas as pd
import numpy as np
from interventions import make_intvs, treat_BV, lbp_treatment, prevent_BV
from analyzers import calibresults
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
from matplotlib.ticker import PercentFormatter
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
            p_douching=ss.bernoulli(p=0.0),
            p_poor_menstrual_hygiene=ss.bernoulli(p=0.0),
            p_circumcised=ss.bernoulli(
                p=0.45
            ),  # https://pophealthmetrics.biomedcentral.com/articles/10.1186/s12963-016-0073-5/tables/1
            durable_cst_distribution=ss.choice([1, 3], p=[0.15, 0.85]),
            dur2clear=sc.objdict(
                cst3=ss.uniform(ss.weeks(1), ss.weeks(18)),  #
                cst4=ss.lognorm_im(
                    2.03, 1.78
                ),  # Natural clearance https://www.sciencedirect.com/science/article/abs/pii/S0002937803010421?via%3Dihub
                male=ss.uniform(ss.weeks(1), ss.weeks(18)),
            ),
            **time_units,
        ),
        pars,
    )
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
    mtz_pars=None,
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

    sexual = sti.StructuredSexual(
        pars=nw_pars,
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

    analyzers = [calibresults()]

    sim_args.update(
        dict(
            people=ppl,
            demographics=demographics,
            diseases=diseases,
            networks=networks,
            connectors=connectors,
            analyzers=analyzers,
            interventions=intvs,
        )
    )
    return sim_args


def run_sim(
    n_agents=10e3,
    hiv_pars=None,
    nw_pars=None,
    vmb_pars=None,
    connector_pars=None,
    mtz_pars=None,
    filestem="",
    seeds=[0, 1, 2, 4, 5],
):

    sims = sc.autolist()
    for seed in seeds:

        # Create sim base
        sim_args = make_sim_components(
            n_agents=n_agents,
            start=1990,
            stop=2025,
            hiv_enabled=True,
            hiv_pars=hiv_pars,
            nw_pars=nw_pars,
            vmb_pars=vmb_pars,
            connector_pars=connector_pars,
            mtz_pars=mtz_pars,
            seed=seed,
        )
        sim = ss.Sim(**sim_args)
        sims.append(sim)
    ss.parallel(sims)
    # sim.run()
    results = []
    for sim in sims:
        res = sim.to_df(
            resample="year", use_years=True, sep="_"
        )  # Export results aggregated annually for comparability with data
        results.append(res)

    # Pull out relevant data from calibresults analyzer
    calib_results = [
        "cst1_prevalence",
        "cst3_prevalence",
        "cst4_prevalence",
        "hiv_incidence_bv_pos",
        "hiv_incidence_bv_neg",
        "cst4_incidence",
        "cst4_incidence_3m",
        "cst4_incidence_3m_sexually_active",
        "cst4_incidence_3m_sexually_inactive",
        "cst4_prevalence_6m",
    ]

    calib_results_dict = [
        "CST I",
        "CST III",
        "CST IV",
        "BV Incidence",
        "3m BV Recurrence",
        "6m BV Prevalence",
        "Pre-term Births",
    ]

    hiv_results = ["new_infections"]
    # Aggregate results across all seeds
    all_calib_data = []
    all_hiv_data = []

    for res in results:
        calib_data = {}
        hiv_data = {}
        for result in calib_results:
            calib_data[result] = res[f"calibresults_{result}"]
        for result in hiv_results:
            hiv_data[result] = res[f"hiv_{result}"]
        calib_data["pregnancy_ptb_prevalence"] = res["pregnancy_ptb_prevalence"]
        calib_data["hiv_rr_bv"] = (
            calib_data["hiv_incidence_bv_pos"] / calib_data["hiv_incidence_bv_neg"]
        )

        calib_df_temp = pd.DataFrame(calib_data)
        calib_df_temp = calib_df_temp.drop(
            columns=["hiv_incidence_bv_pos", "hiv_incidence_bv_neg"]
        )
        hiv_df_temp = pd.DataFrame(hiv_data)
        calib_df_temp.index = res["timevec"]
        hiv_df_temp.index = res["timevec"]

        all_calib_data.append(calib_df_temp)
        all_hiv_data.append(hiv_df_temp)

    # Compute summary statistics across seeds
    calib_data_combined = pd.concat(all_calib_data, keys=range(len(results)))
    hiv_data_combined = pd.concat(all_hiv_data, keys=range(len(results)))

    # Calculate mean and quantiles for each time point
    calib_stats = (
        calib_data_combined.groupby(level=1)
        .quantile([0.025, 0.5, 0.975])
        .unstack(level=1)
    )
    hiv_stats = (
        hiv_data_combined.groupby(level=1)
        .quantile([0.025, 0.5, 0.975])
        .unstack(level=1)
    )

    # Create plots with error bars using aggregated data
    fig, axs = plt.subplots(2, 1, figsize=(10, 12), sharex=True)

    # Plot PTB prevalence with confidence intervals
    axs[0].fill_between(
        calib_stats.index,
        calib_stats[("pregnancy_ptb_prevalence", 0.025)],
        calib_stats[("pregnancy_ptb_prevalence", 0.975)],
        alpha=0.3,
    )
    axs[0].plot(
        calib_stats.index,
        calib_stats[("pregnancy_ptb_prevalence", 0.5)],
        label="Pregnancy PTB Prevalence",
    )
    axs[0].set_ylabel("PTB Prevalence")
    axs[0].legend()

    # Plot CST prevalence with error bars
    axs[1].fill_between(
        calib_stats.index,
        calib_stats[("cst1_prevalence", 0.025)],
        calib_stats[("cst1_prevalence", 0.975)],
        alpha=0.3,
        color="tab:orange",
    )
    axs[1].plot(
        calib_stats.index,
        calib_stats[("cst1_prevalence", 0.5)],
        label="BV CST1 Prevalence",
        color="tab:orange",
    )

    axs[1].fill_between(
        calib_stats.index,
        calib_stats[("cst4_prevalence", 0.025)],
        calib_stats[("cst4_prevalence", 0.975)],
        alpha=0.3,
        color="tab:green",
    )
    axs[1].plot(
        calib_stats.index,
        calib_stats[("cst4_prevalence", 0.5)],
        label="BV CST4 Prevalence",
        color="tab:green",
    )

    axs[1].fill_between(
        calib_stats.index,
        calib_stats[("cst3_prevalence", 0.025)],
        calib_stats[("cst3_prevalence", 0.975)],
        alpha=0.3,
        color="tab:red",
    )
    axs[1].plot(
        calib_stats.index,
        calib_stats[("cst3_prevalence", 0.5)],
        label="BV CST3 Prevalence",
        color="tab:red",
    )
    axs[1].set_ylabel("Prevalence")
    axs[1].set_xlabel("Year")
    axs[1].legend(title="CST")

    plt.tight_layout()
    plt.savefig(f"test/test_prevalence_{filestem}.png")
    plt.close()

    # Drop intermediate results
    # Drop first 5 years to allow for burn-in and last year to allow for end effects
    calib_stats = calib_stats[(calib_stats.index >= 1995) & (calib_stats.index < 2025)]

    summary_stats_list = [
        "cst1_prevalence",
        "cst3_prevalence",
        "cst4_prevalence",
        "cst4_incidence",
        "cst4_incidence_3m",
        "cst4_prevalence_6m",
        "pregnancy_ptb_prevalence",
        "hiv_rr_bv",
        "cst4_incidence_3m_sexually_active",
        "cst4_incidence_3m_sexually_inactive",
    ]
    # Compute mean and 95% CI for each column of calib_df dataframe
    summary_stats_tmp = pd.DataFrame(
        {
            "mean": calib_stats.mean(),
        }
    ).T

    # iterate through summary_stats_list and make dataframe with mean, 2.5th and 97.5th percentiles for each metric
    summary_stats = pd.DataFrame(index=["mean", "ci_lower", "ci_upper"])
    for col in summary_stats_list:
        mean = summary_stats_tmp[(col, 0.5)].values[0]
        ci_lower = summary_stats_tmp[(col, 0.025)].values[0]
        ci_upper = summary_stats_tmp[(col, 0.975)].values[0]
        summary_stats[col] = [mean, ci_lower, ci_upper]
    # Create a figure with two rows: top row is one subplot, bottom row is ax1 and ax2 (width ratio 4:1)
    fig = plt.figure(figsize=(14, 10))
    gs = GridSpec(2, 2, height_ratios=[2, 3], width_ratios=[5, 2])
    # Top row: single subplot spanning both columns
    ax_top = fig.add_subplot(gs[0, :])

    # Load and plot southafrica_calib_data.csv data on ax_top
    calib_data_df = pd.read_csv("data/southafrica_calib_data.csv")
    calib_data_df = calib_data_df[calib_data_df["time"] > 2000]

    # Filter HIV data to post-2000 and align confidence intervals
    hiv_mask = hiv_stats.index > 2000
    hiv_df_filtered = hiv_stats[hiv_mask]

    ax_top.scatter(
        calib_data_df["time"],
        calib_data_df["hiv_new_infections"],
        color="black",
        marker="s",
        label="Observed",
        zorder=10,
    )
    ax_top.set_title("New HIV Infections (Model & Data)")

    # Plot HIV infections with confidence intervals
    ax_top.fill_between(
        hiv_df_filtered.index,
        hiv_df_filtered[("new_infections", 0.025)],
        hiv_df_filtered[("new_infections", 0.975)],
        alpha=0.3,
        color="tab:blue",
    )
    ax_top.plot(
        hiv_df_filtered.index,
        hiv_df_filtered[("new_infections", 0.5)],
        label="Model",
        color="tab:blue",
    )
    ax_top.set_ylabel("New HIV Infections")
    ax_top.legend()
    ax_top.set_xlabel("Year")

    # Bottom row: two subplots side by side with width ratio 4:1
    ax1 = fig.add_subplot(gs[1, 0])
    ax2 = fig.add_subplot(gs[1, 1])
    ii = 0
    # Iterate and plot based on name
    for i, (col, val) in enumerate(summary_stats.items()):
        if "rr" in col or "sex" in col:

            # Plot mean with error bar for RR on ax2
            mean = summary_stats.loc["mean", col]
            ci_lower = summary_stats.loc["ci_lower", col]
            ci_upper = summary_stats.loc["ci_upper", col]
            ax2.errorbar(
                ii,
                mean,
                yerr=[[mean - ci_lower], [ci_upper - mean]],
                fmt="o",
                color="tab:blue",
                capsize=5,
                markersize=10,
            )
            ii += 1
        else:
            # Plot mean with error bar for other metrics on ax1
            mean = summary_stats.loc["mean", col]
            ci_lower = summary_stats.loc["ci_lower", col]
            ci_upper = summary_stats.loc["ci_upper", col]
            if i == 0:
                ax1.errorbar(
                    i,
                    mean,
                    yerr=[[mean - ci_lower], [ci_upper - mean]],
                    fmt="o",
                    color="tab:blue",
                    label="Modeled",
                    capsize=5,
                    markersize=10,
                )
            else:
                ax1.errorbar(
                    i,
                    mean,
                    yerr=[[mean - ci_lower], [ci_upper - mean]],
                    fmt="o",
                    color="tab:blue",
                    capsize=5,
                    markersize=10,
                )

    for i, col in enumerate(summary_stats.columns):
        if col.startswith("pregnancy"):
            calibresults_col = col
        else:
            calibresults_col = f"calibresults_{col}"
        if calibresults_col in calib_data_df.columns and col != "hiv_rr_bv":
            # Find the value for year 2020 in calib_data_df
            data_val = calib_data_df.loc[
                calib_data_df["time"] == 2020, calibresults_col
            ]
            if not data_val.empty:
                if i == 0:
                    ax1.scatter(
                        i + 0.15,
                        data_val.values[0],
                        color="black",
                        marker="s",
                        s=80,
                        label=f"Observed",
                    )
                else:
                    ax1.scatter(
                        i + 0.15, data_val.values[0], color="black", marker="s", s=80
                    )
    ax1.set_xticks(range(len(summary_stats.columns) - 3))
    ax1.set_xticklabels(calib_results_dict)
    ax1.set_ylabel("Prevalence")
    ax1.legend()
    ax1.set_ylim([0, 1])

    # Set x-tick for ax2 to be in the middle of the x axis
    ax2.set_xticks([0, 1, 2])
    ax2.set_xticklabels(
        [
            "HIV Incidence\n(BV+/BV-)",
            "BV Recurrence\nsexually active",
            "BV Recurrence\nsexually inactive",
        ],
    )

    sc.SIticks(ax1)
    sc.SIticks(ax2)
    sc.SIticks(ax_top)
    ax1.yaxis.set_major_formatter(PercentFormatter(1))
    # fig.suptitle("Calibresults for Year 2020")

    plt.tight_layout()
    plt.savefig(f"test/test_calibresults_{filestem}.png")
    plt.close()

    return sim


def load_calib_pars(calib, i=0):
    row = calib.df.iloc[i].to_dict()
    hiv_pars = {}
    nw_pars = {}
    vmb_pars = {}
    connector_pars = {}
    mtz_pars = {}
    mtz_pars["responders"] = dict(
        durable_cst1=1,
        durable_cst3=0.75,
    )

    p_cst_change = sc.objdict(
        cst1=0.1,  # Probability of transition from CST 1 to CST 3
        cst3=0.05,  # Probability of transition from CST 3 to CST 4
    )

    cst1 = None
    for k, v in row.items():
        if k.startswith("hiv_bv_"):
            connector_pars[k.replace("hiv_bv_", "")] = v
        elif k.startswith("hiv_"):
            hiv_pars[k.replace("hiv_", "")] = v
        elif k.startswith("nw_"):
            k = k.replace("nw_", "")  # As above
            nw_pars[k] = v
        elif k.startswith("vmb_"):
            key = k.replace("vmb_", "")
            if key.startswith("p_cst_change_"):
                cst = key.replace("p_cst_change_", "")
                p_cst_change[cst] = v
            elif key == "durable_cst_distribution_cst1":
                cst1 = v
            else:
                vmb_pars[key] = v
        elif k.startswith("mtz_"):
            mtz_pars["responders"]["durable_cst3"] = v

    if p_cst_change:
        vmb_pars["p_cst_change"] = p_cst_change

    if cst1 is not None:
        cst3 = 1 - cst1
        vmb_pars["durable_cst_distribution"] = ss.choice([1, 3], p=[cst1, cst3])

    return dict(
        hiv_pars=hiv_pars,
        nw_pars=nw_pars,
        vmb_pars=vmb_pars,
        connector_pars=connector_pars,
        mtz_pars=mtz_pars,
    )


def parameter_sweep(
    p_cst_change_range=(0.01, 0.1, 10),
    rr_sex_range=(1.2, 2.5, 10),
    n_agents=5e3,
    target_metrics=["cst3_prevalence", "cst4_prevalence", "cst4_incidence"],
):
    """
    Sweep across two parameters and extract calibration results.

    Parameters:
    - p_cst_change_range: (min, max, n_points) for p_cst_change["cst3"]
    - rr_sex_range: (min, max, n_points) for rr_sex
    - n_agents: number of agents for simulation
    - target_metrics: list of metrics to extract from calibresults

    Returns:
    - results_df: DataFrame with parameter combinations and results
    """
    # Load calibration parameters
    calib = sc.loadobj("results/southafrica_calib_BV_sep29.obj")
    base_calib_pars = load_calib_pars(calib, i=0)
    del calib

    # Create parameter grids
    p_cst_values = np.linspace(
        p_cst_change_range[0], p_cst_change_range[1], int(p_cst_change_range[2])
    )
    rr_sex_values = np.linspace(rr_sex_range[0], rr_sex_range[1], int(rr_sex_range[2]))

    # Create all simulation objects first
    sims = sc.autolist()
    param_combinations = []

    total_runs = len(p_cst_values) * len(rr_sex_values)
    print(f"Creating {total_runs} simulation objects...")

    for p_cst in p_cst_values:
        for rr_sex in rr_sex_values:
            # Create parameter set for this run
            calib_pars = sc.dcp(base_calib_pars)
            calib_pars["vmb_pars"]["p_cst_change"]["cst3"] = p_cst
            calib_pars["vmb_pars"]["rr_sex"] = rr_sex

            # Create simulation
            sim_args = make_sim_components(
                n_agents=n_agents,
                start=1990,
                stop=2025,
                hiv_enabled=True,
                hiv_pars=calib_pars["hiv_pars"],
                nw_pars=calib_pars["nw_pars"],
                vmb_pars=calib_pars["vmb_pars"],
                connector_pars=calib_pars["connector_pars"],
                mtz_pars=calib_pars["mtz_pars"],
                verbose=0,  # Suppress output during sweep
            )
            sim = ss.Sim(**sim_args)
            sim.label = f"p_cst_{p_cst:.3f}_rr_sex_{rr_sex:.2f}"
            sims.append(sim)

            # Store parameter combination for later extraction
            param_combinations.append(
                {
                    "p_cst_change_cst3": p_cst,
                    "rr_sex": rr_sex,
                }
            )

    # Run all simulations in parallel
    print(f"Running {total_runs} simulations in parallel...")
    ss.parallel(sims)

    # Extract results from all simulations
    results = []
    for sim, params in zip(sims, param_combinations):
        # Extract results
        res = sim.to_df(resample="year", use_years=True, sep="_")
        # Compute mean of each result for values from 2000-2020
        year_mask = (res["timevec"] >= 2000) & (res["timevec"] <= 2020)

        # Store parameter combination and results
        result_dict = params.copy()

        for metric in target_metrics:
            result_dict[metric] = res.loc[year_mask, f"calibresults_{metric}"].mean()

        results.append(result_dict)

    results_df = pd.DataFrame(results)
    return results_df


def plot_parameter_sweep_results(
    results_df, save_path="test/parameter_sweep_results.png"
):
    """
    Plot heatmaps showing the impact of parameter combinations on target metrics.
    Arranges subplots in a grid based on the number of metrics.

    Parameters:
    - results_df: DataFrame from parameter_sweep function
    - save_path: path to save the plot
    """

    target_metrics = [
        col for col in results_df.columns if col not in ["p_cst_change_cst3", "rr_sex"]
    ]
    n_metrics = len(target_metrics)

    # Determine optimal rows and columns for subplots
    n_cols = math.ceil(math.sqrt(n_metrics))
    n_rows = math.ceil(n_metrics / n_cols)

    fig, axes = plt.subplots(n_rows, n_cols, figsize=(5 * n_cols, 4 * n_rows))
    axes = np.array(axes).reshape(-1)  # Flatten in case axes is 2D

    for col_idx, metric in enumerate(target_metrics):
        ax = axes[col_idx]

        # Create pivot table for heatmap
        pivot_data = results_df.pivot(
            index="rr_sex", columns="p_cst_change_cst3", values=metric
        )

        # Create heatmap
        im = ax.imshow(pivot_data.values, aspect="auto", origin="lower", cmap="viridis")

        # Set ticks and labels
        ax.set_xticks(range(len(pivot_data.columns)))
        ax.set_xticklabels([f"{x:.3f}" for x in pivot_data.columns], rotation=45)
        ax.set_yticks(range(len(pivot_data.index)))
        ax.set_yticklabels([f"{y:.2f}" for y in pivot_data.index])

        ax.set_xlabel("p_cst_change[cst3]")
        if col_idx % n_cols == 0:
            ax.set_ylabel("rr_sex")

        # Add title with metric name
        ax.set_title(f"{metric}")

        # Add colorbar
        plt.colorbar(im, ax=ax)

        # Add text annotations
        for j in range(len(pivot_data.index)):
            for k in range(len(pivot_data.columns)):
                text = ax.text(
                    k,
                    j,
                    f"{pivot_data.iloc[j, k]:.3f}",
                    ha="center",
                    va="center",
                    color="white",
                    fontsize=6,
                )

    # Hide any unused subplots
    for idx in range(n_metrics, n_rows * n_cols):
        fig.delaxes(axes[idx])

    plt.tight_layout()
    plt.savefig(save_path, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"Parameter sweep results saved to {save_path}")


if __name__ == "__main__":

    do_sweep = False

    if do_sweep:
        # Run parameter sweep
        print("Starting parameter sweep...")
        results_df = parameter_sweep(
            p_cst_change_range=(0.03, 0.06, 5),  # 5 points for faster testing
            rr_sex_range=(1.5, 2.5, 5),  # 3 points for faster testing
            n_agents=5e3,  # Smaller population for faster runs
            target_metrics=["cst3_prevalence", "cst4_prevalence", "cst4_incidence_3m"],
        )

        # Save results
        results_df.to_csv("test/parameter_sweep_results.csv", index=False)
        print("Results saved to test/parameter_sweep_results.csv")

        # Plot results
        plot_parameter_sweep_results(results_df)

        # Display summary statistics
        print("\nSummary of parameter sweep results:")
        print(results_df.describe())
        print("done")

    calib = sc.loadobj("results/southafrica_calib_BV_sep29.obj")
    calib_pars = load_calib_pars(calib, i=0)

    del calib

    calib_pars["vmb_pars"]["p_cst_change"]["cst3"] = 0.06
    calib_pars["vmb_pars"]["rr_sex"] = 2.0
    vmb_pars = calib_pars["vmb_pars"]
    nw_pars = calib_pars["nw_pars"]
    mtz_pars = calib_pars["mtz_pars"]
    hiv_pars = calib_pars["hiv_pars"]
    connector_pars = calib_pars["connector_pars"]

    print(calib_pars)

    sim = run_sim(
        hiv_pars=hiv_pars,
        nw_pars=nw_pars,
        vmb_pars=vmb_pars,
        connector_pars=connector_pars,
        mtz_pars=mtz_pars,
        filestem="sep29",
        # seeds=[0],
    )
