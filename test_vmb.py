import sciris as sc
import starsim as ss
import stisim as sti
import pandas as pd
import numpy as np
from model import make_sim_components, load_calib_pars
from analyzers import cohort_tracker, cst_tracker, pregnancy_tracker
from interventions import lbp_treatment, treat_BV
from plot_utils import plot_cst_sankey, plot_cst_prevalence_timeseries
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import math
from matplotlib.gridspec import GridSpec
from matplotlib.ticker import PercentFormatter


time_units = dict(dt=ss.months(1))


def test_sim(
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
            hiv_pars=hiv_pars,
            nw_pars=nw_pars,
            vmb_pars=vmb_pars,
            connector_pars=connector_pars,
            mtz_pars=mtz_pars,
            seed=seed,
        )
        sim = ss.Sim(**sim_args)
        # sim.run()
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
        "hiv_incidence_cst4",
        "hiv_incidence_cst3",
        "hiv_incidence_cst1",
        "hiv_incidence_cst34",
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
            calib_data["hiv_incidence_cst34"] / calib_data["hiv_incidence_cst1"]
        )

        calib_df_temp = pd.DataFrame(calib_data)
        calib_df_temp = calib_df_temp.drop(
            columns=[
                "hiv_incidence_cst1",
                "hiv_incidence_cst3",
                "hiv_incidence_cst4",
                "hiv_incidence_cst34",
            ]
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
    # Compute mean and 95% CI for each column of calib_df dataframe, ignoring NaN and inf
    summary_stats_tmp = pd.DataFrame(
        {
            "mean": calib_stats.replace([np.inf, -np.inf], np.nan).mean(skipna=True),
            # 0.025: calib_stats.replace([np.inf, -np.inf], np.nan).quantile(0.025, interpolation="midpoint"),
            # 0.5: calib_stats.replace([np.inf, -np.inf], np.nan).quantile(0.5, interpolation="midpoint"),
            # 0.975: calib_stats.replace([np.inf, -np.inf], np.nan).quantile(0.975, interpolation="midpoint"),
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
    # ax2.set_ylim([0, 5])
    ax2.set_xticklabels(
        [
            "HIV Incidence\n(CST3&4/CST1)",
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


def simulate_vibrant(calib_pars, n_agents=50e3, filestem=""):

    # Create sim base
    sim_args = make_sim_components(
        n_agents=n_agents,
        start=2010,
        stop=2030,
        **calib_pars,
    )

    age_range = (18, 30)
    inclusion_criteria = lambda sim: ss.uids(
        np.intersect1d(
            sim.diseases.bv.cst4.uids,
            ((sim.people.age >= age_range[0]) & (sim.people.age < age_range[1])).uids,
        )
    )

    to_treat = lambda sim: sim.interventions["mtz"].just_treated

    cohort_tracker_analyzer = cohort_tracker(
        start_year=2024, start_beginning=False, who_to_track=inclusion_criteria
    )
    sim_args["analyzers"] += [cohort_tracker_analyzer]
    mtz = treat_BV(
        name="mtz",
        eligibility=inclusion_criteria,
        pars=sc.mergedicts(
            calib_pars["mtz_pars"],
            sc.objdict(start_year=2025, stop_year=2025, p_seek_care=ss.bernoulli(p=1)),
        ),
        **time_units,
    )
    sim_args["interventions"][6] = mtz

    # Define interventions
    lbp = lbp_treatment(
        pars=sc.objdict(
            start_year=2025,
            stop_year=2025,
            p_seek_care=ss.bernoulli(p=1),
        ),
        eligibility=to_treat,
        name="lbp",
    )

    sims = sc.autolist()

    # first run without LBP
    sim = ss.Sim(**sim_args)
    sim.label = "No LBP"
    sim.meta = sc.objdict(eff=0, dur=0)
    sims.append(sim)

    # from scipy.stats import lognorm

    # mu = 1.0986  # mean of ln(X)
    # sigma = 2.094

    # duration_dist = lognorm(s=sigma, scale=np.exp(mu), loc=0)

    # mean = duration_dist.mean()
    # median = duration_dist.median()
    # q25 = duration_dist.ppf(0.25)
    # q75 = duration_dist.ppf(0.75)
    # print(
    #     f"Duration distribution stats (months): mean={mean:.2f}, median={median:.2f}, 25th percentile={q25:.2f}, 75th percentile={q75:.2f}"
    # )

    # plot a histogram of the distribution
    # x = np.linspace(0, 30, 1000)
    # plt.figure(figsize=(8, 6))
    # plt.plot(x, duration_dist.pdf(x))
    # plt.title("Log-normal Distribution of Duration of Durable CST Change")
    # plt.xlabel("Duration (months)")
    # plt.ylabel("Density")
    # plt.xlim(0, 30)
    # plt.grid()
    # plt.savefig("test/lbp_duration_dist.png")
    # plt.close()

    for eff in [0.5, 1]:
        for duration in [3, 6, 12]:
            lbp_copy = sc.dcp(lbp)
            lbp_copy.pars["tx_effectiveness"]["durable_cst3"] = eff
            lbp_copy.pars["duration_threshold"] = ss.months(duration)
            sim_args_copy = sc.dcp(sim_args)
            sim_args_copy["interventions"] += [lbp_copy]
            sim = ss.Sim(**sim_args_copy)
            sim.label = f"LBP -- Eff {eff}, Dur {duration}m"
            sim.meta = sc.objdict(eff=eff, dur=duration)
            sims.append(sim)

    ss.parallel(sims)

    # Recreate VIBRANT trial figure of CST1 prevalence over time from cohort_tracker
    vibrant_data = pd.read_csv("data/vibrant.csv")

    vibrant_data = vibrant_data.set_index("time")
    fig, ax = plt.subplots(figsize=(8, 6))
    for sim in sims:
        if sim.meta.dur == 0 or sim.meta.dur == 3:
            simres = sim.results
            t_start = sc.findfirst(sim.t.yearvec, 2025) - 2
            t_end = t_start + 6
            tvec = np.arange(len(simres.timevec[t_start:t_end]))
            # tvec = simres.timevec[t_ind:]
            ax.plot(
                tvec - 1,
                100 * simres.cohort_tracker.cst1_prevalence[t_start:t_end],
                marker="o",
                # strip the dur from label if present
                label=sim.label.replace(", Dur 3m", "")
                .replace(", Dur 6m", "")
                .replace(", Dur 12m", ""),
            )
    # Add scatter plot of the vibrant data, labeled by column name
    for col in vibrant_data.columns:
        ax.plot(
            vibrant_data.index - 1,
            100 * vibrant_data[col],
            label=f"VIBRANT: {col}",
            marker="s",
            alpha=0.7,
            linestyle="--",
        )

    ax.legend(loc="upper right", fontsize="small")
    ax.set_ylim(0, 100)
    ax.set_ylabel("Proportion with CST I (%)")
    ax.set_xlabel("Months since LBP")
    plt.tight_layout()
    plt.savefig(f"test/vibrant_res{filestem}.png")
    plt.close()

    fig, axes = plt.subplots(1, 3, figsize=(18, 6), sharex=True, sharey=True)
    prevalence_metrics = [
        ("cohort_tracker_cst1_prevalence", "CST I"),
        ("cohort_tracker_cst3_prevalence", "CST III"),
        ("cohort_tracker_cst4_prevalence", "CST IV"),
    ]

    for idx, (metric, title) in enumerate(prevalence_metrics):
        ax = axes[idx]
        for sim in sims:
            res = sim.to_df(resample="year", use_years=True, sep="_")
            t_start = sc.findfirst(res.timevec, 2024)
            tvec = (res.timevec[t_start:] - res.timevec[t_start]).tolist()
            if metric == "cohort_tracker_cst4_prevalence":
                # set first value to 100 - cst1 - cst3 at t_start
                res[metric][t_start] = (
                    1
                    - res["cohort_tracker_cst1_prevalence"][t_start]
                    - res["cohort_tracker_cst3_prevalence"][t_start]
                )
            ax.plot(
                tvec,
                100 * res[metric][t_start:],
                marker="o",
                label=sim.label,
            )
        ax.set_title(f"Proportion with {title}")
        ax.set_ylim(0, 100)
        ax.set_xlabel("Years since LBP")
        if idx == 0:
            ax.set_ylabel("Prevalence (%)")
        ax.legend(loc="upper right", fontsize="small")

    plt.tight_layout()
    plt.savefig(f"test/vibrant_projected{filestem}.png")
    plt.close()
    return


def create_model_transition_matrix(calib_pars, n_agents=50e3, filestem=""):

    # Create sim base
    sim_args = make_sim_components(
        n_agents=n_agents,
        start=2010,
        stop=2026,
        **calib_pars,
    )

    # Test a few different ways to make CST 1 less stable:
    # 1) increase p_cst_change for cst1
    # calib_pars["vmb_pars"]["p_cst_change"]["cst1"] = 0.1
    # 2) decrease increase rr_durable_cst1
    # calib_pars["vmb_pars"]["rr_durable_cst1"] = 1.0
    # sim_args["diseases"][0].pars["dur2clear"]["cst3"] = ss.lognorm_ex(
    #     mean=ss.months(2), std=ss.months(4)
    # )
    sim_args["demographics"][0].pars["burnin"] = False
    age_range = (18, 30)
    inclusion_criteria = lambda sim: (
        (sim.people.age >= age_range[0])
        & (sim.people.age < age_range[1])
        & sim.people.female
    ).uids
    cst_analyzer = cst_tracker(who_to_track=inclusion_criteria, name="cst_tracker")
    sim_args["analyzers"] += [cst_analyzer]
    sim = ss.Sim(**sim_args)
    sim.run()
    cst_tracker_res = sim.analyzers["cst_tracker"].df
    cst_tracker_res.to_csv(f"test/cst_tracker_res{filestem}.csv", index=False)
    return


def test_dynamics(calib_pars, n_agents=50e3, do_run=True, filestem=""):

    if do_run:
        # Create sim base
        sim_args = make_sim_components(
            n_agents=n_agents,
            start=2010,
            stop=2026,
            **calib_pars,
        )

        sim_args["demographics"][0].pars["burnin"] = False
        age_range = (18, 30)
        inclusion_criteria = lambda sim: (
            (sim.people.age >= age_range[0])
            & (sim.people.age < age_range[1])
            & sim.people.female
        ).uids

        bv_today = lambda sim: (sim.diseases.bv.ti_infected == sim.ti).uids
        treated_today = lambda sim: sim.interventions["mtz"].just_treated
        pregnancy_tracker_analyzer = pregnancy_tracker()

        cst_analyzer = cst_tracker(who_to_track=inclusion_criteria, name="cst_tracker")
        cst_analyzer_bv = cst_tracker(who_to_track=bv_today, name="cst_tracker_bv")
        cst_analyzer_treated = cst_tracker(
            who_to_track=treated_today, name="cst_tracker_treated"
        )
        sim_args["analyzers"] += [
            cst_analyzer,
            cst_analyzer_bv,
            cst_analyzer_treated,
            pregnancy_tracker_analyzer,
        ]

        sim = ss.Sim(**sim_args)
        sim.run()
        cst_tracker_res = sim.analyzers["cst_tracker"].df
        cst_tracker_res_bv = sim.analyzers["cst_tracker_bv"].df
        cst_tracker_res_treated = sim.analyzers["cst_tracker_treated"].df

        # Save cst_tracker_res to csv
        cst_tracker_res.to_csv(f"test/cst_tracker_res{filestem}.csv", index=False)
        cst_tracker_res_bv.to_csv(f"test/cst_tracker_res_bv{filestem}.csv", index=False)
        cst_tracker_res_treated.to_csv(
            f"test/cst_tracker_res_treated{filestem}.csv", index=False
        )

        pregnancy_tracker_res = sim.analyzers["pregnancy_tracker"].df
        pregnancy_tracker_res.to_csv(
            f"test/pregnancy_tracker_res{filestem}.csv", index=False
        )

    else:
        cst_tracker_res = pd.read_csv(f"test/cst_tracker_res{filestem}.csv")
        cst_tracker_res_bv = pd.read_csv(f"test/cst_tracker_res_bv{filestem}.csv")
        cst_tracker_res_treated = pd.read_csv(
            f"test/cst_tracker_res_treated{filestem}.csv"
        )
        pregnancy_tracker_res = pd.read_csv(f"test/pregnancy_tracker_res{filestem}.csv")

    plot_cst_sankey(
        cst_tracker_res,
        output_file=f"test/cst_dynamics{filestem}.html",
        title=f"CST Transitions Among Random 18-30yo Women",  # Random Sample of 18-45
    )

    plot_cst_prevalence_timeseries(
        cst_tracker_res,
        output_file=f"test/cst_prevalence_timeseries{filestem}.png",
        title=f"CST Prevalence Over Time Among Random 18-30yo Women",  # Random Sample of 18-45
        time_labels=[f"Month {i}" for i in range(len(cst_tracker_res.columns))],
    )

    plot_cst_sankey(
        cst_tracker_res_bv,
        output_file=f"test/cst_dynamics_bv{filestem}.html",
        title=f"CST Transitions Among Women Who Develop BV Today",  # Random Sample of 18-45
    )

    plot_cst_prevalence_timeseries(
        cst_tracker_res_bv,
        output_file=f"test/cst_prevalence_timeseries_bv{filestem}.png",
        title=f"CST Prevalence Over Time Among Women Who Develop BV Today",  # Random Sample of 18-45
        time_labels=[f"Month {i}" for i in range(len(cst_tracker_res.columns))],
    )

    plot_cst_sankey(
        cst_tracker_res_treated,
        output_file=f"test/cst_dynamics_treated{filestem}.html",
        title=f"CST Transitions Among Women Treated for BV Today",  # Random Sample of 18-45
    )

    plot_cst_prevalence_timeseries(
        cst_tracker_res_treated,
        output_file=f"test/cst_prevalence_timeseries_treated{filestem}.png",
        title=f"CST Prevalence Over Time Among Women Treated for BV Today",  # Random Sample of 18-45
        time_labels=[f"Month {i}" for i in range(len(cst_tracker_res.columns))],
    )

    pregnancy_only_df = pregnancy_tracker_res.iloc[:, 0:9]

    postpartum_df = pregnancy_tracker_res.iloc[:, 9:]  # 18]

    plot_cst_sankey(
        pregnancy_only_df,
        output_file=f"test/cst_dynamics_pregnancy{filestem}.html",
        title=f"CST Transitions Among Pregnant Women",  # Random Sample of 18-45
    )

    plot_cst_prevalence_timeseries(
        pregnancy_only_df,
        output_file=f"test/cst_prevalence_timeseries_pregnancy{filestem}.png",
        title=f"CST Prevalence Over Time Among Pregnant Women",  #
        time_labels=[f"Month {i}" for i in range(len(pregnancy_only_df.columns))],
    )

    plot_cst_sankey(
        postpartum_df,
        output_file=f"test/cst_dynamics_postpartum{filestem}.html",
        title=f"CST Transitions Among Post-Partum Women",  # Random Sample of 18-45
    )

    plot_cst_prevalence_timeseries(
        postpartum_df,
        output_file=f"test/cst_prevalence_timeseries_postpartum{filestem}.png",
        title=f"CST Prevalence Over Time Among Post-Partum Women",  #
        time_labels=[f"Month {i}" for i in range(len(postpartum_df.columns))],
    )

    return


def test_lbp_effect(calib_pars, n_agents=50e3):

    # Create sim base
    sim_args = make_sim_components(
        n_agents=n_agents,
        start=2010,
        stop=2030,
        **calib_pars,
    )
    # sim_args["demographics"][0].pars["p_ptb"] = 0.09

    lbp_treated = lambda sim: sim.interventions["lbp"].just_treated
    age_range = (18, 30)
    inclusion_criteria = lambda sim: ss.uids(
        np.intersect1d(
            sim.interventions["mtz"].just_treated,
            ((sim.people.age >= age_range[0]) & (sim.people.age < age_range[1])).uids,
        )
    )

    cohort_tracker_analyzer = cohort_tracker(
        start_year=2024, who_to_track=inclusion_criteria
    )
    cst_analyzer = cst_tracker(who_to_track=inclusion_criteria)
    sim_args["analyzers"] += [
        cohort_tracker_analyzer,
        cst_analyzer,
        pregnancy_tracker(),
    ]
    sim_args["demographics"][0].pars["burnin"] = False

    # Define interventions
    lbp = lbp_treatment(
        pars=sc.objdict(
            start_year=2024,
            stop_year=2024,
            p_seek_care=ss.bernoulli(p=1),
        ),
        eligibility=inclusion_criteria,
        name="lbp",
    )

    sims = sc.autolist()

    # first run without LBP
    sim = ss.Sim(**sim_args)
    sim.label = "No LBP"
    sim.meta = sc.objdict(eff=0, dur=0)
    sims.append(sim)

    # sim.run()

    for eff in [0.5, 0.9]:
        for dur in [3, 6, 12]:
            lbp_copy = sc.dcp(lbp)
            lbp_copy.pars["tx_effectiveness"]["durable_cst3"] = eff
            lbp_copy.pars["duration_threshold"] = ss.months(dur)
            sim_args_copy = sc.dcp(sim_args)
            sim_args_copy["interventions"] += [lbp_copy]
            sim = ss.Sim(**sim_args_copy)
            sim.label = f"LBP -- Eff {eff}, Dur {dur}m"
            sim.meta = sc.objdict(eff=eff, dur=dur)
            sims.append(sim)

    ss.parallel(sims)
    simulations = {}
    for sim in sims:
        label = sim.label
        meta = sim.meta
        print(f"Processing {label}")
        cst_tracker_res = sim.analyzers["cst_tracker"].df
        plot_cst_sankey(
            cst_tracker_res,
            output_file=f"test/cst_dynamics_{meta['eff']}_{meta['dur']}.html",
            title=f"CST Transitions Across Years,\n {label}",  # Random Sample of 18-45
        )

    fig, axes = plt.subplots(
        nrows=1, ncols=3, figsize=(12, 8), sharex=True, sharey=True
    )

    axes = axes.flatten()
    for sim in sims:
        meta = sim.meta
        simres = sim.results
        t_ind = sc.findfirst(sim.t.yearvec, 2024)
        tvec = simres.timevec[t_ind:]
        axes[0].plot(
            tvec,
            100 * simres.cohort_tracker.cst1_prevalence[t_ind:],
            marker="o",
            label=sim.label,
        )
        axes[1].plot(
            tvec,
            100 * simres.cohort_tracker.cst3_prevalence[t_ind:],
            marker="o",
        )
        axes[2].plot(
            tvec,
            100 * simres.cohort_tracker.cst4_prevalence[t_ind:],
            marker="o",
        )
    axes[0].set_title("Current CST I")
    axes[1].set_title("Current CST III")
    axes[2].set_title("Current CST IV")

    axes[0].set_ylabel("Prevalence (%)")
    axes[0].set_ylabel("Prevalence (%)")
    axes[0].set_xlabel("Year")
    axes[0].set_ylim(0, 100)
    axes[0].legend()
    plt.tight_layout()
    plt.savefig(f"test/cstprev.png", dpi=150)

    # Plot cohort_tracker_ptbs cumulatively for each simulation
    # Plot bar chart of total PTBs for each simulation
    ptb_totals = []
    labels = []
    for sim in sims:
        meta = sim.meta
        simres = sim.results
        ptbs = simres.cohort_tracker.ptbs[t_ind:].sum()
        cst4_prevalence = simres.cohort_tracker.cst4_prevalence[t_ind:-1].mean()
        ptb_totals.append(ptbs)
        labels.append(sim.label)
        t_ind = sc.findfirst(sim.t.yearvec, 2024)
        n_treated = simres.cohort_tracker.n_treated[t_ind + 1]
        n_pregnancies = simres.cohort_tracker.deliveries[t_ind:]
        total_pregnancies = np.sum(n_pregnancies)
        perc_pregnant = 100 * total_pregnancies / n_treated
        print(
            f"Number treated ({sim.label}): {n_treated}, {perc_pregnant:.1f}% pregnant, {ptbs} PTBs, {100*cst4_prevalence:.1f}% CST4"
        )

    plt.figure(figsize=(12, 6))
    plt.bar(labels, ptb_totals, color="tab:blue")
    plt.ylabel("Total Pre-term Births")
    plt.xlabel("Simulation")
    plt.title("Total Pre-term Births by LBP Effectiveness and Duration")
    plt.xticks(rotation=45, ha="right")
    plt.tight_layout()
    plt.savefig("test/ptbs_bar_chart.png")
    plt.close()

    plt.figure(figsize=(12, 6))
    plt.plot(tvec, n_pregnancies)
    plt.xlabel("Total Pregnancies")
    plt.xticks(rotation=45, ha="right")
    plt.tight_layout()
    plt.savefig("test/pregnancies.png")
    plt.close()

    plt.figure(figsize=(12, 6))
    for sim in sims:
        meta = sim.meta
        simres = sim.results
        ptbs = simres.cohort_tracker.ptbs[t_ind:]
        plt.plot(tvec, ptbs, label=sim.label)
    plt.legend()
    plt.xlabel("Total PTBs")
    plt.xticks(rotation=45, ha="right")
    plt.tight_layout()
    plt.savefig("test/ptbs.png")
    plt.close()

    print("iamhere")

    return


def compute_3month_transition_matrix(csv_path="test/cst_tracker_res.csv"):
    """
    Compute average 3-month transition matrix from CST tracker data.

    The CSV file should be indexed by uid (user ID) with columns representing months.
    Values are the CST (Community State Type) of each individual at each timestep.

    Parameters:
    - csv_path: Path to the CST tracker CSV file

    Returns:
    - pd.DataFrame: Transition matrix where rows are 'from' states and columns are 'to' states.
                   Values represent the probability of transitioning from one CST to another
                   over a 3-month period.
    """
    # Read the CSV file with uid as index
    df = pd.read_csv(csv_path, index_col=0)

    # Valid CST states
    valid_csts = [1, 3, 4]

    # Initialize transition count matrix
    transition_counts = pd.DataFrame(
        0, index=valid_csts, columns=valid_csts, dtype=float
    )
    transition_counts.index.name = "from_CST"
    transition_counts.columns.name = "to_CST"

    # Get column names (months) sorted in order
    months = df.columns.tolist()

    # For each individual (row)
    for uid, row in df.iterrows():
        # Look at transitions with 3-month gaps
        for i in range(len(months) - 3):
            from_cst = row.iloc[i]
            to_cst = row.iloc[i + 3]  # 3 months later

            # Only count valid transitions (not NaN and in valid_csts)
            if (
                pd.notna(from_cst)
                and pd.notna(to_cst)
                and from_cst in valid_csts
                and to_cst in valid_csts
            ):
                transition_counts.loc[from_cst, to_cst] += 1

    # Convert counts to probabilities (normalize each row to sum to 1)
    transition_matrix = transition_counts.div(transition_counts.sum(axis=1), axis=0)

    # Handle cases where there were no transitions from a particular state
    transition_matrix = transition_matrix.fillna(0)

    return transition_matrix


def print_transition_matrix(transition_matrix):
    """
    Pretty print the transition matrix with percentages.

    Parameters:
    - transition_matrix: The transition probability matrix (pd.DataFrame)
    """
    print("\n3-Month CST Transition Matrix")
    print("=" * 50)
    print("\nProbabilities (from CST → to CST):\n")

    # Print with percentages
    print(
        transition_matrix.to_string(
            float_format=lambda x: f"{x:.3f}" if x > 0 else "0.000"
        )
    )

    print("\n\nAs percentages:\n")
    print(
        (transition_matrix * 100).to_string(
            float_format=lambda x: f"{x:.1f}%" if x > 0 else "0.0%"
        )
    )

    # Print row sums to verify they sum to 1
    print("\n\nRow sums (should be 1.0):")
    print(transition_matrix.sum(axis=1))

    # Additional statistics
    print("\n\nStability Analysis:")
    print("=" * 50)
    for cst in transition_matrix.index:
        stability = transition_matrix.loc[cst, cst]
        print(f"CST {cst} stays in same state: {stability:.1%}")


def load_munoz_transition_matrix(excel_path="data/munoz_cst_transitions.xlsx"):
    """
    Load the Munoz CST transition matrix from Excel file.

    Parameters:
    - excel_path: Path to the Excel file containing Munoz transition matrix

    Returns:
    - pd.DataFrame: Transition matrix with consistent formatting (CST 1, 3, 4)
    """
    df = pd.read_excel(excel_path, index_col=0)

    # Rename to match our CST numbering (1, 3, 4)
    df.index = [1, 3, 4]
    df.columns = [1, 3, 4]
    df.index.name = "from_CST"
    df.columns.name = "to_CST"

    return df


def compare_transition_matrices(
    model_matrix, munoz_matrix, save_path="test/transition_matrix_comparison.png"
):
    """
    Create a visual comparison of model vs. Munoz transition matrices.

    Parameters:
    - model_matrix: Transition matrix from the model (pd.DataFrame)
    - munoz_matrix: Transition matrix from Munoz data (pd.DataFrame)
    - save_path: Path to save the comparison plot
    """
    fig, axes = plt.subplots(2, 3, figsize=(15, 10))

    # Define CST labels
    cst_labels = ["CST 1", "CST 3", "CST 4"]

    # Plot heatmaps for both matrices
    for idx, (matrix, title) in enumerate(
        [(munoz_matrix, "Munoz et al. (Data)"), (model_matrix, "Model")]
    ):
        ax = axes[0, idx]
        im = ax.imshow(matrix.values, cmap="YlOrRd", vmin=0, vmax=1, aspect="auto")

        # Set ticks and labels
        ax.set_xticks(range(3))
        ax.set_yticks(range(3))
        ax.set_xticklabels(cst_labels)
        ax.set_yticklabels(cst_labels)
        ax.set_xlabel("To CST")
        ax.set_ylabel("From CST")
        ax.set_title(f"{title}\n3-Month Transition Probabilities")

        # Add text annotations
        for i in range(3):
            for j in range(3):
                text = ax.text(
                    j,
                    i,
                    f"{matrix.iloc[i, j]:.2f}",
                    ha="center",
                    va="center",
                    color="black",
                    fontsize=12,
                    weight="bold",
                )

        # Add colorbar
        plt.colorbar(im, ax=ax)

    # Calculate and plot difference matrix
    diff_matrix = model_matrix - munoz_matrix
    ax = axes[0, 2]
    im = ax.imshow(
        diff_matrix.values, cmap="RdBu_r", vmin=-0.5, vmax=0.5, aspect="auto"
    )
    ax.set_xticks(range(3))
    ax.set_yticks(range(3))
    ax.set_xticklabels(cst_labels)
    ax.set_yticklabels(cst_labels)
    ax.set_xlabel("To CST")
    ax.set_ylabel("From CST")
    ax.set_title("Difference\n(Model - Munoz)")

    for i in range(3):
        for j in range(3):
            color = "black" if abs(diff_matrix.iloc[i, j]) < 0.25 else "white"
            text = ax.text(
                j,
                i,
                f"{diff_matrix.iloc[i, j]:+.2f}",
                ha="center",
                va="center",
                color=color,
                fontsize=12,
                weight="bold",
            )
    plt.colorbar(im, ax=ax)

    # Bar plots comparing specific transitions
    transitions = [
        ("CST 1 → CST 1", 1, 1),
        ("CST 1 → CST 3", 1, 3),
        ("CST 1 → CST 4", 1, 4),
        ("CST 3 → CST 1", 3, 1),
        ("CST 3 → CST 3", 3, 3),
        ("CST 3 → CST 4", 3, 4),
        ("CST 4 → CST 1", 4, 1),
        ("CST 4 → CST 3", 4, 3),
        ("CST 4 → CST 4", 4, 4),
    ]

    # Group transitions by starting CST
    for row_idx, start_cst in enumerate([1, 3, 4]):
        ax = axes[1, row_idx]
        trans_subset = [
            (label, from_cst, to_cst)
            for label, from_cst, to_cst in transitions
            if from_cst == start_cst
        ]
        labels = [label for label, _, _ in trans_subset]
        munoz_vals = [
            munoz_matrix.loc[from_cst, to_cst] for _, from_cst, to_cst in trans_subset
        ]
        model_vals = [
            model_matrix.loc[from_cst, to_cst] for _, from_cst, to_cst in trans_subset
        ]

        x = np.arange(len(labels))
        width = 0.35

        bars1 = ax.bar(
            x - width / 2, munoz_vals, width, label="Munoz et al.", alpha=0.8
        )
        bars2 = ax.bar(x + width / 2, model_vals, width, label="Model", alpha=0.8)

        ax.set_ylabel("Probability")
        ax.set_title(f"Transitions from CST {start_cst}")
        ax.set_xticks(x)
        ax.set_xticklabels([f"→ CST {to_cst}" for _, _, to_cst in trans_subset])
        ax.legend()
        ax.set_ylim([0, 1])
        ax.yaxis.set_major_formatter(PercentFormatter(1))

        # Add value labels on bars
        for bars in [bars1, bars2]:
            for bar in bars:
                height = bar.get_height()
                ax.text(
                    bar.get_x() + bar.get_width() / 2.0,
                    height,
                    f"{height:.1%}",
                    ha="center",
                    va="bottom",
                    fontsize=8,
                )

    plt.tight_layout()
    plt.savefig(save_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"Comparison plot saved to {save_path}")

    # Print summary statistics
    print("\n" + "=" * 70)
    print("COMPARISON SUMMARY")
    print("=" * 70)
    print("\nMunoz et al. Matrix:")
    print(munoz_matrix)
    print("\nModel Matrix:")
    print(model_matrix)
    print("\nDifference (Model - Munoz):")
    print(diff_matrix)
    print("\nMean Absolute Error:", diff_matrix.abs().values.mean())
    print("Max Absolute Error:", diff_matrix.abs().values.max())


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
    # connector_pars = sc.objdict(
    #     rel_sus_hiv_bv=2,
    #     rel_trans_hiv_bv=2.5,
    # )

    run_munoz = True
    if run_munoz:
        filestem = "_munoz"
        vmb_pars["rr_durable_cst1"] = 1
        vmb_pars["dur2clear"] = (
            sc.objdict(  # Time until transitioning back to durable CST state
                cst3=ss.uniform(ss.weeks(1), ss.weeks(18)),  #
                cst4=ss.lognorm_ex(mean=ss.months(24), std=ss.months(100)),
                male=ss.uniform(ss.weeks(1), ss.weeks(18)),
            )
        )
    else:
        filestem = ""

    sim_args = sc.objdict(
        hiv_pars=hiv_pars,
        nw_pars=nw_pars,
        vmb_pars=vmb_pars,
        connector_pars=connector_pars,
        mtz_pars=mtz_pars,
    )
    sim = test_sim(
        **sim_args,
        filestem=f"{filestem}_cst3ptb",
        seeds=[1],
    )
    test_dynamics(sim_args, n_agents=50e3, filestem=filestem)

    test_dynamics(sim_args, n_agents=50e3, filestem=filestem, do_run=False)
    simulate_vibrant(sim_args, n_agents=50e3, filestem=filestem)

    create_model_transition_matrix(sim_args, n_agents=50e3, filestem=filestem)
    transition_matrix = compute_3month_transition_matrix(
        csv_path=f"test/cst_tracker_res{filestem}.csv"
    )
    munoz_transition_matrix = load_munoz_transition_matrix()
    compare_transition_matrices(
        transition_matrix,
        munoz_transition_matrix,
        save_path=f"test/transition_matrix_comparison{filestem}.png",
    )

    simulate_vibrant(sim_args, n_agents=50e3, filestem="_rr_durable_cst1_1")
    test_dynamics(sim_args, n_agents=50e3)  # , do_run=False)
    test_lbp_effect(sim_args, n_agents=150e3)

    sc.saveobj(sim_args, "results/calib_pars_oct6.obj")

    print(calib_pars)
