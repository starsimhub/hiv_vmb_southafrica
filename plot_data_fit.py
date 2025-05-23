"""
Plot HIV/BV calibration
"""

# Import packages
import sciris as sc
import pylab as pl
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib
matplotlib.use('Agg') 
import seaborn as sns
import math
import starsim as ss
import numpy as np

def filter_by_iqr(df, columns, iqr_factor=1.5):
    mask = pd.Series(True, index=df.index)
    for col in columns:
        q1 = df[col].quantile(0.25)
        q3 = df[col].quantile(0.75)
        iqr = q3 - q1
        lower = q1 - iqr_factor * iqr
        upper = q3 + iqr_factor * iqr
        mask &= df[col].between(lower, upper)
    return df[mask]
# %% Plotting functions
def plot_calibration(calib, start_year=1990, end_year=2025, mismatch_cutoff=14, iqr_factor=1.5):
    import matplotlib.pyplot as plt  # in case not imported

    result_map_ts = {
        "hiv_n_infected": "PLHIV",
        "hiv_new_infections": "HIV infections",
        "hiv_new_deaths": "HIV deaths",
        "hiv_prevalence_15_49": "HIV prevalence (15-49)",
    }
    result_map_static = {
        "calibresults_cst1_prevalence_hiv_neg": "CST1 prev (HIV-)",
        "calibresults_cst3_prevalence_hiv_neg": "CST3 prev (HIV-)",
        "calibresults_cst4_prevalence_hiv_neg": "CST4 prev (HIV-)",
        "calibresults_cst4_prevalence_hiv_pos": "CST4 prev (HIV+)",
        "calibresults_cst4_incidence_hiv_pos": "CST4 inc (HIV+)",
        "calibresults_cst4_incidence_3m_hiv_neg": "CST4 3m inc (HIV-)",
        "calibresults_cst4_prevalence_6m_hiv_neg": "CST4 6m prev (HIV-)",
    }

    # --- Add BV outputs to calib.df for filtering ---
    for col in result_map_static:
        calib.df[col] = [run[col].iloc[-6] for run in calib.sim_results]

    filtered_df = filter_by_iqr(calib.df, list(result_map_static.keys()), iqr_factor=iqr_factor)
    filtered_df = filtered_df[filtered_df["mismatch"] < mismatch_cutoff]
    kept_indices = filtered_df["index"].values
    filtered_sim_results = [calib.sim_results[i] for i in kept_indices]

    # --- Plotting ---
    n_plots = len(result_map_ts) + 1
    n_cols = 2
    n_rows = math.ceil(n_plots / n_cols)
    fig, axes = pl.subplots(n_rows, n_cols, figsize=(20, 5 * n_rows))
    axes = axes.ravel()
    pn = 0

    for resname, reslabel in result_map_ts.items():
        ax = axes[pn]
        target_data = calib.data[resname]
        year, values, seed = [], [], []

        for run_num, run in enumerate(filtered_sim_results):
            year += list(run["time"])
            values += list(run[resname])
            seed += [run_num] * len(run["time"])

        modeldf = pd.DataFrame({"time": year, resname: values, "seed": seed})
        model_stats = modeldf.groupby(["time"]).describe()
        model_plot = model_stats.loc[
            (model_stats.index >= start_year) & (model_stats.index <= end_year)
        ]
        x = model_plot.index
        medians = model_plot[(resname, "50%")]
        quartiles1 = model_plot[(resname, "25%")]
        quartiles3 = model_plot[(resname, "75%")]

        ax.plot(x, medians)
        ax.fill_between(x, quartiles1, quartiles3, alpha=0.3)
        data_plot = target_data.loc[(target_data.index >= start_year) & (target_data.index <= end_year)]
        ax.scatter(data_plot.index, data_plot.values, color="k", marker="s", label="Data")
        ax.set_title(reslabel)
        ax.set_ylim(bottom=0)
        sc.SIticks(ax=ax)
        pn += 1

    # # Static BV results
    # static_results = {}
    # target_data_static = []
    # for resname, reslabel in result_map_static.items():
    #     ax = axes[pn]
    #     target_data = calib.data[resname]
    #     values = [run[resname].iloc[-6] for i, run in enumerate(calib.sim_results) if i in kept_indices]
    #     static_results[resname] = values
    #     target_data_static.append(target_data.values[-5])

    # static_df = pd.DataFrame(static_results)
    # static_df = static_df.melt(var_name="Indicator", value_name="Value")

    # # Violin plot
    # sns.violinplot(data=static_df, x="Indicator", y="Value", ax=ax, inner="quartile", scale="width", cut=0, alpha=0.5)
    # for i, yval in enumerate(target_data_static):
    #     ax.scatter(i, yval, color="k", marker="s", zorder=10)

    # ax.set_xticklabels(result_map_static.values(), rotation=45, ha="right", fontsize=15)
    # ax.set_title("BV Prevalence - 2020")
    # ax.set_xlabel(None)
    # ax.set_ylabel(None)
    # for i in range(pn + 1, len(axes)):
    #     axes[i].axis("off")
    # fig.tight_layout(pad=2.0, h_pad=2.0)
    pl.savefig("figures/hiv_calib_filtered.png", dpi=100)
    print(f"Filtered calibration plot saved with {len(kept_indices)} trials.")
    return

def plot_goodness_of_fit(calib):
    df = calib.df
    trial_numbers = df["index"]
    gof = df["mismatch"]

    plt.figure(figsize=(10, 6))
    plt.scatter(trial_numbers, gof, color="black", alpha=0.5)
    plt.xlabel("Trial Number")
    plt.ylabel("GOF (Mismatch)")
    plt.title("Goodness-of-Fit per Trial")
    plt.grid(False)
    plt.tight_layout()
    plt.savefig("figures/calib_gof.png", dpi=100)
    return

def plot_parameter_histograms(calib):
    """
    Plot histograms for each calibration parameter (excluding 'index' and 'mismatch')
    using only the top 100 trials with the lowest mismatch (i.e., best GOF).
    """
    df_top = calib.df.sort_values(by="mismatch").head(5000)

    param_cols = [col for col in df_top.columns if col not in ["index", "mismatch"]]
    n_params = len(param_cols)

    fig, axes = plt.subplots(n_params, 1, figsize=(8, 3 * n_params))
    if n_params == 1:
        axes = [axes]

    for ax, param in zip(axes, param_cols):
        ax.hist(df_top[param], bins=20, color="skyblue", edgecolor="black")

        pmin = df_top[param].min()
        pmax = df_top[param].max()
        median_val = df_top[param].median()
        q1 = df_top[param].quantile(0.25)
        q3 = df_top[param].quantile(0.75)
        iqr = q3 - q1

        text_str = f"min: {pmin:.3f}\nmax: {pmax:.3f}\nmedian: {median_val:.3f}\nIQR: {iqr:.3f}"
        ax.text(
            1.05, 0.95,
            text_str,
            transform=ax.transAxes,
            ha='left',
            va='top',
            bbox=dict(facecolor='white', alpha=0.7, edgecolor='black')
        )
        ax.set_title(param)

    fig.tight_layout(h_pad=3.0)
    plt.savefig("figures/calib_params.png", dpi=100)

def plot_calibration_spaghetti(calib, start_year=1990, end_year=2025):
    result_map_ts = {
        "hiv_n_infected": "PLHIV",
        "hiv_new_infections": "HIV infections",
        "hiv_new_deaths": "HIV deaths",
        "hiv_prevalence_15_49": "HIV prevalence (15-49)",
    }
    result_map_static = {
        "calibresults_cst1_prevalence_hiv_neg": "CST1 prev (HIV-)",
        "calibresults_cst3_prevalence_hiv_neg": "CST3 prev (HIV-)",
        "calibresults_cst4_prevalence_hiv_neg": "CST4 prev (HIV-)",
        "calibresults_cst4_prevalence_hiv_pos": "CST4 prev (HIV+)",
        "calibresults_cst4_incidence_hiv_pos": "CST4 inc (HIV+)",
        "calibresults_cst4_incidence_3m_hiv_neg": "CST4 3m inc (HIV-)",
        "calibresults_cst4_prevalence_6m_hiv_neg": "CST4 6m prev (HIV-)",
    }
    
    n_plots = len(result_map_ts) + 1
    n_cols = 2
    n_rows = math.ceil(n_plots / n_cols)
    fig, axes = pl.subplots(n_rows, n_cols, figsize=(20, 5 * n_rows))
    axes = axes.ravel()
    pn = 0
    for resname, reslabel in result_map_ts.items():
        ax = axes[pn]
        for run in calib.sim_results:
            times_filtered = []
            values_filtered = []
            for t, v in zip(run["time"], run[resname]):
                if start_year <= t <= end_year:
                    times_filtered.append(t)
                    values_filtered.append(v)
            if times_filtered:
                ax.plot(times_filtered, values_filtered, alpha=0.3)
        target_data = calib.data[resname]
        data_plot = target_data.loc[
            (target_data.index >= start_year) & (target_data.index <= end_year)
        ]
        ax.scatter(data_plot.index, data_plot.values, color="k", marker="s", label="Data")
        ax.set_title(reslabel)
        ax.set_ylim(bottom=0)
        sc.SIticks(ax=ax)
        pn += 1

    static_results = {}
    target_data_static = []
    # for resname, reslabel in result_map_static.items():
    #     res = calib.sim_results
    #     target_data = calib.data[resname]
    #     values = [run[resname].iloc[-6] for run in res]
    #     static_results[resname] = values
    #     target_data_static.append(target_data.values[-5])
    
    # ax = axes[pn]
    # ax.boxplot(static_results.values())
    # ax.scatter(
    #     range(1, len(result_map_static) + 1), target_data_static, color="k", marker="s"
    # )
    # ax.set_xticklabels(result_map_static.values(), rotation=45, ha="right", fontsize=10)
    # ax.set_title("BV prevalence (in 2020)")

    for i in range(pn + 1, len(axes)):
        axes[i].axis("off")
    
    fig.tight_layout(pad=2.0, h_pad=2.0)
    pl.savefig("figures/hiv_calib_spaghetti.png", dpi=100)
    return

def plot_parameter_sensitivity(calib, top_n=100):
    """
    Scatter plots of mismatch vs. each parameter for the top N trials.
    """
    df = calib.df.sort_values("mismatch").head(top_n)
    param_cols = [col for col in df.columns if col not in ["index", "mismatch"]]

    ncols = 3
    nrows = int(np.ceil(len(param_cols) / ncols))
    fig, axs = plt.subplots(nrows, ncols, figsize=(6 * ncols, 4 * nrows))
    axs = axs.flatten()

    for i, param in enumerate(param_cols):
        ax = axs[i]
        sns.scatterplot(x=df[param], y=df["mismatch"], ax=ax, alpha=0.6)
        sns.regplot(x=df[param], y=df["mismatch"], ax=ax, scatter=False, lowess=True, color="red")
        ax.set_title(param)
        ax.set_xlabel(param)
        ax.set_ylabel("Mismatch")

    for j in range(i + 1, len(axs)):
        axs[j].axis("off")

    plt.tight_layout()
    plt.savefig("figures/param_sensitivity.png", dpi=100)
    print(f"Parameter sensitivity plot saved for top {top_n} trials.")
    return
# %% Run as a script
if __name__ == "__main__":

    calib = sc.loadobj("results/southafrica_calib_network_may22.obj")
    #plot_calibration(calib)
    plot_goodness_of_fit(calib)
    plot_parameter_histograms(calib)
    plot_calibration_spaghetti(calib)
    plot_parameter_sensitivity(calib, top_n=150)
    print("Done.")