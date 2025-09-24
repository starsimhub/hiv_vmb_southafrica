# %% Imports and settings
import sciris as sc
import pylab as pl
import numpy as np
import pandas as pd

location = "southafrica"


def get_y(df, which, rname):
    if which == "single":
        y = df[rname]
    elif which == "multi":
        y = df[(rname, "50%")]
    return y


def plot_hiv_sims(
    df,
    start_year=2000,
    end_year=2025,
    which="single",
    percentile_pairs=[[0.1, 0.99]],
    title="hiv_plots",
):
    """Create quantile or individual plots of HIV epi dynamics"""
    fig, axes = pl.subplots(2, 3, figsize=(18, 7))
    axes = axes.ravel()
    alphas = np.linspace(0.2, 0.5, len(percentile_pairs))

    hiv_data = pd.read_csv(f"data/{location}_calib_data.csv")
    hiv_data = hiv_data.loc[(hiv_data.time >= start_year) & (hiv_data.time <= end_year)]

    dfplot = df.loc[(df.timevec >= start_year) & (df.timevec <= end_year)]
    dfplot = dfplot.set_index("timevec")
    x = dfplot.index
    pn = 0

    # Population size
    ax = axes[pn]
    resname = "n_alive"
    ax.scatter(hiv_data.time, hiv_data[resname], color="k", label="Data")
    y = get_y(dfplot, which, resname)
    (line,) = ax.plot(x, y, label="Modeled")
    if which == "multi":
        for idx, percentile_pair in enumerate(percentile_pairs):
            yl = dfplot[(resname, f"{percentile_pair[0]:.0%}")]
            yu = dfplot[(resname, f"{percentile_pair[1]:.0%}")]
            ax.fill_between(x, yl, yu, alpha=alphas[idx], facecolor=line.get_color())
    ax.set_title("Population size")
    ax.legend(frameon=False)
    sc.SIticks(ax)
    ax.set_ylim(bottom=0)
    pn += 1

    # PLHIV
    ax = axes[pn]
    resname = "hiv_n_infected"
    ax.scatter(hiv_data.time, hiv_data[resname], label="Data", color="k")
    y = get_y(dfplot, which, resname)
    (line,) = ax.plot(x, y, label="PLHIV")
    if which == "multi":
        for idx, percentile_pair in enumerate(percentile_pairs):
            yl = dfplot[(resname, f"{percentile_pair[0]:.0%}")]
            yu = dfplot[(resname, f"{percentile_pair[1]:.0%}")]
            ax.fill_between(x, yl, yu, alpha=alphas[idx], facecolor=line.get_color())
    ax.set_title("PLHIV")
    ax.set_ylim(bottom=0)
    sc.SIticks(ax=ax)
    pn += 1

    # HIV prevalence
    ax = axes[pn]
    resname = "hiv_prevalence_15_49"
    ax.scatter(hiv_data.time, hiv_data[resname] * 100, label="Data", color="k")
    y = get_y(dfplot, which, resname)
    (line,) = ax.plot(x, y * 100, label="Prevalence")
    if which == "multi":
        for idx, percentile_pair in enumerate(percentile_pairs):
            yl = dfplot[(resname, f"{percentile_pair[0]:.0%}")]
            yu = dfplot[(resname, f"{percentile_pair[1]:.0%}")]
            ax.fill_between(
                x, yl * 100, yu * 100, alpha=alphas[idx], facecolor=line.get_color()
            )
    ax.set_title("HIV prevalence (%)")
    ax.set_ylim(bottom=0)
    pn += 1

    # Infections
    ax = axes[pn]
    resname = "hiv_new_infections"
    ax.scatter(hiv_data.time, hiv_data[resname], label="UNAIDS", color="k")
    y = get_y(dfplot, which, resname)
    (line,) = ax.plot(x, y, label="HIV infections")
    if which == "multi":
        for idx, percentile_pair in enumerate(percentile_pairs):
            yl = dfplot[(resname, f"{percentile_pair[0]:.0%}")]
            yu = dfplot[(resname, f"{percentile_pair[1]:.0%}")]
            ax.fill_between(x, yl, yu, alpha=alphas[idx], facecolor=line.get_color())
    ax.set_title("HIV infections")
    ax.set_ylim(bottom=0)
    sc.SIticks(ax=ax)
    pn += 1

    # HIV deaths
    ax = axes[pn]
    resname = "hiv_new_deaths"
    ax.scatter(hiv_data.time, hiv_data[resname], label="UNAIDS", color="k")
    y = get_y(dfplot, which, resname)
    (line,) = ax.plot(x, y, label="HIV deaths")
    if which == "multi":
        for idx, percentile_pair in enumerate(percentile_pairs):
            yl = dfplot[(resname, f"{percentile_pair[0]:.0%}")]
            yu = dfplot[(resname, f"{percentile_pair[1]:.0%}")]
            ax.fill_between(
                x[:-1], yl[:-1], yu[:-1], alpha=alphas[idx], facecolor=line.get_color()
            )
    ax.set_title("HIV-related deaths")
    ax.set_ylim(bottom=0)
    sc.SIticks(ax=ax)
    pn += 1

    # 90-90-90
    ax = axes[pn]
    ax.scatter(hiv_data.time, hiv_data["hiv_n_infected"], color="k")  # label='UNAIDS',
    resnames = {
        "PLHIV": "hiv_n_infected",
        "Dx": "hiv_n_diagnosed",
        "Treated": "hiv_n_on_art",
    }
    for rlabel, rname in resnames.items():
        y = get_y(dfplot, which, rname)
        ax.plot(x, y, label=rlabel)
    ax.set_title("Diagnosed and treated")
    ax.legend(frameon=False)
    ax.set_ylim(bottom=0)
    sc.SIticks(ax=ax)
    pn += 1

    sc.figlayout()
    sc.savefig("figures/" + title + str(start_year) + "_" + which + ".png", dpi=100)

    return fig


# %% Run as a script
if __name__ == "__main__":

    n_results = 100

    percentile_pairs = [
        [0.01, 0.99],
        [0.05, 0.95],
        [0.25, 0.75],
    ]  # Order by wide to narrow (for alpha shading in plots)
    percentiles = [
        percentile
        for percentile_pair in percentile_pairs
        for percentile in percentile_pair
    ]

    make_stats = True
    do_plot = True

    if make_stats:
        cal = sc.loadobj("results/southafrica_calib_network_sep19.obj")
        df = cal.resdf
        df_stats = df.groupby(df.time).describe(percentiles=percentiles)
        sc.saveobj(f"results/southafrica_calib_stats.df", df_stats)

    if do_plot:
        df_stats = sc.loadobj("results/southafrica_calib_stats.df")
        df_stats["timevec"] = df_stats.index
        plot_hiv_sims(
            df_stats,
            start_year=1990,
            end_year=2040,
            which="multi",
            percentile_pairs=percentile_pairs,
            title="hiv_calib",
        )

    best_pars = cal.df.iloc[0].to_dict()

    # Get posteriors
    par_stats = cal.df.describe(percentiles=[0.05, 0.95])
    pars = [p for p in par_stats.columns if p not in ["index", "mismatch"]]
    for p in pars:
        print(
            f'{p}: {par_stats[p]["mean"]:.3f} ({par_stats[p]["5%"]:.3f}–{par_stats[p]["95%"]:.3f})'
        )

    print("Done.")
