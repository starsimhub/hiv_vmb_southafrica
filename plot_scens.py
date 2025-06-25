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

def plot_sims(start_year=2025, end_year=2040, calib_file=None):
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
    
    
    fig, axes = plt.subplots(ncols=3, figsize=(10, 6), sharey=True)

    for (tx_name, dur, px_name), sim in sims.items():
        label =  f'{tx_name} {dur.strip('Duration ')+'m' if dur is not None else ''}{', ' + px_name if px_name is not None else ''}' 
        axes[0].plot(sim.timevec[30:], sim.cst_distribution_stablecst1_prevalence[30:], label=label)
        axes[1].plot(sim.timevec[30:], sim.cst_distribution_stablecst3_prevalence[30:], label=label)#, label=f"{tx_name} ({dur}, {px_name})")
        axes[2].plot(sim.timevec[30:], sim.cst_distribution_stablecst4_prevalence[30:], label=label)#, label=f"{tx_name} ({dur}, {px_name})")
        yearvec = sim.timevec
    
    axes[2].legend(title="Intervention", loc="upper right", ncols=3)
    # axes[1].set_xlabel("Year")
    axes[0].set_ylabel("Prevalence")
    axes[0].set_title("Stable CST1")
    axes[1].set_title("Stable CST3")
    axes[2].set_title("Stable CST4")
    for ax in axes:
        ax.set_xlabel("Year")
        ax.set_ylim(0, 1)
        sc.SIticks(ax)
    plt.savefig(f"figures/stablecst_prev_ts_{calib_file}.png", dpi=150)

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

    plt.savefig(f"figures/bv_cases_{calib_file}.png", dpi=150)
        
    plt.figure(figsize=(10, 6))
    sns.barplot(data=df, x="px", y="ptbs", hue="label", palette="Set2")
    plt.ylabel(f"Total PTBs ({start_year}–{end_year})")
    plt.xlabel(None)
    plt.legend(title="Treatment", bbox_to_anchor=(1.05, 1), loc="upper left")
    plt.tight_layout()

    plt.savefig(f"figures/ptbs_{calib_file}.png", dpi=150)
        
        

if __name__ == "__main__":
    calib_file = 'southafrica_calib_BV_may29'
    sims = sc.loadobj(f"results/sims_{calib_file}.obj")
    plot_sims(calib_file=calib_file)