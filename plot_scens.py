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

    fig, axes = plt.subplots(ncols=3, nrows=2, figsize=(10, 6), sharey=True, sharex=True)

    for (tx_name, dur, px_name), sim in sims.items():
        label =  f'{tx_name} {dur.strip('Duration ')+'m' if dur is not None else ''}{', ' + px_name if px_name is not None else ''}' 
        axes[0,0].plot(sim.timevec[30:], sim.bv_cst1_prevalence[30:], label=label)
        axes[0,1].plot(sim.timevec[30:], sim.bv_cst3_prevalence[30:], label=label)#, label=f"{tx_name} ({dur}, {px_name})")
        axes[0,2].plot(sim.timevec[30:], sim.bv_cst4_prevalence[30:], label=label)#, label=f"{tx_name} ({dur}, {px_name})")
        axes[1,0].plot(sim.timevec[30:], sim.cst_distribution_stablecst1_prevalence[30:], label=label)
        axes[1,1].plot(sim.timevec[30:], sim.cst_distribution_stablecst3_prevalence[30:], label=label)#, label=f"{tx_name} ({dur}, {px_name})")
        axes[1,2].plot(sim.timevec[30:], sim.cst_distribution_stablecst4_prevalence[30:], label=label)#, label=f"{tx_name} ({dur}, {px_name})")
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
    
    axes[0,2].legend(title="Intervention", bbox_to_anchor=(1.05, 1))
    # axes[1].set_xlabel("Year")
    axes[0,0].set_ylabel("Prevalence")
    axes[0,0].set_title("Currently CST1")
    axes[0,1].set_title("Currently CST3")
    axes[0,2].set_title("Currently CST4")
    
    axes[1,0].set_ylabel("Prevalence")
    axes[1,0].set_title("Stable CST1")
    axes[1,1].set_title("Stable CST3")
    axes[1,2].set_title("Stable CST4")
    axes[0,0].set_ylim(0, 1)
    axes[0,1].set_ylim(0, 1)
    axes[0,2].set_ylim(0, 1)
    axes[1,0].set_ylim(0, 1)
    axes[1,1].set_ylim(0, 1)
    axes[1,2].set_ylim(0, 1)
    plt.tight_layout()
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

    plt.savefig(f"figures/bv_cases_{calib_file}.png", dpi=150)
        
    plt.figure(figsize=(10, 6))
    sns.barplot(data=df, x="px", y="ptbs", hue="label", palette="Set2")
    plt.ylabel(f"Total PTBs ({start_year}–{end_year})")
    plt.xlabel(None)
    plt.legend(title="Treatment", bbox_to_anchor=(1.05, 1), loc="upper left")
    plt.tight_layout()

    plt.savefig(f"figures/ptbs_{calib_file}.png", dpi=150)
    
def plot_cohort_sims(start_year=2025, end_year=2040, calib_file=None):
    rows = []

    fig, axes = plt.subplots(ncols=3, nrows=2, figsize=(10, 6), sharey=True, sharex=True)

    for (tx_name, dur, px_name), sim in sims.items():
        yearvec = sim.timevec
        t_start = sc.findfirst(yearvec, start_year)
        t_end = sc.findlast(yearvec, end_year)
        label =  f'{tx_name} {dur.strip('Duration ')+'m' if dur is not None else ''}{', ' + px_name if px_name is not None else ''}' 
        axes[0,0].plot(sim.timevec[t_start:], sim.cohort_tracker_cst1_prevalence[t_start:], label=label)
        axes[0,1].plot(sim.timevec[t_start:], sim.cohort_tracker_cst3_prevalence[t_start:], label=label)#, label=f"{tx_name} ({dur}, {px_name})")
        axes[0,2].plot(sim.timevec[t_start:], sim.cohort_tracker_cst4_prevalence[t_start:], label=label)#, label=f"{tx_name} ({dur}, {px_name})")
        axes[1,0].plot(sim.timevec[t_start:], sim.cohort_tracker_stablecst1_prevalence[t_start:], label=label)
        axes[1,1].plot(sim.timevec[t_start:], sim.cohort_tracker_stablecst3_prevalence[t_start:], label=label)#, label=f"{tx_name} ({dur}, {px_name})")
        axes[1,2].plot(sim.timevec[t_start:], sim.cohort_tracker_stablecst4_prevalence[t_start:], label=label)#, label=f"{tx_name} ({dur}, {px_name})")
        yearvec = sim.timevec
        t_start = sc.findfirst(yearvec, start_year)
        t_end = sc.findlast(yearvec, end_year)
        ptbs = np.sum(sim.cohort_tracker_ptbs[t_start:t_end])
        pregnancies = np.sum(sim.cohort_tracker_pregnant[t_start:t_end])
        ptb_prevalence = ptbs / pregnancies if pregnancies > 0 else 0
        rows.append(dict(
            tx=tx_name,
            duration=dur.replace("Duration ", "") if dur else None,
            px=px_name if px_name else "No Oleic Acid",
            ptbs=ptbs,
            ptb_prevalence=ptb_prevalence,
        ))
    
    axes[0,2].legend(title="Intervention", bbox_to_anchor=(1.05, 1))
    # axes[1].set_xlabel("Year")
    axes[0,0].set_ylabel("Prevalence")
    axes[0,0].set_title("Currently CST1")
    axes[0,1].set_title("Currently CST3")
    axes[0,2].set_title("Currently CST4")
    
    axes[1,0].set_ylabel("Prevalence")
    axes[1,0].set_title("Stable CST1")
    axes[1,1].set_title("Stable CST3")
    axes[1,2].set_title("Stable CST4")
    axes[0,0].set_ylim(0, 1)
    axes[0,1].set_ylim(0, 1)
    axes[0,2].set_ylim(0, 1)
    axes[1,0].set_ylim(0, 1)
    axes[1,1].set_ylim(0, 1)
    axes[1,2].set_ylim(0, 1)
    plt.tight_layout()
    plt.savefig(f"figures/cst_prev_ts_singlecohort_{calib_file}.png", dpi=150)
    

    fig, ax = plt.subplots(figsize=(10, 6))
    for (tx_name, dur, px_name), sim in sims.items():
        label =  f'{tx_name} {dur.strip('Duration ')+'m' if dur is not None else ''}{', ' + px_name if px_name is not None else ''}' 
        ptbs = sim.cohort_tracker_ptbs[t_start:-1]
        pregnancies = sim.cohort_tracker_pregnant[t_start:-1]
        ptb_prevalence = ptbs / pregnancies
        ax.plot(sim.timevec[t_start:-1], ptbs, label=label)
    ax.legend(title="Intervention", loc="upper right", ncols=3)
    ax.set_xlabel("Year")
    ax.set_ylabel("PTBs (among treated group)")
    # ax.set_ylim(top=22e3)
    sc.SIticks(ax)
    plt.savefig(f"figures/ptb_ts_singlecohort_{calib_file}.png", dpi=150)
    
    df = pd.DataFrame(rows)

    df["label"] = df.apply(
        lambda row: f"{row['tx'].replace('Treatment', '').strip()} {int(row['duration'])}m"
        if pd.notnull(row['duration'])
        else row['tx'].replace('Treatment', '').strip(),
        axis=1
    )
    df_placebo = df[df["tx"] == "Placebo"]
    df = df[df["tx"] != "Placebo"]
    
    ptbs_averted = []
    perc_ptbs_averted = []
    for i, row in df.iterrows():
        if 'Px' in row['px']:
            averted_ptbs = df_placebo[df_placebo["px"] == "Placebo Tx/Px"]["ptbs"].values[0] - row["ptbs"]
            ptbs_averted.append(averted_ptbs)
            perc_ptbs_averted.append(100*averted_ptbs / df_placebo[df_placebo["px"] == "Placebo Tx/Px"]["ptbs"].values[0])
        else:
            averted_ptbs = df_placebo[df_placebo["px"] == "No Oleic Acid"]["ptbs"].values[0] - row["ptbs"]
            ptbs_averted.append(averted_ptbs)
            perc_ptbs_averted.append(100*averted_ptbs / df_placebo[df_placebo["px"] == "No Oleic Acid"]["ptbs"].values[0])
    df["ptbs_averted"] = ptbs_averted
    df["perc_ptbs_averted"] = perc_ptbs_averted
    plt.figure(figsize=(10, 6))
    sns.barplot(data=df, x="px", y="ptbs_averted", hue="label", palette="Set2")
    plt.ylabel(f"PTBs averted relative to placebo ({start_year}–{end_year})")
    plt.xlabel(None)
    plt.legend(title="Treatment", bbox_to_anchor=(1.05, 1), loc="upper left")
    plt.tight_layout()
    plt.savefig(f"figures/ptbs_averted_single_cohort{calib_file}.png", dpi=150)

    plt.figure(figsize=(10, 6))
    sns.barplot(data=df, x="px", y="perc_ptbs_averted", hue="label", palette="Set2")
    plt.ylabel(f"Percent PTBs averted relative to placebo ({start_year}–{end_year})")
    plt.xlabel(None)
    plt.legend(title="Treatment", bbox_to_anchor=(1.05, 1), loc="upper left")
    plt.tight_layout()
    plt.savefig(f"figures/perc_ptbs_averted_single_cohort{calib_file}.png", dpi=150)
        
def plot_sensitivities(calib_file=None, start_year=2025, end_year=2035):
    
    sens_sims = sc.loadobj(f"results/sens_{calib_file}.obj")
    rows = []
    for (tx_name, dur, px_name, prenatal_screening), sim in sens_sims.items():
            
        yearvec = sim.timevec
        t_start = sc.findfirst(yearvec, start_year)
        t_end = sc.findlast(yearvec, end_year)
        ptbs = np.sum(sim.cohort_tracker_ptbs[t_start:t_end])
        pregnancies = np.sum(sim.cohort_tracker_pregnant[t_start:t_end])
        ptb_prevalence = ptbs / pregnancies if pregnancies > 0 else 0
        rows.append(dict(
            tx=tx_name,
            duration=dur if dur else None,
            px=px_name,
            prenatal_screening=prenatal_screening,
            ptbs=ptbs,
            ptb_prevalence=ptb_prevalence,
            cst1_prevalence=sim.cohort_tracker_cst1_prevalence[t_start:t_end].mean(),
            cst3_prevalence=sim.cohort_tracker_cst3_prevalence[t_start:t_end].mean(),
            cst4_prevalence=sim.cohort_tracker_cst4_prevalence[t_start:t_end].mean(),
            stable_cst1_prevalence=sim.cohort_tracker_stablecst1_prevalence[t_start:t_end].mean(),
            stable_cst3_prevalence=sim.cohort_tracker_stablecst3_prevalence[t_start:t_end].mean(),
            stable_cst4_prevalence=sim.cohort_tracker_stablecst4_prevalence[t_start:t_end].mean(),
        ))
        
    df = pd.DataFrame(rows)
    df_placebo = df[df["tx"] == "Placebo"]
    df = df[df["tx"] != "Placebo"]
    
    fig, axes = plt.subplots(ncols=3, nrows=2, figsize=(12, 6), sharey=True, sharex=True)
    sns.barplot(data=df, x="px", y="cst1_prevalence", hue="tx", ax=axes[0,0], palette="Set2")
    sns.barplot(data=df, x="px", y="cst3_prevalence", hue="tx", ax=axes[0,1], palette="Set2")
    sns.barplot(data=df, x="px", y="cst4_prevalence", hue="tx", ax=axes[0,2], palette="Set2")
    sns.barplot(data=df, x="px", y="stable_cst1_prevalence", hue="tx", ax=axes[1,0], palette="Set2")
    sns.barplot(data=df, x="px", y="stable_cst3_prevalence", hue="tx", ax=axes[1,1], palette="Set2")
    sns.barplot(data=df, x="px", y="stable_cst4_prevalence", hue="tx", ax=axes[1,2], palette="Set2")
    axes[0,0].set_title(f"Currently CST1")
    axes[0,1].set_title(f"Currently CST3")
    axes[0,2].set_title(f"Currently CST4")
    axes[1,0].set_title(f"Stable CST1")
    axes[1,1].set_title(f"Stable CST3")
    axes[1,2].set_title(f"Stable CST4")

    for ax in axes.flat:
        # remove legend
        ax.get_legend().remove()
    axes[0,2].legend(title="Treatment", loc="upper right")
    plt.ylabel(f"CST Prevalence (mean {start_year}–{end_year})")
    plt.xlabel(None)
    plt.tight_layout()
    plt.savefig(f"figures/cst_prev_sensitivity_{calib_file}.png", dpi=150)
    
    
    ptbs_averted = []
    perc_ptbs_averted = []
    for i, row in df.iterrows():
        averted_ptbs = df_placebo[df_placebo["px"] == "Placebo Tx/Px"]["ptbs"].values[0] - row["ptbs"]
        ptbs_averted.append(averted_ptbs)
        perc_ptbs_averted.append(100*averted_ptbs / df_placebo[df_placebo["px"] == "Placebo Tx/Px"]["ptbs"].values[0])
        
            
    df["ptbs_averted"] = ptbs_averted
    df["perc_ptbs_averted"] = perc_ptbs_averted
    
    p_responders = [0.1, 0.3, 0.5, 0.7, 0.9]
    
    fig, axes = plt.subplots(ncols=len(p_responders), figsize=(10, 6), sharey=True, sharex=True)
    for j, p_responder_px in enumerate(p_responders):
        df_subset = df[df["p_responder_px"] == p_responder_px]
        if df_subset.empty:
            continue
        sns.barplot(data=df_subset, x="px", y="ptbs_averted", hue="label", ax=axes[j], palette="Set2")
        axes[j].set_title(f"{p_responder_px} Stable CST3 Px Response")
        axes[j].set_ylabel("PTBs averted")
        axes[j].set_xlabel(None)
        axes[j].legend(title="Treatment", bbox_to_anchor=(1.05, 1), loc="upper left")
            # remove legend
        axes[j].get_legend().remove()
        
            
    plt.ylabel(f"PTBs averted relative to placebo ({start_year}–{end_year})")
    plt.xlabel(None)
    plt.tight_layout()
    plt.savefig(f"figures/ptbs_averted_single_cohort_sensitivity{calib_file}.png", dpi=150)

    return


if __name__ == "__main__":
    
    calib_dates = ['may29', 'jun24']
    for calib_date in ['may29']:
        calib_file = f'southafrica_calib_BV_{calib_date}'
        plot_sensitivities(calib_file=calib_file)
    
    for calib_date in ['jun24']:
        calib_file = f'southafrica_calib_BV_{calib_date}'
        sims = sc.loadobj(f"results/sims_{calib_file}.obj")
        plot_sims(calib_file=calib_file)
        
        
    for calib_date in ['jun24']:#, 'jun24']:
        calib_file = f'southafrica_calib_BV_{calib_date}'
        sims = sc.loadobj(f"results/sims_single_year_{calib_file}.obj")
        plot_cohort_sims(calib_file=calib_file)