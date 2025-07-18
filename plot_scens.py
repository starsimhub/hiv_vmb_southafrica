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
    
    sims = sc.loadobj(f"results/sims_{calib_file}.obj")
    rows = []
    
    fig, ax = plt.subplots(figsize=(10, 6), sharey=True)
    sim = sims[("MTZ SOC", None, None)]
    # Compute mean prevalence of CST1, CST3, and CST4
    stable_cst1 = 100*sim.cst_distribution_stablecst1_prevalence_cst4.mean()
    stable_cst3 = 100*sim.cst_distribution_stablecst3_prevalence_cst4.mean()
    stable_cst4 = 100*sim.cst_distribution_stablecst4_prevalence_cst4.mean()
    
    stable_cst1_symp = 100*sim.cst_distribution_stablecst1_prevalence_sympcst4.mean()
    stable_cst3_symp = 100*sim.cst_distribution_stablecst3_prevalence_sympcst4.mean()
    stable_cst4_symp = 100*sim.cst_distribution_stablecst4_prevalence_sympcst4.mean()
    
    stable_cst1_asymp = 100*sim.cst_distribution_stablecst1_prevalence_asympcst4.mean()
    stable_cst3_asymp = 100*sim.cst_distribution_stablecst3_prevalence_asympcst4.mean()
    stable_cst4_asymp = 100*sim.cst_distribution_stablecst4_prevalence_asympcst4.mean()
    
    # Make dataframe for stable CST prevalence by symptomatic/asymptomatic
    df_stable_cst = pd.DataFrame({
        'CST Type': ['Stable CST1', 'Stable CST3', 'Stable CST4'],
        'All BV': [stable_cst1, stable_cst3, stable_cst4],
        'Symptomatic BV': [stable_cst1_symp, stable_cst3_symp, stable_cst4_symp],
        'Asymptomatic BV': [stable_cst1_asymp, stable_cst3_asymp, stable_cst4_asymp],
        
    })
    # Melt the dataframe to long format for seaborn
    df_stable_cst_melted = df_stable_cst.melt(id_vars='CST Type', var_name='Status', value_name='Prevalence (%)')
    # Plot mean prevalence of CST1, CST3, and CST4 by symptomatic/asymptomatic
    sns.barplot(data=df_stable_cst_melted, x='Status', y='Prevalence (%)', hue='CST Type', ax=ax, palette=['#1f77b4', '#ff7f0e', '#2ca02c'])
    #Plot mean prevalence of CST1, CST3, and CST4
    # ax.bar(["Stable CST1", "Stable CST3", "Stable CST4"], [stable_cst1, stable_cst3, stable_cst4], color=['#1f77b4', '#ff7f0e', '#2ca02c'])
    ax.set_title("Stable CST Type Distribution in BV")
    ax.set_ylabel("Prevalence (%)")
    ax.set_ylim(0, 100)
    # fig.suptitle(calib_file)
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
    for (tx_name, dur_tx, px_name, dur_px, prenatal_screening), sim in sens_sims.items():
            
        yearvec = sim.timevec
        t_start = sc.findfirst(yearvec, start_year)
        t_end = sc.findlast(yearvec, end_year-1)
        ptbs = np.sum(sim.cohort_tracker_ptbs[t_start:t_end])
        ptbs_bv = np.sum(sim.cohort_tracker_ptbs_bv[t_start:t_end])
        paf_bv = 100*ptbs_bv / ptbs if ptbs > 0 else 0
        pregnancies = np.sum(sim.cohort_tracker_pregnant[t_start:t_end])
        ptb_prevalence = 100*ptbs / pregnancies if pregnancies > 0 else 0
        n_treated = np.sum(sim.cohort_tracker_n_treated[t_start:t_end])
        print(f"tx: {tx_name}, px: {px_name}, ptb_prev: {round(ptb_prevalence,2)}%, ptb_bv_prev: {round(paf_bv,2)}%")
        if 'LBP' in tx_name:
            tx_name = tx_name.replace("LBP", f"LBP {dur_tx}m")
        if 'Oleic Acid w/' in px_name:
            px_name = px_name.replace("Oleic Acid", f"Oleic Acid {dur_px}m")
        tx_categories = {
            'No Oleic Acid': 'Syndromic', 
            f'Oleic Acid {dur_px}m w/ Tx': f'Syndromic + Oleic Acid {dur_px}m', 
            f'Oleic Acid {dur_px}m w/ Tx and Px': f'Prenatal Tx + Oleic Acid {dur_px}m',
            'Placebo Tx': 'Placebo Syndromic',
            'Placebo Tx/Px': 'Placebo Prenatal'
            }
        rows.append(dict(
            tx=tx_name,
            duration_tx=dur_tx if dur_tx else None,
            px=tx_categories[px_name],
            duration_px=dur_px if dur_px else None,
            prenatal_screening=prenatal_screening,
            n_treated=n_treated,
            ptbs=ptbs,
            paf_bv=paf_bv,
            ptb_prevalence=ptb_prevalence,
            ptb_prevalence_cst1= sim.cohort_tracker_ptb_prevalence_cst1[t_start:t_end].mean(),
            ptb_prevalence_cst3= sim.cohort_tracker_ptb_prevalence_cst3[t_start:t_end].mean(),
            ptb_prevalence_cst4= sim.cohort_tracker_ptb_prevalence_cst4[t_start:t_end].mean(),
            cst1_prevalence_short=sim.cohort_tracker_cst1_prevalence[t_start:t_start+1].mean(),
            cst3_prevalence_short=sim.cohort_tracker_cst3_prevalence[t_start:t_start+1].mean(),
            cst4_prevalence_short=sim.cohort_tracker_cst4_prevalence[t_start:t_start+1].mean(),

            cst1_prevalence=sim.cohort_tracker_cst1_prevalence[t_start:t_end].mean(),
            cst3_prevalence=sim.cohort_tracker_cst3_prevalence[t_start:t_end].mean(),
            cst4_prevalence=sim.cohort_tracker_cst4_prevalence[t_start:t_end].mean(),
            
            stable_cst1_prevalence_short=sim.cohort_tracker_stablecst1_prevalence[t_start:t_start+1].mean(),
            stable_cst3_prevalence_short=sim.cohort_tracker_stablecst3_prevalence[t_start:t_start+1].mean(),
            stable_cst4_prevalence_short=sim.cohort_tracker_stablecst4_prevalence[t_start:t_start+1].mean(),

            stable_cst1_prevalence=sim.cohort_tracker_stablecst1_prevalence[t_start:t_end].mean(),
            stable_cst3_prevalence=sim.cohort_tracker_stablecst3_prevalence[t_start:t_end].mean(),
            stable_cst4_prevalence=sim.cohort_tracker_stablecst4_prevalence[t_start:t_end].mean(),
        ))
        
    df = pd.DataFrame(rows)
    df_placebo = df[df["tx"] == "Placebo"]
    df = df[df["tx"] != "Placebo"]
    
    # Plotting the mean PTB prevalence of CST1, CST3, and CST4
    df_ptb_prev = pd.DataFrame({
        'CST Type': ['CST1', 'CST3', 'CST4'],
        'PTB Prevalence': [
            100*df['ptb_prevalence_cst1'].mean(),
            100*df['ptb_prevalence_cst3'].mean(),
            100*df['ptb_prevalence_cst4'].mean()
        ]
    })
    fig, ax = plt.subplots(figsize=(6, 8))
    # Plot the bar chart for PTB prevalence by CST type horizontally
    sns.barplot(data=df_ptb_prev, x='PTB Prevalence', y='CST Type', ax=ax, palette=['#2ca02c', '#ff7f0e',  '#1f77b4'])
    # add text labels on the right side of the bars
    for i, v in enumerate(df_ptb_prev['PTB Prevalence']):
        ax.text(v + 0.5, i, f"{v:.1f}%", ha='left', va='center')
    ax.set_title("PTB Prevalence by CST Type")
    ax.set_xlabel("PTB Prevalence (%)")
    ax.set_xlim(0, 40)
    plt.tight_layout()
    plt.savefig(f"figures/ptb_prev_cst_type_{calib_file}.png", dpi=150)
    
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
        ax.set_xlabel(None)
    axes[0,2].legend(title="Treatment", loc="upper right")
    axes[0,0].set_ylabel(f"Mean Prevalence ({start_year}–{end_year})")
    axes[1,0].set_ylabel(f"Mean Prevalence ({start_year}–{end_year})")
    plt.tight_layout()
    plt.savefig(f"figures/cst_prev_sensitivity_{calib_file}.png", dpi=150)
    
    
    ptbs_averted = []
    perc_ptbs_averted = []
    for i, row in df.iterrows():
        if row['px'] == 'Prenatal Tx + Oleic Acid':
            placebo_to_use = "Placebo Prenatal"
        else:
            placebo_to_use = 'Placebo Syndromic'
        averted_ptbs = df_placebo[df_placebo["px"] == placebo_to_use]["ptbs"].values[0] - row["ptbs"]
        ptbs_averted.append(averted_ptbs)
        perc_ptbs_averted.append(100*averted_ptbs / df_placebo[df_placebo["px"] == placebo_to_use]["ptbs"].values[0])
        
            
    df["ptbs_averted"] = ptbs_averted
    df["perc_ptbs_averted"] = perc_ptbs_averted
    
    
    fig, ax = plt.subplots(figsize=(10, 6))
    sns.barplot(data=df_placebo, x="px", y="paf_bv")
    sc.SIticks(ax)
    # Format y-axis as percentage
    ax.set_ylim(0, 100)
    ax.set_ylabel(f"PTBs associated with BV (%) ({start_year}–{end_year})")
    ax.set_xlabel(None)
    plt.tight_layout()
    plt.savefig(f"figures/paf_bv_{calib_file}.png", dpi=150)

    fig, axes = plt.subplots(ncols=2, figsize=(14, 6))
    sns.barplot(data=df, x="px", y="ptbs", hue="tx", ax=axes[0], palette="Set2")
    sns.barplot(data=df, x="px", y="perc_ptbs_averted", hue="tx", ax=axes[1], palette="Set2")
    axes[0].axhline(df_placebo[df_placebo["px"] == "Placebo Syndromic"]["ptbs"].values[0], color='red', linestyle='--', label='Placebo Syndromic')
    axes[0].text(0.5, df_placebo[df_placebo["px"] == "Placebo Syndromic"]["ptbs"].values[0] + 100,
                 'Placebo Syndromic',
                 color='red', ha='center', va='bottom')
    axes[0].axhline(df_placebo[df_placebo["px"] == "Placebo Prenatal"]["ptbs"].values[0], color='blue', linestyle='--', label='Placebo Tx/Px')
    axes[0].text(0.5, df_placebo[df_placebo["px"] == "Placebo Prenatal"]["ptbs"].values[0] + 100,
                 'Placebo Prenatal',
                 color='blue', ha='center', va='bottom')
    axes[0].set_title('PTBs')
    axes[1].set_title('Percent PTBs averted')
    axes[1].legend(title="Treatment",  loc="upper right", ncols=2)
    axes[1].set_ylim(0, 100)
            # remove legend
    axes[0].get_legend().remove()
        
    sc.SIticks(axes[0])
    axes[0].set_ylabel(f"PTBs ({start_year}–{end_year})")
    axes[1].set_ylabel(f"Percent PTBs averted relative to placebo ({start_year}–{end_year})")
    for ax in axes:
        ax.set_xlabel(None)

    plt.tight_layout()
    plt.savefig(f"figures/ptbs_averted_single_cohort_sensitivity{calib_file}.png", dpi=150)



    fig, axes = plt.subplots(ncols=3, figsize=(14, 6), sharey=True)
    sns.barplot(data=df, x="px", y="stable_cst1_prevalence", hue="tx", ax=axes[0], palette="Set2")
    sns.barplot(data=df, x="px", y="stable_cst3_prevalence", hue="tx", ax=axes[1], palette="Set2")
    sns.barplot(data=df, x="px", y="stable_cst4_prevalence", hue="tx", ax=axes[2], palette="Set2")
    axes[0].axhline(df_placebo[df_placebo["px"] == "Placebo Syndromic"]["stable_cst1_prevalence"].values[0], color='red', linestyle='--')
    axes[0].axhline(df_placebo[df_placebo["px"] == "Placebo Prenatal"]["stable_cst1_prevalence"].values[0], color='blue', linestyle='--')
    axes[1].axhline(df_placebo[df_placebo["px"] == "Placebo Syndromic"]["stable_cst3_prevalence"].values[0], color='red', linestyle='--')
    axes[1].axhline(df_placebo[df_placebo["px"] == "Placebo Prenatal"]["stable_cst3_prevalence"].values[0], color='blue', linestyle='--')
    axes[2].axhline(df_placebo[df_placebo["px"] == "Placebo Syndromic"]["stable_cst4_prevalence"].values[0], color='red', linestyle='--', label='Placebo Syndromic')
    axes[2].axhline(df_placebo[df_placebo["px"] == "Placebo Prenatal"]["stable_cst4_prevalence"].values[0], color='blue', linestyle='--', label='Placebo Prenatal')
    axes[0].set_title('Stable CST1 Prevalence')
    axes[1].set_title('Stable CST3 Prevalence')
    axes[2].set_title('Stable CST4 Prevalence')
    axes[2].legend(title="Treatment",  loc="upper left")
    for ax in axes:
        sc.SIticks(ax)
        ax.set_ylim(0, 1)
        ax.set_xlabel(None)
        ax.set_ylabel(None)
            # remove legend
    axes[0].get_legend().remove()
    axes[1].get_legend().remove()
    
    axes[0].set_ylabel(f"Mean prevalence ({start_year}–{end_year})")
    plt.xlabel(None)
    plt.tight_layout()
    plt.savefig(f"figures/stable_cst_prev_sensitivity_{calib_file}.png", dpi=150)


    fig, axes = plt.subplots(ncols=3, nrows=2, figsize=(14, 12), sharey=True)
    # First subset df by syndromic
    df_syndromic = df[(df["px"] == "Syndromic") | (df["px"] == "Syndromic + Oleic Acid")]
    sns.barplot(data=df_syndromic, x="px", y="stable_cst1_prevalence", hue="tx", ax=axes[0,0], palette="Set2")
    sns.barplot(data=df_syndromic, x="px", y="stable_cst3_prevalence", hue="tx", ax=axes[0,1], palette="Set2")
    sns.barplot(data=df_syndromic, x="px", y="stable_cst4_prevalence", hue="tx", ax=axes[0,2], palette="Set2")
    axes[0,0].axhline(df_placebo[df_placebo["px"] == "Placebo Syndromic"]["stable_cst1_prevalence"].values[0], color='red', linestyle='--')
    axes[0,1].axhline(df_placebo[df_placebo["px"] == "Placebo Syndromic"]["stable_cst3_prevalence"].values[0], color='red', linestyle='--')
    axes[0,2].axhline(df_placebo[df_placebo["px"] == "Placebo Syndromic"]["stable_cst4_prevalence"].values[0], color='red', linestyle='--', label='Placebo')
    axes[0,0].set_title('Stable CST1 Prevalence')
    axes[0,1].set_title('Stable CST3 Prevalence')
    axes[0,2].set_title('Stable CST4 Prevalence')
    
    axes[1,2].legend(title="Treatment",  loc="upper left")
    df_prenatal = df[df['px'] == 'Prenatal Tx + Oleic Acid']
    sns.barplot(data=df_prenatal, x="px", y="stable_cst1_prevalence", hue="tx", ax=axes[1,0], palette="Set2")
    sns.barplot(data=df_prenatal, x="px", y="stable_cst3_prevalence", hue="tx", ax=axes[1,1], palette="Set2")
    sns.barplot(data=df_prenatal, x="px", y="stable_cst4_prevalence", hue="tx", ax=axes[1,2], palette="Set2")
    axes[1,0].axhline(df_placebo[df_placebo["px"] == "Placebo Prenatal"]["stable_cst1_prevalence"].values[0], color='red', linestyle='--')
    axes[1,1].axhline(df_placebo[df_placebo["px"] == "Placebo Prenatal"]["stable_cst3_prevalence"].values[0], color='red', linestyle='--')
    axes[1,2].axhline(df_placebo[df_placebo["px"] == "Placebo Prenatal"]["stable_cst4_prevalence"].values[0], color='red', linestyle='--')
    # for ax in axes:
    #     sc.SIticks(ax)
    #     ax.set_ylim(0, 1)
    #     ax.set_xlabel(None)
    #     ax.set_ylabel(None)
            # remove legend
    axes[0,0].get_legend().remove()
    axes[0,1].get_legend().remove()
    axes[0,2].legend(title="Treatment", loc="upper right")
    axes[1,0].get_legend().remove()
    axes[1,1].get_legend().remove()
    axes[1,2].get_legend().remove()
    
    axes[0,0].set_ylabel(f"Mean prevalence ({start_year}–{end_year})")
    axes[1,0].set_ylabel(f"Mean prevalence ({start_year}–{end_year})")
    plt.xlabel(None)
    plt.tight_layout()
    plt.savefig(f"figures/stable_cst_prev_sensitivity_v2_{calib_file}.png", dpi=150)


    fig, axes = plt.subplots(ncols=3, nrows=2, figsize=(14, 12), sharey=True)
    # First subset df by syndromic
    df_syndromic = df[(df["px"] == "Syndromic") | (df["px"] == "Syndromic + Oleic Acid")]
    sns.barplot(data=df_syndromic, x="px", y="stable_cst1_prevalence_short", hue="tx", ax=axes[0,0], palette="Set2")
    sns.barplot(data=df_syndromic, x="px", y="stable_cst3_prevalence_short", hue="tx", ax=axes[0,1], palette="Set2")
    sns.barplot(data=df_syndromic, x="px", y="stable_cst4_prevalence_short", hue="tx", ax=axes[0,2], palette="Set2")
    axes[0,0].axhline(df_placebo[df_placebo["px"] == "Placebo Syndromic"]["stable_cst1_prevalence_short"].values[0], color='red', linestyle='--')
    axes[0,1].axhline(df_placebo[df_placebo["px"] == "Placebo Syndromic"]["stable_cst3_prevalence_short"].values[0], color='red', linestyle='--')
    axes[0,2].axhline(df_placebo[df_placebo["px"] == "Placebo Syndromic"]["stable_cst4_prevalence_short"].values[0], color='red', linestyle='--', label='Placebo')
    axes[0,0].set_title('Stable CST1 Prevalence')
    axes[0,1].set_title('Stable CST3 Prevalence')
    axes[0,2].set_title('Stable CST4 Prevalence')
    
    axes[1,2].legend(title="Treatment",  loc="upper left")
    df_prenatal = df[df['px'] == 'Prenatal Tx + Oleic Acid']
    sns.barplot(data=df_prenatal, x="px", y="stable_cst1_prevalence_short", hue="tx", ax=axes[1,0], palette="Set2")
    sns.barplot(data=df_prenatal, x="px", y="stable_cst3_prevalence_short", hue="tx", ax=axes[1,1], palette="Set2")
    sns.barplot(data=df_prenatal, x="px", y="stable_cst4_prevalence_short", hue="tx", ax=axes[1,2], palette="Set2")
    axes[1,0].axhline(df_placebo[df_placebo["px"] == "Placebo Prenatal"]["stable_cst1_prevalence_short"].values[0], color='red', linestyle='--')
    axes[1,1].axhline(df_placebo[df_placebo["px"] == "Placebo Prenatal"]["stable_cst3_prevalence_short"].values[0], color='red', linestyle='--')
    axes[1,2].axhline(df_placebo[df_placebo["px"] == "Placebo Prenatal"]["stable_cst4_prevalence_short"].values[0], color='red', linestyle='--')
    # for ax in axes:
    #     sc.SIticks(ax)
    #     ax.set_ylim(0, 1)
    #     ax.set_xlabel(None)
    #     ax.set_ylabel(None)
            # remove legend
    axes[0,0].get_legend().remove()
    axes[0,1].get_legend().remove()
    axes[0,2].legend(title="Treatment", loc="upper right")
    axes[1,0].get_legend().remove()
    axes[1,1].get_legend().remove()
    axes[1,2].get_legend().remove()
    
    axes[0,0].set_ylabel(f"Mean prevalence ({start_year}–{start_year+1})")
    axes[1,0].set_ylabel(f"Mean prevalence ({start_year}–{start_year+1})")
    plt.xlabel(None)
    plt.tight_layout()
    plt.savefig(f"figures/stable_cst_prev_short_sensitivity_{calib_file}.png", dpi=150)

    fig, axes = plt.subplots(ncols=3, nrows=2, figsize=(14, 12), sharey=True)
    # First subset df by syndromic
    df_syndromic = df[(df["px"] == "Syndromic") | (df["px"] == "Syndromic + Oleic Acid")]
    sns.barplot(data=df_syndromic, x="px", y="cst1_prevalence", hue="tx", ax=axes[0,0], palette="Set2")
    sns.barplot(data=df_syndromic, x="px", y="cst3_prevalence", hue="tx", ax=axes[0,1], palette="Set2")
    sns.barplot(data=df_syndromic, x="px", y="cst4_prevalence", hue="tx", ax=axes[0,2], palette="Set2")
    axes[0,0].axhline(df_placebo[df_placebo["px"] == "Placebo Syndromic"]["cst1_prevalence"].values[0], color='red', linestyle='--')
    axes[0,1].axhline(df_placebo[df_placebo["px"] == "Placebo Syndromic"]["cst3_prevalence"].values[0], color='red', linestyle='--')
    axes[0,2].axhline(df_placebo[df_placebo["px"] == "Placebo Syndromic"]["cst4_prevalence"].values[0], color='red', linestyle='--', label='Placebo')
    axes[0,0].set_title('Current CST1 Prevalence')
    axes[0,1].set_title('Current CST3 Prevalence')
    axes[0,2].set_title('Current CST4 Prevalence')
    
    axes[1,2].legend(title="Treatment",  loc="upper left")
    df_prenatal = df[df['px'] == 'Prenatal Tx + Oleic Acid']
    sns.barplot(data=df_prenatal, x="px", y="cst1_prevalence", hue="tx", ax=axes[1,0], palette="Set2")
    sns.barplot(data=df_prenatal, x="px", y="cst3_prevalence", hue="tx", ax=axes[1,1], palette="Set2")
    sns.barplot(data=df_prenatal, x="px", y="cst4_prevalence", hue="tx", ax=axes[1,2], palette="Set2")
    axes[1,0].axhline(df_placebo[df_placebo["px"] == "Placebo Prenatal"]["cst1_prevalence"].values[0], color='red', linestyle='--')
    axes[1,1].axhline(df_placebo[df_placebo["px"] == "Placebo Prenatal"]["cst3_prevalence"].values[0], color='red', linestyle='--')
    axes[1,2].axhline(df_placebo[df_placebo["px"] == "Placebo Prenatal"]["cst4_prevalence"].values[0], color='red', linestyle='--')
    # for ax in axes:
    #     sc.SIticks(ax)
    #     ax.set_ylim(0, 1)
    #     ax.set_xlabel(None)
    #     ax.set_ylabel(None)
            # remove legend
    axes[0,0].get_legend().remove()
    axes[0,1].get_legend().remove()
    axes[0,2].legend(title="Treatment", loc="upper right")
    axes[1,0].get_legend().remove()
    axes[1,1].get_legend().remove()
    axes[1,2].get_legend().remove()
    
    axes[0,0].set_ylabel(f"Mean prevalence ({start_year}–{end_year})")
    axes[1,0].set_ylabel(f"Mean prevalence ({start_year}–{end_year})")
    plt.xlabel(None)
    plt.tight_layout()
    plt.savefig(f"figures/cst_prev_sensitivity_v2_{calib_file}.png", dpi=150)

    return


if __name__ == "__main__":
    
    calib_dates = ['may29', 'jun24']
    for calib_date in ['may29']:
        calib_file = f'southafrica_calib_BV_{calib_date}'
        calib_file='july18'
        plot_sensitivities(calib_file=calib_file)
    
    for calib_date in ['may29', 'jun24']:
        calib_file = f'southafrica_calib_BV_{calib_date}'
        plot_sims(calib_file=calib_file)
        
        
    for calib_date in ['jun24']:#, 'jun24']:
        calib_file = f'southafrica_calib_BV_{calib_date}'
        sims = sc.loadobj(f"results/sims_single_year_{calib_file}.obj")
        plot_cohort_sims(calib_file=calib_file)