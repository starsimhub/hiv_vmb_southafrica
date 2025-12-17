"""
Test script for the nugent intervention
Tests the assignment of Nugent score categories based on CST states

This script demonstrates:
1. CarePathway framework for managing care-seeking behavior
2. Dynamic modification of care pathways mid-simulation
3. Multiple eligibility routes for interventions

Example of dynamic pathway modification:
- 1990-2032: Pathways do Nugent → MTZ
- 2033+: Pathways do Nugent → MTZ → LBP (with dual eligibility)
  * Route 1: All women after MTZ treatment
  * Route 2: Pregnant women with INTERMEDIATE Nugent (direct access to LBP)
"""

# %% Imports
import sys
from pathlib import Path

# Add parent directory to path to import modules
sys.path.insert(0, str(Path(__file__).parent.parent))

import sciris as sc
import starsim as ss
import numpy as np
import matplotlib.pyplot as plt
from model import make_sim_components
from interventions import nugent, NugentScore, treat_BV, CarePathway, lbp_treatment

# Create results directory for test outputs
RESULTS_DIR = Path(__file__).parent / "results_nugent"
RESULTS_DIR.mkdir(exist_ok=True)


# %% Helper functions
def analyze_nugent_distribution(sim):
    """Analyze the distribution of Nugent scores by CST and treatment integration"""
    bv = sim.diseases.bv
    nugent_intv = None
    treat_bv_intv = None
    lbp_intv = None
    pathways = []

    # Find the interventions
    for intv_name in sim.interventions:
        intv = sim.interventions[intv_name]
        if isinstance(intv, nugent):
            nugent_intv = intv
        elif isinstance(intv, treat_BV):
            treat_bv_intv = intv
        elif isinstance(intv, lbp_treatment):
            lbp_intv = intv
        elif isinstance(intv, CarePathway):
            pathways.append(intv)

    if nugent_intv is None:
        print("No nugent intervention found!")
        return

    # Get female agents
    female_uids = bv._get_uids(upper_age=None)

    if len(female_uids) == 0:
        print("No female agents found!")
        return

    # Get CST and Nugent categories
    cst_vals = bv.cst[female_uids]
    nugent_cats = nugent_intv.nugent_category[female_uids]

    print("\n" + "=" * 60)
    print("NUGENT SCORE DISTRIBUTION BY CST")
    print("=" * 60)

    for cst_type in [1, 3, 4]:
        cst_mask = cst_vals == cst_type
        cst_uids = female_uids[cst_mask]

        if len(cst_uids) == 0:
            continue

        nugent_in_cst = nugent_cats[cst_mask]

        n_normal = np.sum(nugent_in_cst == NugentScore.NORMAL)
        n_intermediate = np.sum(nugent_in_cst == NugentScore.INTERMEDIATE)
        n_bv = np.sum(nugent_in_cst == NugentScore.BV)
        total = len(nugent_in_cst)

        print(f"\nCST {cst_type} (n={total}):")
        print(f"  Normal:       {n_normal:5d} ({100*n_normal/total:5.1f}%)")
        print(f"  Intermediate: {n_intermediate:5d} ({100*n_intermediate/total:5.1f}%)")
        print(f"  BV:           {n_bv:5d} ({100*n_bv/total:5.1f}%)")

    print("\n" + "=" * 60)
    print("OUTCOMES DICTIONARY (agents tested at last timestep)")
    print("=" * 60)
    print(f"Normal:       {len(nugent_intv.outcomes[NugentScore.NORMAL])} agents")
    print(f"Intermediate: {len(nugent_intv.outcomes[NugentScore.INTERMEDIATE])} agents")
    print(f"BV:           {len(nugent_intv.outcomes[NugentScore.BV])} agents")

    # Show care pathways if present
    if len(pathways) > 0:
        print("\n" + "=" * 60)
        print("CARE PATHWAY STATISTICS")
        print("=" * 60)
        for pathway in pathways:
            print(f"\n{pathway.name}:")
            total_eligible = int(pathway.results["n_eligible"][:].sum())
            total_seeking = int(pathway.results["n_seeking_care"][:].sum())
            coverage = 100 * total_seeking / total_eligible if total_eligible > 0 else 0
            print(f"  Total eligible agents:     {total_eligible:6d}")
            print(f"  Total seeking care:        {total_seeking:6d} ({coverage:5.1f}%)")

    # Show integration with treatment
    if treat_bv_intv is not None:
        print("\n" + "=" * 60)
        print("TREATMENT INTEGRATION")
        print("=" * 60)
        n_symptomatic = len((bv.symptomatic == True).uids)
        n_nugent_bv = len(nugent_intv.outcomes[NugentScore.BV])
        print(f"Total symptomatic agents:        {n_symptomatic}")
        print(f"Nugent BV positive (eligible):   {n_nugent_bv}")
        print(
            f"Agents currently on treatment:   {len((treat_bv_intv.on_tx == True).uids)}"
        )
        if len(pathways) > 0:
            print("\nNote: Using CarePathway framework for care-seeking")
        else:
            print(
                "\nNote: treat_BV automatically uses Nugent BV outcomes for eligibility"
            )

    # Show cumulative testing results
    print("\n" + "=" * 60)
    print("CUMULATIVE TESTING RESULTS")
    print("=" * 60)
    total_tests = int(nugent_intv.results["new_tests"][:].sum())
    total_normal = int(nugent_intv.results["n_normal"][:].sum())
    total_intermediate = int(nugent_intv.results["n_intermediate"][:].sum())
    total_bv = int(nugent_intv.results["n_bv"][:].sum())
    print(f"Total Nugent tests performed:  {total_tests}")
    print(
        f"  Normal:       {total_normal:6d} ({100*total_normal/total_tests if total_tests > 0 else 0:5.1f}%)"
    )
    print(
        f"  Intermediate: {total_intermediate:6d} ({100*total_intermediate/total_tests if total_tests > 0 else 0:5.1f}%)"
    )
    print(
        f"  BV:           {total_bv:6d} ({100*total_bv/total_tests if total_tests > 0 else 0:5.1f}%)"
    )

    # Show LBP treatment statistics if present
    if lbp_intv is not None:
        print("\n" + "=" * 60)
        print("LBP TREATMENT RESULTS")
        print("=" * 60)
        total_lbp_treated = int(lbp_intv.results["new_treated"][:].sum())
        print(f"Total LBP treatments:          {total_lbp_treated}")
        print(f"Agents currently on LBP:       {len((lbp_intv.on_tx == True).uids)}")
        print(f"Note: LBP has dual eligibility routes:")
        print(f"  1. Post-MTZ treatment (sequential)")
        print(f"  2. Pregnant women with INTERMEDIATE Nugent (direct)")

    print("=" * 60)

    return {
        "cst_vals": cst_vals,
        "nugent_cats": nugent_cats,
        "female_uids": female_uids,
        "outcomes": nugent_intv.outcomes,
    }


def plot_nugent_by_cst(analysis_results):
    """Create a stacked bar plot of Nugent categories by CST"""
    if analysis_results is None:
        return

    cst_vals = analysis_results["cst_vals"]
    nugent_cats = analysis_results["nugent_cats"]

    # Calculate proportions for each CST
    cst_types = [1, 3, 4]
    proportions = {"Normal": [], "Intermediate": [], "BV": []}

    for cst_type in cst_types:
        cst_mask = cst_vals == cst_type
        if np.sum(cst_mask) == 0:
            proportions["Normal"].append(0)
            proportions["Intermediate"].append(0)
            proportions["BV"].append(0)
            continue

        nugent_in_cst = nugent_cats[cst_mask]
        total = len(nugent_in_cst)

        proportions["Normal"].append(
            100 * np.sum(nugent_in_cst == NugentScore.NORMAL) / total
        )
        proportions["Intermediate"].append(
            100 * np.sum(nugent_in_cst == NugentScore.INTERMEDIATE) / total
        )
        proportions["BV"].append(100 * np.sum(nugent_in_cst == NugentScore.BV) / total)

    # Create stacked bar plot
    fig, ax = plt.subplots(figsize=(10, 6))

    x = np.arange(len(cst_types))
    width = 0.6

    bottom = np.zeros(len(cst_types))
    colors = ["#2ecc71", "#f39c12", "#e74c3c"]  # Green, orange, red

    for category, color in zip(["Normal", "Intermediate", "BV"], colors):
        values = proportions[category]
        ax.bar(x, values, width, label=category, bottom=bottom, color=color)
        bottom += values

    ax.set_ylabel("Percentage (%)", fontsize=12)
    ax.set_xlabel("CST Type", fontsize=12)
    ax.set_title(
        "Nugent Score Category Distribution by CST", fontsize=14, fontweight="bold"
    )
    ax.set_xticks(x)
    ax.set_xticklabels([f"CST {i}" for i in cst_types])
    ax.legend(title="Nugent Category", loc="upper right")
    ax.set_ylim([0, 100])

    plt.tight_layout()
    plot_path = RESULTS_DIR / "nugent_by_cst.png"
    plt.savefig(plot_path, dpi=150)
    print(f"\nPlot saved to: {plot_path}")
    plt.show()

    return fig


def plot_intervention_timeseries(sim):
    """Plot intervention results over time"""
    # Find interventions
    nugent_intv = None
    mtz_intv = None
    lbp_intv = None

    for intv_name in sim.interventions:
        intv = sim.interventions[intv_name]
        if isinstance(intv, nugent):
            nugent_intv = intv
        elif isinstance(intv, treat_BV):
            mtz_intv = intv
        elif isinstance(intv, lbp_treatment):
            lbp_intv = intv

    if nugent_intv is None:
        print("No nugent intervention found for timeseries plot!")
        return

    # Get time vector in years
    timevec = sim.t.yearvec

    # Create figure with subplots
    fig, axes = plt.subplots(3, 1, figsize=(12, 10))

    # Plot 1: Nugent tests and outcomes
    ax1 = axes[0]
    ax1.plot(
        timevec,
        nugent_intv.results["new_tests"][:],
        label="Total Tests",
        color="#1f77b4",
        linewidth=2,
    )
    ax1.plot(
        timevec,
        nugent_intv.results["n_normal"][:],
        label="Normal",
        color="#2ecc71",
        linewidth=1.5,
        linestyle="--",
    )
    ax1.plot(
        timevec,
        nugent_intv.results["n_intermediate"][:],
        label="Intermediate",
        color="#f39c12",
        linewidth=1.5,
        linestyle="--",
    )
    ax1.plot(
        timevec,
        nugent_intv.results["n_bv"][:],
        label="BV",
        color="#e74c3c",
        linewidth=1.5,
        linestyle="--",
    )
    ax1.set_ylabel("Number per timestep", fontsize=11)
    ax1.set_title("Nugent Testing Over Time", fontsize=13, fontweight="bold")
    ax1.legend(loc="upper left", fontsize=9)
    ax1.grid(True, alpha=0.3)

    # Plot 2: MTZ treatments
    ax2 = axes[1]
    if mtz_intv is not None:
        ax2.plot(
            timevec,
            mtz_intv.results["new_treated"][:],
            label="MTZ Treatments",
            color="#9b59b6",
            linewidth=2,
        )
        ax2.set_ylabel("Number per timestep", fontsize=11)
        ax2.set_title("MTZ Treatment Over Time", fontsize=13, fontweight="bold")
        ax2.legend(loc="upper left", fontsize=9)
        ax2.grid(True, alpha=0.3)

    # Plot 3: LBP treatments (if present)
    ax3 = axes[2]
    if lbp_intv is not None:
        ax3.plot(
            timevec,
            lbp_intv.results["new_treated"][:],
            label="LBP Treatments",
            color="#e67e22",
            linewidth=2,
        )
        ax3.axvline(
            x=2033,
            color="red",
            linestyle=":",
            linewidth=1.5,
            label="LBP Introduction (2033)",
            alpha=0.7,
        )
        ax3.set_ylabel("Number per timestep", fontsize=11)
        ax3.set_title("LBP Treatment Over Time", fontsize=13, fontweight="bold")
        ax3.legend(loc="upper left", fontsize=9)
        ax3.grid(True, alpha=0.3)
    else:
        ax3.text(
            0.5,
            0.5,
            "No LBP intervention in simulation",
            ha="center",
            va="center",
            fontsize=12,
            transform=ax3.transAxes,
        )
        ax3.set_ylabel("Number per timestep", fontsize=11)
        ax3.set_title("LBP Treatment Over Time", fontsize=13, fontweight="bold")

    ax3.set_xlabel("Year", fontsize=11)

    plt.tight_layout()
    plot_path = RESULTS_DIR / "intervention_timeseries.png"
    plt.savefig(plot_path, dpi=150, bbox_inches="tight")
    print(f"Timeseries plot saved to: {plot_path}")
    plt.show()

    return fig


# %% Main
if __name__ == "__main__":

    # Settings
    seed = 1
    n_agents = 10e3  # Smaller population for testing
    start = 1990
    stop = 2035  # Extended to test LBP introduction
    verbose = 0.1
    use_lbp = True  # Add LBP treatment starting in 2033
    lbp_start_year = 2033  # Year to introduce LBP

    to_run = [
        "run_test",
        "analyze",
        "plot",
    ]

    # %% Run test simulation
    if "run_test" in to_run:
        print("\n" + "=" * 60)
        print("RUNNING TEST SIMULATION WITH NUGENT INTERVENTION")
        print("=" * 60)

        # Create simulation components with pathway framework enabled
        sim_args = make_sim_components(
            n_agents=n_agents,
            start=start,
            stop=stop,
            verbose=verbose,
            seed=seed,
            use_pathways=True,  # Enable CarePathway framework
        )

        # Dynamically extend the care pathways with LBP treatment starting in 2033
        # This demonstrates TWO routes to LBP:
        #   1. Sequential: MTZ → LBP (for women who completed MTZ treatment)
        #   2. Direct: Nugent INTERMEDIATE result → LBP (for pregnant women)
        if use_lbp:
            print(f"\nConfiguring LBP treatment starting in {lbp_start_year}...")

            # Define eligibility: TWO pathways to LBP
            def lbp_eligibility(sim):
                # Route 1: Women who just completed MTZ treatment
                mtz_intv = sim.interventions["mtz"]
                just_treated_mtz = mtz_intv.just_treated

                # Route 2: Pregnant women with INTERMEDIATE Nugent score
                nugent_intv = sim.interventions["nugent"]
                pregnancy_pathway = sim.interventions["pregnancy_screening"]

                # Get pregnant women who sought care and got INTERMEDIATE result
                pregnant_intermediate = pregnancy_pathway.seeking_care.intersect(
                    nugent_intv.outcomes[NugentScore.INTERMEDIATE]
                )

                # Combine both routes
                eligible = just_treated_mtz.union(pregnant_intermediate)

                return eligible

            # Create LBP intervention with dual eligibility
            lbp = lbp_treatment(
                pars=sc.objdict(
                    start_year=lbp_start_year,
                    p_seek_care=ss.bernoulli(p=0.9),  # 90% uptake
                ),
                eligibility=lbp_eligibility,
                name="lbp",
            )

            # Add LBP to interventions list
            sim_args["interventions"].append(lbp)

        # Create and run simulation
        sim = ss.Sim(**sim_args)
        print(f"\nSimulation created with {int(n_agents)} agents")
        print(f"Running from {start} to {stop}...")
        print("\nCare pathway configuration:")
        print("  - Symptomatic screening: 7.5% coverage → Nugent → if BV+ → MTZ")
        print("  - Pregnancy screening: 75% coverage → Nugent → if BV+ → MTZ")
        if use_lbp:
            print(f"\n  LBP treatment (starting {lbp_start_year}, 90% uptake):")
            print("    Route 1: After MTZ treatment (all pathways)")
            print("    Route 2: Direct for pregnant women with INTERMEDIATE Nugent")
        sim.run()
        print("Simulation complete!")

        # Save sim for analysis
        sim_path = RESULTS_DIR / "nugent_test_sim.obj"
        sc.saveobj(sim_path, sim)
        print(f"Simulation saved to: {sim_path}")

    # %% Analyze results
    if "analyze" in to_run:
        print("\nLoading simulation results...")
        sim_path = RESULTS_DIR / "nugent_test_sim.obj"
        sim = sc.loadobj(sim_path)

        analysis_results = analyze_nugent_distribution(sim)

        # Save analysis results
        analysis_path = RESULTS_DIR / "nugent_analysis.obj"
        sc.saveobj(analysis_path, analysis_results)
        print(f"Analysis saved to: {analysis_path}")

    # %% Plot results
    if "plot" in to_run:
        print("\nCreating plots...")

        # Load sim for timeseries plot
        sim_path = RESULTS_DIR / "nugent_test_sim.obj"
        sim = sc.loadobj(sim_path)
        plot_intervention_timeseries(sim)

        # Load analysis results for CST plot
        analysis_path = RESULTS_DIR / "nugent_analysis.obj"
        analysis_results = sc.loadobj(analysis_path)
        plot_nugent_by_cst(analysis_results)

    print("\n" + "=" * 60)
    print("TEST COMPLETE")
    print("=" * 60)
