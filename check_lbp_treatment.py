"""Quick diagnostic to check LBP treatment in test_pregnancy_timing simulation"""

import numpy as np
import sciris as sc
import starsim as ss
from model import make_sim_components, time_units, load_calib_pars
from interventions import lbp_treatment, treat_BV
from analyzers import cohort_tracker

# Load calibrated parameters
calib = sc.loadobj("results/southafrica_calib_BV_sep29.obj")
calib_pars = load_calib_pars(calib, i=0)
calib_pars["vmb_pars"]["p_cst_change"]["cst3"] = 0.06
calib_pars["vmb_pars"]["rr_sex"] = 2.0
calib_pars["vmb_pars"]["rr_durable_cst1"] = 1

# Setup simulation
sim_args = make_sim_components(
    n_agents=100e3, verbose=0, start=2010, stop=2026, **calib_pars
)


def all_pregnant_women(sim):
    pregnancy = sim.demographics.pregnancy
    just_pregnant = pregnancy.ti_pregnant == sim.ti
    return just_pregnant.uids


# Setup MTZ
mtz = treat_BV(
    name="mtz",
    eligibility=all_pregnant_women,
    pars=sc.mergedicts(
        calib_pars["mtz_pars"],
        sc.objdict(start_year=2025, stop_year=2025, p_seek_care=ss.bernoulli(p=1)),
    ),
    **time_units,
)
sim_args["interventions"][6] = mtz

# Setup cohort tracker
cohort_tracker_analyzer = cohort_tracker(
    start_year=2025, start_beginning=True, who_to_track=all_pregnant_women
)
sim_args["analyzers"] += [cohort_tracker_analyzer]
to_treat = lambda sim: sim.interventions["mtz"].just_treated

# Setup LBP with 2m threshold
lbp = lbp_treatment(
    pars=sc.objdict(
        start_year=2025,
        stop_year=2025,
        p_seek_care=ss.bernoulli(p=1),
        # baseline_dur_durable_cst_change=ss.months(6),
    ),
    eligibility=to_treat,
    name="lbp",
)
# lbp.pars["tx_effectiveness"]["durable_cst3"] = 1.0
# lbp.pars["duration_threshold"] = ss.months(2)
sim_args["interventions"] += [lbp]

# Run simulation
print("Running simulation...")
sim = ss.Sim(**sim_args)
sim.run()

# Check durable_cst distribution among pregnant women
year_2025_idx = sc.findfirst(sim.t.yearvec, 2025)
pregnancy = sim.demographics.pregnancy
bv = sim.diseases.bv

# Find women who were pregnant in 2025
pregnant_2025 = (pregnancy.ti_pregnant >= year_2025_idx) & (
    pregnancy.ti_pregnant < year_2025_idx + 12
)
durable_cst_pregnant = bv.durable_cst[pregnant_2025.uids]

print("\n" + "=" * 80)
print("DURABLE_CST DISTRIBUTION AMONG PREGNANT WOMEN IN 2025")
print("=" * 80)
print(f"Total pregnant in 2025: {len(pregnant_2025.uids)}")
print(
    f"  durable_cst = 1: {np.sum(durable_cst_pregnant == 1)} ({np.mean(durable_cst_pregnant == 1)*100:.1f}%)"
)
print(
    f"  durable_cst = 3: {np.sum(durable_cst_pregnant == 3)} ({np.mean(durable_cst_pregnant == 3)*100:.1f}%)"
)
print(
    f"  Other values: {np.sum((durable_cst_pregnant != 1) & (durable_cst_pregnant != 3))}"
)

# Also check current CST distribution (not durable_cst)
cst_pregnant = bv.cst[pregnant_2025.uids]
print(f"\nCurrent CST distribution among pregnant women in 2025:")
print(f"  CST = 1: {np.sum(cst_pregnant == 1)} ({np.mean(cst_pregnant == 1)*100:.1f}%)")
print(f"  CST = 3: {np.sum(cst_pregnant == 3)} ({np.mean(cst_pregnant == 3)*100:.1f}%)")
print(f"  CST = 4: {np.sum(cst_pregnant == 4)} ({np.mean(cst_pregnant == 4)*100:.1f}%)")
print(
    f"  Other: {np.sum((cst_pregnant != 1) & (cst_pregnant != 3) & (cst_pregnant != 4))}"
)

print("\nKEY INSIGHT: responder probability is based on CST (not durable_cst)!")
print(f"  CST4 women have 0% responder probability by default")

# Check LBP intervention results
lbp_intv = sim.interventions["lbp"]
print("\n" + "=" * 80)
print("LBP TREATMENT DIAGNOSTIC")
print("=" * 80)

print(f"\nTotal LBP treatments: {int(np.sum(lbp_intv.results['new_treated'][:]))}")
print(f"Total responders (ever): {int(np.sum(lbp_intv.responder[:]))}")
print(
    f"Total with non-NaN durations: {int(np.sum(~np.isnan(lbp_intv.lbp_duration[:])))}"
)
print(
    f"Total achieved permanent CST1: {int(np.sum(lbp_intv.achieved_permanent_cst1[:]))}"
)

# Check what's happening with durations
treated_mask = ~np.isnan(lbp_intv.lbp_duration[:])
if np.any(treated_mask):
    durations = lbp_intv.lbp_duration[treated_mask]
    print(f"\nDuration statistics:")
    print(f"  N with durations: {len(durations)}")
    print(f"  Mean: {np.mean(durations):.2f} months")
    print(f"  Min: {np.min(durations):.2f} months")
    print(f"  Max: {np.max(durations):.2f} months")
else:
    print("\nWARNING: No durations sampled! All lbp_duration values are NaN")
    print("This means the LBP treatment is not reaching the duration sampling code.")
    print("\nPossible reasons:")
    print("  1. No one is a responder")
    print("  2. Responders don't pass p_tx_effectiveness check")
    print("  3. tx_effective list is empty")

# Compare inflammation scores between permanent vs reverting women
print("\n" + "=" * 80)
print("INFLAMMATION ANALYSIS: PERMANENT vs REVERTING")
print("=" * 80)

# Get women who were treated with LBP and were pregnant
lbp_treated_mask = ~np.isnan(lbp_intv.lbp_duration[:])
lbp_treated_uids = np.where(lbp_treated_mask)[0]

# Filter to only those who were pregnant in 2025
lbp_treated_pregnant = np.intersect1d(lbp_treated_uids, pregnant_2025.uids)

if len(lbp_treated_pregnant) > 0:
    # Split into permanent vs reverting
    permanent_mask = lbp_intv.achieved_permanent_cst1[lbp_treated_pregnant]
    permanent_uids = lbp_treated_pregnant[permanent_mask]
    reverting_uids = lbp_treated_pregnant[~permanent_mask]

    print(f"\nTotal LBP-treated pregnant women: {len(lbp_treated_pregnant)}")
    print(f"  Achieved permanent CST1: {len(permanent_uids)} ({len(permanent_uids)/len(lbp_treated_pregnant)*100:.1f}%)")
    print(f"  Reverted (temporary): {len(reverting_uids)} ({len(reverting_uids)/len(lbp_treated_pregnant)*100:.1f}%)")

    # Get inflammation scores at delivery
    inflammation_permanent = pregnancy.inflammation_score[permanent_uids]
    inflammation_reverting = pregnancy.inflammation_score[reverting_uids]

    print(f"\nInflammation scores at end of simulation:")
    print(f"  Permanent CST1:")
    print(f"    Mean: {np.mean(inflammation_permanent):.2f}")
    print(f"    Median: {np.median(inflammation_permanent):.2f}")
    print(f"    Min: {np.min(inflammation_permanent):.2f}")
    print(f"    Max: {np.max(inflammation_permanent):.2f}")

    print(f"  Reverting (temporary):")
    print(f"    Mean: {np.mean(inflammation_reverting):.2f}")
    print(f"    Median: {np.median(inflammation_reverting):.2f}")
    print(f"    Min: {np.min(inflammation_reverting):.2f}")
    print(f"    Max: {np.max(inflammation_reverting):.2f}")

    # Check PTB outcomes
    ptb_permanent = pregnancy.ptb[permanent_uids]
    ptb_reverting = pregnancy.ptb[reverting_uids]

    print(f"\nPTB outcomes:")
    print(f"  Permanent CST1: {np.sum(ptb_permanent)} PTBs / {len(permanent_uids)} deliveries ({np.mean(ptb_permanent)*100:.1f}%)")
    print(f"  Reverting: {np.sum(ptb_reverting)} PTBs / {len(reverting_uids)} deliveries ({np.mean(ptb_reverting)*100:.1f}%)")

    # Check current CST and durable_cst at end of simulation
    cst_permanent = bv.cst[permanent_uids]
    cst_reverting = bv.cst[reverting_uids]
    durable_cst_permanent = bv.durable_cst[permanent_uids]
    durable_cst_reverting = bv.durable_cst[reverting_uids]

    print(f"\nCST status at end of simulation:")
    print(f"  Permanent group - current CST:")
    print(f"    CST1: {np.sum(cst_permanent == 1)} ({np.mean(cst_permanent == 1)*100:.1f}%)")
    print(f"    CST3: {np.sum(cst_permanent == 3)} ({np.mean(cst_permanent == 3)*100:.1f}%)")
    print(f"    CST4: {np.sum(cst_permanent == 4)} ({np.mean(cst_permanent == 4)*100:.1f}%)")

    print(f"  Reverting group - current CST:")
    print(f"    CST1: {np.sum(cst_reverting == 1)} ({np.mean(cst_reverting == 1)*100:.1f}%)")
    print(f"    CST3: {np.sum(cst_reverting == 3)} ({np.mean(cst_reverting == 3)*100:.1f}%)")
    print(f"    CST4: {np.sum(cst_reverting == 4)} ({np.mean(cst_reverting == 4)*100:.1f}%)")

    print(f"\n  Permanent group - durable_cst:")
    print(f"    durable_cst=1: {np.sum(durable_cst_permanent == 1)} ({np.mean(durable_cst_permanent == 1)*100:.1f}%)")
    print(f"    durable_cst=3: {np.sum(durable_cst_permanent == 3)} ({np.mean(durable_cst_permanent == 3)*100:.1f}%)")

    print(f"  Reverting group - durable_cst:")
    print(f"    durable_cst=1: {np.sum(durable_cst_reverting == 1)} ({np.mean(durable_cst_reverting == 1)*100:.1f}%)")
    print(f"    durable_cst=3: {np.sum(durable_cst_reverting == 3)} ({np.mean(durable_cst_reverting == 3)*100:.1f}%)")
else:
    print("\nNo LBP-treated pregnant women found!")
