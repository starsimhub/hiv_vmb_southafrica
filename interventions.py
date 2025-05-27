"""
HIV and BV interventionsin Kenya
"""

# %% Imports and settings
import sciris as sc
import starsim as ss
import stisim as sti
import pandas as pd
import numpy as np



# %% Interventions
def hiv_testing(time_units=None):
    """
    Define HIV products and testing interventions
    """
    scaleup_years = np.arange(1990, 2021)  # Years for testing
    years = np.arange(1990, 2041)  # Years for simulation
    n_years = len(scaleup_years)
    fsw_prob = np.concatenate(
        [np.linspace(0, 0.75, n_years), np.linspace(0.75, 0.85, len(years) - n_years)]
    )
    low_cd4_prob = np.concatenate(
        [np.linspace(0, 0.85, n_years), np.linspace(0.85, 0.95, len(years) - n_years)]
    )
    gp_prob = np.concatenate(
        [np.linspace(0, 0.5, n_years), np.linspace(0.5, 0.6, len(years) - n_years)]
    )

    # FSW agents who haven't been diagnosed or treated yet
    def fsw_eligibility(sim):
        return (
            sim.networks.structuredsexual.fsw
            & ~sim.diseases.hiv.diagnosed
            & ~sim.diseases.hiv.on_art
        )

    fsw_testing = sti.HIVTest(
        years=years,
        test_prob_data=fsw_prob,
        name="fsw_testing",
        eligibility=fsw_eligibility,
        label="fsw_testing",
        **time_units,
    )

    # Non-FSW agents who haven't been diagnosed or treated yet
    def other_eligibility(sim):
        return (
            ~sim.networks.structuredsexual.fsw
            & ~sim.diseases.hiv.diagnosed
            & ~sim.diseases.hiv.on_art
        )

    other_testing = sti.HIVTest(
        years=years,
        test_prob_data=gp_prob,
        name="other_testing",
        eligibility=other_eligibility,
        label="other_testing",
        **time_units,
    )

    # Agents whose CD4 count is below 200.
    def low_cd4_eligibility(sim):
        return (sim.diseases.hiv.cd4 < 200) & ~sim.diseases.hiv.diagnosed

    low_cd4_testing = sti.HIVTest(
        years=years,
        test_prob_data=low_cd4_prob,
        name="low_cd4_testing",
        eligibility=low_cd4_eligibility,
        label="low_cd4_testing",
        **time_units,
    )

    return fsw_testing, other_testing, low_cd4_testing

def hiv_intvs(art_coverage=0.97, time_units=None):
    n_art = pd.read_csv(f"data/n_art.csv").set_index("year")
    n_vmmc = pd.read_csv(f"data/n_vmmc.csv").set_index("year")
    fsw_testing, other_testing, low_cd4_testing = hiv_testing(time_units)
    art = sti.ART(coverage_data=n_art, future_coverage={'year': 2024, 'prop': art_coverage}, **time_units)
    vmmc = sti.VMMC(coverage_data=n_vmmc, **time_units)
    prep = sti.Prep(**time_units)
    interventions = [fsw_testing, other_testing, low_cd4_testing, art, prep, vmmc]

    return interventions

def make_intvs(art_coverage=None, mtz_coverage=None, time_units=None):
    hiv = hiv_intvs(art_coverage=art_coverage, time_units=time_units)
    mtz = sti.treat_BV(
        pars=dict(p_seek_care=ss.bernoulli(p=mtz_coverage))
        **time_units
    )
    interventions = hiv_intvs + [mtz]
    return interventions


