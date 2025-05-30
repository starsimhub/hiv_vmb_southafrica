"""
HIV and BV interventions in Kenya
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
    n_art = pd.read_csv(f"data/p_art.csv").set_index("year")
    n_vmmc = pd.read_csv(f"data/n_vmmc.csv").set_index("year")
    fsw_testing, other_testing, low_cd4_testing = hiv_testing(time_units)
    art = sti.ART(coverage_data=n_art, future_coverage={'year': 2024, 'prop': art_coverage}, **time_units)
    vmmc = sti.VMMC(coverage_data=n_vmmc, **time_units)
    prep = sti.Prep(**time_units)
    interventions = [fsw_testing, other_testing, low_cd4_testing, art, prep, vmmc]

    return interventions

def make_intvs(art_coverage=None, mtz_coverage=None, time_units=None):
    hiv = hiv_intvs(art_coverage=art_coverage, time_units=time_units)
    mtz = treat_BV(
        pars=dict(p_seek_care=ss.bernoulli(p=mtz_coverage),
        **time_units)
    )
    interventions = hiv + [mtz]
    return interventions


class treat_BV(ss.Intervention):
    """
    Treat BV
    """

    def __init__(self, *args, pars=None, eligibility=None, **kwargs):
        super().__init__(*args)

        self.define_pars(
            unit="month",
            # Treatment effects
            start_year=0,  # Day to start treatment
            stop_year=None,  # Day to stop treatment
            p_seek_care=ss.bernoulli(p=0.9),  # Distribution of care-seeking behavior
            tx_delay=ss.dur(1, "week"),  # Delay between symptoms and treatment
            tx_effect_delay=ss.dur(1, "week"),  # Delay between treatment and effect
            tx_doses=14,  # Number of doses of treatment administered (2x/day for 7 days)
            tx_effectiveness=sc.objdict(
                stable_cst1=ss.bernoulli(
                    p=0.95  # Effectiveness of treatment for stably CST 1
                ),
                stable_cst3=ss.bernoulli(
                    p=0.9  # Effectiveness of treatment for stably CST 3
                ),
                stable_cst4=ss.bernoulli(
                    p=0.9  # Effectiveness of treatment for stably CST 4
                ),
            ),
            durable_cst1_change=False,
            rr_douching=0.5,  # Relative risk of stably transitioning to CST 1 due to douching
            rr_poor_menstrual_hygiene=0.5,  # Relative risk of stably transitioning to CST 1 due to poor menstrual hygiene
            baseline_dur_stable_cst_change=ss.dur(
                6, "month"
            ),  # Duration of stable CST change - based on preliminary LACTIN V results
        ),
        self.update_pars(pars, **kwargs)
        self.eligibility = eligibility

        self.define_states(
            ss.FloatArr("ti_treated"),
            ss.FloatArr("orig_CST"),
            ss.BoolArr("on_tx"),
            ss.FloatArr("n_courses"),  # Number of courses of treatment
            ss.FloatArr("ti_clearance"),
            ss.FloatArr(
                "ti_return_stable_cst"
            ),  # Timestep to return to original stable CST when post-treatment effect wanes
            ss.BoolArr(
                "post_tx_effect"
            ),  # Flag for ongoing post-treatment effect (durable CST change)
        )

        return

    def init_results(self):
        super().init_results()
        results = [
            ss.Result("new_doses", dtype=int, label="New doses administered"),
            ss.Result("new_treated", dtype=int, label="New people treated"),
        ]
        self.define_results(*results)
        return

    def init_pre(self, sim):
        if self.pars.stop_year is None:
            self.pars.stop_year = sim.t.npts - 1
        else:
            ti = sc.findfirst(sim.t.yearvec, self.pars.stop_year)
            self.pars.stop_year = ti

        if self.pars.start_year:
            ti = sc.findfirst(sim.t.yearvec, self.pars.start_year)
            self.pars.start_year = ti
        super().init_pre(sim)
        return

    def init_post(self):
        super().init_post()
        sim = self.sim
        self.orig_CST[:] = sim.diseases.bv.stable_cst

    def check_eligibility(self):
        if self.eligibility is None:
            return (self.sim.diseases.bv.ti_symptomatic == self.ti).uids
        else:
            return self.eligibility(self.sim)

    def tx_cst1_change_duration(self, uids):
        """
        Calculate and set the duration of transitioning to a stable CST 1 based on
        douching and menstrual hygiene practices for individual agents.
        """
        # Baseline duration for  given CST state
        dur_stable_cst_change = np.full_like(
            uids, fill_value=self.pars.baseline_dur_stable_cst_change, dtype=float
        )
        # Adjust duration based on agent-specific characteristics
        douching = self.sim.diseases.bv.douching[uids]
        poor_hygiene = self.sim.diseases.bv.poor_menstrual_hygiene[uids]
        dur_stable_cst_change[
            douching
        ] *= self.pars.rr_douching  # halves the duration of stable CST change
        dur_stable_cst_change[
            poor_hygiene
        ] *= (
            self.pars.rr_poor_menstrual_hygiene
        )  # halves the duration of stable CST change
        return dur_stable_cst_change

    def step(self):
        bv = self.sim.diseases.bv
        if self.pars.stop_year >= self.ti >= self.pars.start_year:
            # Identify eligible agents for treatment
            eligible_inds = self.check_eligibility()
            seeks_care = self.pars.p_seek_care.filter(eligible_inds)
            if len(seeks_care):
                self.ti_treated[seeks_care] = self.ti
                bv.ti_treated[seeks_care] = self.ti
                self.on_tx[seeks_care] = True
                bv.on_tx[seeks_care] = True
                self.results["new_doses"][self.ti] += (
                    len(seeks_care) * self.pars.tx_doses
                )
                self.results["new_treated"][self.ti] += len(seeks_care)
                self.n_courses[seeks_care] += 1

        # Identify agents who have completed treatment
        done_treated = (self.on_tx & (self.ti_treated <= self.ti)).uids
        if len(done_treated):
            self.on_tx[done_treated] = False
            bv.on_tx[done_treated] = False
            self.ti_treated[done_treated] = np.nan

            # Process each CST state
            for stable_cst_val, stable_cst_attr in zip(
                ["stable_cst1", "stable_cst3", "stable_cst4"],
                [bv.stable_cst1, bv.stable_cst3, bv.stable_cst4],
            ):
                treated_cst = done_treated.intersect(stable_cst_attr)
                if len(treated_cst):
                    # Determine treatment effectiveness
                    tx_effective = self.pars.tx_effectiveness[stable_cst_val].filter(
                        treated_cst
                    )
                    if len(tx_effective):
                        # Transition CST states
                        if stable_cst_val == "stable_cst1":
                            bv.cst[tx_effective] = 1
                        else:
                            bv.cst[tx_effective] = 3
                            if self.pars.durable_cst1_change:
                                bv.cst[tx_effective] = 1
                                if len(tx_effective):
                                    self.orig_CST[tx_effective] = bv.stable_cst[
                                        tx_effective
                                    ]
                                    bv.stable_cst[tx_effective] = 1
                                    dur_stable_cst_change = (
                                        self.tx_cst1_change_duration(tx_effective)
                                    )
                                    self.ti_return_stable_cst[tx_effective] = np.round(
                                        self.ti + dur_stable_cst_change
                                    )
                                    self.post_tx_effect[tx_effective] = True

                        # Update symptomatic and clearance times
                        bv.symptomatic[tx_effective] = False
                        self.ti_clearance[tx_effective] = np.nan
                        bv.ti_clearance[tx_effective] = np.nan

                        # Update pregnancy module
                        if "pregnancy" in self.sim.demographics:
                            self.sim.demographics.pregnancy.rel_sus_ptb[
                                tx_effective
                            ] = 1
                            cst_pregnant_uids = tx_effective[
                                self.sim.demographics.pregnancy.pregnant[tx_effective]
                            ]
                            if len(cst_pregnant_uids):
                                self.sim.demographics.pregnancy.set_prognoses(
                                    cst_pregnant_uids, bv_update=True
                                )

            # Return agents to their original CST state
            treatment_waned = (
                self.post_tx_effect & (self.ti_return_stable_cst <= self.ti)
            ).uids
            if len(treatment_waned):
                bv.stable_cst[treatment_waned] = self.orig_CST[treatment_waned]
                self.post_tx_effect[treatment_waned] = False
        return

    
