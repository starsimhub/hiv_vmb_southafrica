"""
HIV and BV interventions in Kenya
"""

# %% Imports and settings
import sciris as sc
import starsim as ss
import stisim as sti
import pandas as pd
import numpy as np
from scipy.stats._distn_infrastructure import rv_frozen


# %% Interventions
def hiv_testing(time_units=None, year_end=2050):
    """
    Define HIV products and testing interventions
    """
    scaleup_years = np.arange(1990, 2021)  # Years for testing
    years = np.arange(1990, year_end + 1)  # Years for simulation
    n_years = len(scaleup_years)
    fsw_prob = np.concatenate(
        [np.linspace(0, 0.75, n_years), np.linspace(0.75, 0.85, len(years) - n_years)]
    )
    low_cd4_prob = np.concatenate(
        [np.linspace(0, 0.85, n_years), np.linspace(0.85, 0.95, len(years) - n_years)]
    )
    gp_prob = np.concatenate(
        [np.linspace(0, 0.5, n_years), np.linspace(0.5, 0.75, len(years) - n_years)]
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
        return (
            sim.diseases.hiv.cd4
            < 200 & ~sim.diseases.hiv.diagnosed & ~sim.diseases.hiv.on_art
        )

    low_cd4_testing = sti.HIVTest(
        years=years,
        test_prob_data=low_cd4_prob,
        name="low_cd4_testing",
        eligibility=low_cd4_eligibility,
        label="low_cd4_testing",
        **time_units,
    )

    return fsw_testing, other_testing, low_cd4_testing


def hiv_intvs(art_coverage=0.97, time_units=None, year_end=2050):
    n_art = pd.read_csv(f"data/p_art.csv").set_index("year")
    n_vmmc = pd.read_csv(f"data/n_vmmc.csv").set_index("year")
    fsw_testing, other_testing, low_cd4_testing = hiv_testing(
        time_units=time_units, year_end=year_end
    )
    art = sti.ART(
        coverage_data=n_art,
        future_coverage={"year": 2040, "prop": art_coverage},
        **time_units,
    )
    vmmc = sti.VMMC(coverage_data=n_vmmc, **time_units)
    prep = sti.Prep(**time_units)
    interventions = [fsw_testing, other_testing, low_cd4_testing, art, prep, vmmc]

    return interventions


def make_intvs(mtz_pars=None, time_units=None, year_end=2050):
    hiv = hiv_intvs(time_units=time_units, year_end=year_end)
    mtz = treat_BV(
        name="mtz",
        pars=mtz_pars,
        **time_units,
    )

    interventions = hiv + [mtz]
    return interventions


class treat_BV(ss.Intervention):
    """
    Intervention to treat BV and remove BV microbes
    """

    @staticmethod
    def p_tx_effectiveness(self, sim, uids):
        # Get the efficacy based on stable CST
        efficacy = np.full_like(
            uids, fill_value=self.pars.tx_effectiveness, dtype=float
        )
        # Calculate treatment effectiveness as a function of the number of courses
        n_courses = self.n_courses[uids]
        # Calculate the decay of treatment effect based on the number of courses
        HGT_decay = self.pars.HGT_decay
        decay_rate = (
            np.log(2) / HGT_decay if HGT_decay > 0 else 0
        )  # Avoid division by zero
        eff_redux = np.exp(-decay_rate * n_courses)
        p_tx_effect = efficacy * eff_redux  # Apply the decay to the efficacy

        return p_tx_effect

    @staticmethod
    def p_responder(self, sim, uids):
        """
        Calculate the probability of responding to treatment based on stable CST.
        """
        bv = sim.diseases.bv
        durable_cst_val = bv.durable_cst[uids]
        p_responder = np.zeros_like(uids, dtype=float)

        # Apply the treatment response probabilities based on stable CST
        p_responder[durable_cst_val == 1] = self.pars.responders["durable_cst1"]
        p_responder[durable_cst_val == 3] = self.pars.responders["durable_cst3"]

        return p_responder

    def set_responders(self):
        """
        Set responder status for agents based on responder_mode.

        Behavior:
            - 'dynamic': Re-sample ALL agents every timestep
            - 'static': Only sample newborns (born since last timestep)
        """
        sim = self.sim
        bv = sim.diseases.bv

        if self.pars.responder_mode == "dynamic":
            # Re-sample all agents every timestep
            f_uids = bv._get_uids(upper_age=None)
        elif self.pars.responder_mode == "static":
            # Only sample newborns (agents born since last timestep)
            upper_age = self.t.dt.years
            f_uids = bv._get_uids(upper_age=upper_age)
        else:
            raise ValueError(
                f"Invalid responder_mode: '{self.pars.responder_mode}'. Must be 'static' or 'dynamic'."
            )

        self.responder[f_uids] = self.p_responder.rvs(f_uids)
        return

    def __init__(self, *args, pars=None, eligibility=None, **kwargs):
        super().__init__(*args)

        self.define_pars(
            # Treatment effects
            start_year=0,  # Day to start treatment
            stop_year=None,  # Day to stop treatment
            p_seek_care=ss.bernoulli(p=0.075),  # Distribution of care-seeking behavior
            tx_delay=ss.weeks(1),  # Delay between symptoms and treatment
            tx_effect_delay=ss.weeks(1),  # Delay between treatment and effect
            tx_doses=14,  # Number of doses of treatment administered (2x/day for 7 days)
            responders=dict(
                durable_cst1=1,  # Proportion of agents with stable CST 1 who respond to treatment
                durable_cst3=0.75,  # Proportion of agents with stable CST 3 who respond to treatment
            ),
            responder_mode="dynamic",  # 'static' (fixed at birth) or 'dynamic' (re-sampled each timestep)
            tx_effectiveness=0.95,  # Effectiveness of treatment
            HGT_decay=0,  # Half-life of treatment effect decay (in number of n_courses), by default no decay
            rr_douching=0.5,  # Relative risk of stably transitioning to CST 1 due to douching
            rr_poor_menstrual_hygiene=0.5,  # Relative risk of stably transitioning to CST 1 due to poor menstrual hygiene
        ),
        self.update_pars(pars, **kwargs)
        self.eligibility = eligibility

        self.define_states(
            ss.BoolArr("responder"),  # Flag for agents who respond to treatment
            ss.FloatArr("ti_treated"),
            ss.BoolArr("on_tx"),
            ss.FloatArr("n_courses", default=0),  # Number of courses of treatment
            ss.FloatArr("ti_clearance"),
        )
        self.p_tx_effectiveness = ss.bernoulli(p=self.p_tx_effectiveness)
        self.p_responder = ss.bernoulli(p=self.p_responder)
        self.just_treated = ss.uids()  # List to track agents who have just been treated
        return

    def init_results(self):
        super().init_results()
        results = [
            ss.Result("new_doses", dtype=int, label="New doses administered"),
            ss.Result("new_treated", dtype=int, label="New people treated"),
            ss.Result(
                "tx_coverage",
                dtype=float,
                label="Treatment coverage",
                scale=False,
                summarize_by="mean",
            ),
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
        self.set_responders()  # Set responders at the start of the intervention
        return

    def check_eligibility(self):
        if self.eligibility is None:
            return (self.sim.diseases.bv.symptomatic == True).uids
        else:
            return self.eligibility(self.sim)

    def step(self):

        # Reset list of just treated agents
        self.just_treated = ss.uids()
        bv = self.sim.diseases.bv
        self.set_responders()
        if self.pars.stop_year >= self.ti >= self.pars.start_year:
            # Identify eligible agents for treatment
            eligible_inds = self.check_eligibility()
            seeks_care = self.pars.p_seek_care.filter(eligible_inds)
            if len(seeks_care):
                # Add all agents who have completed treatment to the list of just treated
                self.just_treated = seeks_care
                self.ti_treated[seeks_care] = self.ti
                bv.ti_treated[seeks_care] = self.ti
                self.on_tx[seeks_care] = True
                self.results["new_doses"][self.ti] += (
                    len(seeks_care) * self.pars.tx_doses
                )
                self.results["new_treated"][self.ti] += len(seeks_care)

                self.results["tx_coverage"][self.ti] = sti.cond_prob(
                    self.on_tx, bv.symptomatic
                )
                responders = self.responder.uids.intersect(seeks_care)
                tx_effective = self.p_tx_effectiveness.filter(responders)

                if len(tx_effective):
                    bv.clear_infection(
                        tx_effective
                    )  # Clear BV infection (also updates pregnancy module if needed)

        # Identify agents who have completed treatment
        done_treated = (self.on_tx & (self.ti_treated < self.ti)).uids
        if len(done_treated):

            self.on_tx[done_treated] = False
            bv.on_tx[done_treated] = False
            self.ti_treated[done_treated] = np.nan
            # Increment the number of courses for treated agents
            self.n_courses[done_treated] += 1

        return


class lbp_treatment(ss.Intervention):
    """
    Live biotherapeutic product (LBP) to establish Lactobacillus crispatus

    """

    @staticmethod
    def p_tx_effectiveness(self, sim, uids):
        # Get the efficacy based on stable CST
        bv = sim.diseases.bv
        durable_cst_val = bv.durable_cst[uids]
        p_tx_effect = np.zeros_like(uids, dtype=float)

        # Apply the treatment response probabilities based on current CST
        p_tx_effect[durable_cst_val == 1] = self.pars.tx_effectiveness["durable_cst1"]
        p_tx_effect[durable_cst_val == 3] = self.pars.tx_effectiveness["durable_cst3"]

        return p_tx_effect

    @staticmethod
    def p_responder(self, sim, uids):
        """
        Calculate the probability of establishing L. crispatus based on current CST.
        """
        bv = sim.diseases.bv
        cst_val = bv.cst[uids]
        p_responder = np.zeros_like(uids, dtype=float)

        # Apply the treatment response probabilities based on current CST
        p_responder[cst_val == 1] = self.pars.responders["cst1"]
        p_responder[cst_val == 3] = self.pars.responders["cst3"]
        p_responder[cst_val == 4] = self.pars.responders["cst4"]

        return p_responder

    def set_responders(self, upper_age=None):
        sim = self.sim
        bv = sim.diseases.bv
        f_uids = bv._get_uids(upper_age=upper_age)
        self.responder[f_uids] = self.p_responder.rvs(f_uids)
        return

    def __init__(self, *args, pars=None, eligibility=None, **kwargs):
        super().__init__(*args, **kwargs)

        self.define_pars(
            # Treatment effects
            start_year=0,  # Day to start treatment
            stop_year=None,  # Day to stop treatment
            p_seek_care=ss.bernoulli(
                p=0.9
            ),  # Percentage of eligible women (just got MTZ) who get LBP
            tx_doses=14,  # Number of doses of treatment administered (2x/day for 7 days)
            responders=dict(
                cst1=1,  # Proportion of agents with CST 1 who respond to treatment
                cst3=1,  # Proportion of agents with CST 3 who respond to treatment
                cst4=0.0,  # Proportion of agents with CST 4 who respond to treatment
            ),
            responder_mode="dynamic",  # 'static' (fixed at birth) or 'dynamic' (re-sampled each timestep)
            tx_effectiveness=dict(
                durable_cst1=1,  # Effectiveness of treatment in agents with stable CST 1
                durable_cst3=0.75,  # Effectiveness of treatment in agents with stable CST 3
            ),
            rr_douching=1,  # Relative risk of stably transitioning to CST 1 due to douching
            rr_poor_menstrual_hygiene=1,  # Relative risk of stably transitioning to CST 1 due to poor menstrual hygiene
            rr_durable_cst1=0.1,  # Relative risk of CST transition for those in durable CST 1 with LBP strains
            basal_crispatus=ss.bernoulli(
                p=0.95
            ),  # Probability of establishing basal crispatus among responders
            # baseline_dur_durable_cst_change=ss.months(6),
            baseline_dur_durable_cst_change=ss.lognorm_ex(
                mean=12, std=8, unit="months", strict=False
            ),  # based on preliminary LACTIN V results
            duration_threshold=ss.months(
                3
            ),  # Duration threshold for resetting original durable CST
        )
        self.update_pars(pars, **kwargs)
        self.eligibility = eligibility

        self.define_states(
            ss.BoolArr("responder"),  # Flag for agents who respond to treatment
            ss.FloatArr("ti_treated"),
            ss.FloatArr(
                "ti_lbp_effect_wane"
            ),  # Time index at which LBP effect wears off
            ss.BoolArr("on_tx"),
            ss.FloatArr("n_courses", default=0),  # Number of courses of treatment
            ss.FloatArr(
                "lbp_duration", default=np.nan
            ),  # Sampled LBP effect duration (months)
            ss.BoolArr(
                "achieved_permanent_cst1", default=False
            ),  # Duration exceeded threshold
        )
        self.p_responder = ss.bernoulli(p=self.p_responder)
        self.p_tx_effectiveness = ss.bernoulli(p=self.p_tx_effectiveness)
        self.just_treated = ss.uids()  # List to track agents who have just been treated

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
        # First check if self.pars.baseline_dur_durable_cst_change is a distribution or a fixed value
        if isinstance(self.pars.baseline_dur_durable_cst_change, ss.Dist):
            dur_durable_cst_change = self.pars.baseline_dur_durable_cst_change.rvs(uids)
        # elif isinstance(self.pars.baseline_dur_durable_cst_change, rv_frozen):
        #     dur_durable_cst_change = self.pars.baseline_dur_durable_cst_change.rvs(
        #         len(uids)
        #     )
        else:
            dur_durable_cst_change = np.full_like(
                uids, fill_value=self.pars.baseline_dur_durable_cst_change, dtype=float
            )
        # dur_durable_cst_change = self.pars.baseline_dur_durable_cst_change.rvs(
        #     len(uids)
        # )
        # # Adjust duration based on agent-specific characteristics
        # douching = self.sim.diseases.bv.douching[uids]
        # poor_hygiene = self.sim.diseases.bv.poor_menstrual_hygiene[uids]
        # dur_durable_cst_change[douching] *= self.pars.rr_douching
        # dur_durable_cst_change[poor_hygiene] *= self.pars.rr_poor_menstrual_hygiene
        return dur_durable_cst_change

    def step(self):
        # Reset list of just treated agents
        self.just_treated = ss.uids()
        bv = self.sim.diseases.bv
        if self.pars.stop_year >= self.ti >= self.pars.start_year:
            self.set_responders()  # Set responders at each step (in case of new agents or cst has changed)
            # Identify eligible agents for treatment
            eligible_inds = self.check_eligibility()
            seeks_care = self.pars.p_seek_care.filter(eligible_inds)
            if len(seeks_care):
                # Add all agents who receive treatment to the list of just treated
                self.just_treated = seeks_care
                self.ti_treated[seeks_care] = self.ti
                self.on_tx[seeks_care] = True
                self.results["new_doses"][self.ti] += (
                    len(seeks_care) * self.pars.tx_doses
                )
                self.results["new_treated"][self.ti] += len(seeks_care)
                responders = self.responder.uids.intersect(seeks_care)
                tx_effective = self.p_tx_effectiveness.filter(responders)
                # Process each CST state
                if len(tx_effective):
                    basal_crispatus = self.pars.basal_crispatus.filter(tx_effective)
                    bv.basal_crispatus[basal_crispatus] = True
                    bv.durable_cst[tx_effective] = 1
                    bv.rr_durable_cst[tx_effective] = self.pars.rr_durable_cst1
                    bv.cst[tx_effective] = 1
                    dur_durable_cst_change = self.tx_cst1_change_duration(tx_effective)

                    # NEW: Save the sampled duration for analysis and ti when LBP wears off
                    self.lbp_duration[tx_effective] = dur_durable_cst_change
                    self.ti_lbp_effect_wane[tx_effective] = np.round(
                        self.ti + dur_durable_cst_change
                    )

                    # ASSUME THAT LBP TREATMENT REPLACES ANY EXISTING DURATION
                    bv.ti_return_durable_cst[tx_effective] = np.round(
                        self.ti + dur_durable_cst_change
                    )
                    # Find those that satisfy the duration threshold to reset original durable CST
                    reset_inds = tx_effective[
                        dur_durable_cst_change >= self.pars.duration_threshold
                    ]
                    if len(reset_inds):
                        bv.orig_durable_cst[reset_inds] = 1
                        bv.orig_rr_durable_cst[reset_inds] = self.pars.rr_durable_cst1
                        # NEW: Mark who achieved permanent CST1
                        self.achieved_permanent_cst1[reset_inds] = True
                        bv.ti_return_durable_cst[reset_inds] = np.nan
                        self.ti_lbp_effect_wane[reset_inds] = np.nan

                        # print(f"\nTotal LBP treatments: {int(len(seeks_care))}")
                        # print(f"Total responders: {int(len(responders))}")
                        # print(f"  N with durations: {len(dur_durable_cst_change)}")
                        # print(f"  Mean: {np.mean(dur_durable_cst_change):.2f} months")
                        # print(f"  Min: {np.min(dur_durable_cst_change):.2f} months")
                        # print(f"  Max: {np.max(dur_durable_cst_change):.2f} months")
                        # print(f"Total achieved permanent CST1: {int(len(reset_inds))}")

            # Identify agents who have completed treatment
            done_treated = (self.on_tx & (self.ti_treated < self.ti)).uids
            if len(done_treated):
                self.on_tx[done_treated] = False
        if self.ti >= self.pars.start_year:
            # check if it's time at which lbp wnes off for any agents
            lbp_wane_inds = (self.ti_lbp_effect_wane <= self.ti).uids
            if len(lbp_wane_inds):
                bv.cst[lbp_wane_inds] = sc.dcp(bv.orig_durable_cst[lbp_wane_inds])
                bv.ti_clearance[lbp_wane_inds] = np.nan
                self.ti_lbp_effect_wane[lbp_wane_inds] = np.nan


class prevent_BV(ss.Intervention):

    def __init__(self, *args, pars=None, eligibility=None, **kwargs):
        super().__init__(*args)

        self.define_pars(
            # Prevention effects
            start_year=0,  # Day to start prevention
            stop_year=None,  # Day to stop prevention
            p_seek_care=ss.bernoulli(p=0.9),  # Distribution of care-seeking behavior
            rr_douching=1,  # Relative risk of stably transitioning to CST 1 due to douching
            rr_poor_menstrual_hygiene=1,  # Relative risk of stably transitioning to CST 1 due to poor menstrual hygiene
            p_tx_effectiveness=ss.bernoulli(p=0.95),
            dur_durable_cst_change=ss.months(6),  # Duration of stable CST change
        ),
        self.update_pars(pars, **kwargs)
        self.eligibility = eligibility

        self.define_states(
            ss.FloatArr("ti_treated"),
            ss.BoolArr("on_tx"),
        )
        return

    def cst1_change_duration(self, uids):
        """
        Calculate and set the duration of transitioning to a stable CST 1 based on
        douching and menstrual hygiene practices for individual agents.
        """
        # Baseline duration for  given CST state
        dur_durable_cst_change = np.full_like(
            uids, fill_value=self.pars.dur_durable_cst_change, dtype=float
        )
        # # Adjust duration based on agent-specific characteristics
        # douching = self.sim.diseases.bv.douching[uids]
        # poor_hygiene = self.sim.diseases.bv.poor_menstrual_hygiene[uids]
        # dur_durable_cst_change[
        #     douching
        # ] *= self.pars.rr_douching  # halves the duration of stable CST change
        # dur_durable_cst_change[
        #     poor_hygiene
        # ] *= (
        #     self.pars.rr_poor_menstrual_hygiene
        # )  # halves the duration of stable CST change
        return dur_durable_cst_change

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

    def check_eligibility(self):
        if self.eligibility is None:
            return (self.sim.people.female).uids
        else:
            return self.eligibility(self.sim)

    def step(self):
        bv = self.sim.diseases.bv
        self.just_treated = ss.uids()  # Reset list of just treated agents
        if self.pars.stop_year >= self.ti >= self.pars.start_year:
            # Identify eligible agents for prevention
            eligible_inds = self.check_eligibility()
            seeks_care = self.pars.p_seek_care.filter(eligible_inds)
            if len(seeks_care):
                self.just_treated = seeks_care
                self.ti_treated[seeks_care] = self.ti
                self.on_tx[seeks_care] = True
                responders = bv.basal_crispatus.uids.intersect(seeks_care)
                tx_effective = self.pars.p_tx_effectiveness.filter(responders)

                if len(tx_effective):
                    bv.durable_cst[tx_effective] = (
                        1  # Set durable CST to 1 for those who are effectively treated
                    )
                    bv.cst[tx_effective] = (
                        1  # Set current CST to 1 for those who are effectively treated
                    )
                    dur_durable_cst_change = self.cst1_change_duration(tx_effective)
                    # maximum of existing date and new date except for np.nan

                    bv.ti_return_durable_cst[tx_effective] = np.fmax(
                        np.round(self.ti + dur_durable_cst_change),
                        bv.ti_return_durable_cst[tx_effective],
                    )
                    self.results["new_doses"][self.ti] += len(seeks_care)
                    self.results["new_treated"][self.ti] += len(seeks_care)

                    # Update pregnancy module
                    if "pregnancy" in self.sim.demographics:

                        cst_pregnant_uids = tx_effective[
                            self.sim.demographics.pregnancy.pregnant[tx_effective]
                        ]
                        if len(cst_pregnant_uids):
                            ptb_change = cst_pregnant_uids[
                                self.sim.demographics.pregnancy.ptb[cst_pregnant_uids]
                            ]
                            if len(ptb_change):
                                # Update prognoses for those destined to have PTBs
                                self.sim.demographics.pregnancy.set_prognoses(
                                    ptb_change, bv_update=True, resample=True
                                )
                        self.sim.demographics.pregnancy.rel_sus_ptb[tx_effective] = 1

            # Identify agents who have completed treatment
            done_treated = (self.on_tx & (self.ti_treated < self.ti)).uids
            if len(done_treated):
                self.on_tx[done_treated] = False

        return
