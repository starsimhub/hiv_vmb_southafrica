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

def make_intvs(mtz_pars=None, art_coverage=None, time_units=None):
    hiv = hiv_intvs(art_coverage=art_coverage, time_units=time_units)
    mtz = treat_BV(pars=mtz_pars, **time_units)
    
    interventions = hiv + [mtz]
    return interventions 


class treat_BV(ss.Intervention):
    """
    Treat BV
    """

    @staticmethod
    def p_tx_effectiveness(self, sim, uids):
        # Get the efficacy based on stable CST
        efficacy = np.full_like(uids, fill_value=self.pars.tx_effectiveness, dtype=float)
        # Calculate treatment effectiveness as a function of the number of courses
        n_courses = self.n_courses[uids]
        # Calculate the decay of treatment effect based on the number of courses
        HGT_decay = self.pars.HGT_decay
        decay_rate = np.log(2) / HGT_decay if HGT_decay > 0 else 0  # Avoid division by zero
        eff_redux = np.exp(-decay_rate * n_courses)
        p_tx_effect = efficacy * eff_redux  # Apply the decay to the efficacy
                
        return p_tx_effect
    
    @staticmethod
    def p_responder(self, sim, uids):
        """
        Calculate the probability of responding to treatment based on stable CST.
        """
        bv = sim.diseases.bv
        stable_cst_val = bv.stable_cst[uids]
        p_responder = np.zeros_like(uids, dtype=float)
        
        # Apply the treatment response probabilities based on stable CST
        p_responder[stable_cst_val == 1] = self.pars.responders["stable_cst1"]
        p_responder[stable_cst_val == 3] = self.pars.responders["stable_cst3"]
        p_responder[stable_cst_val == 4] = self.pars.responders["stable_cst4"]
        
        return p_responder
    
    def set_responders(self, upper_age=None):
        sim = self.sim
        bv = sim.diseases.bv
        f_uids = bv._get_uids(upper_age=upper_age)
        self.responder[f_uids] = self.p_responder.rvs(f_uids)
        return
        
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
            responders=dict(
                stable_cst1=1,  # Proportion of agents with stable CST 1 who respond to treatment
                stable_cst3=1,  # Proportion of agents with stable CST 3 who respond to treatment
                stable_cst4=0.5,  # Proportion of agents with stable CST 4 who respond to treatment
            ),
            tx_effectiveness=0.95,  # Effectiveness of treatment
            HGT_decay=0,  # Half-life of treatment effect decay (in number of n_courses), by default no decay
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
            ss.BoolArr("responder"), # Flag for agents who respond to treatment
            ss.FloatArr("ti_treated"),
            ss.FloatArr("orig_CST"),
            ss.BoolArr("on_tx"),
            ss.FloatArr("n_courses", 0),  # Number of courses of treatment
            ss.FloatArr("ti_clearance"),
            ss.FloatArr(
                "ti_return_stable_cst"
            ),  # Timestep to return to original stable CST when post-treatment effect wanes
            ss.BoolArr(
                "post_tx_effect"
            ),  # Flag for ongoing post-treatment effect (durable CST change)
        )
        self.p_tx_effectiveness = ss.bernoulli(p=self.p_tx_effectiveness)
        self.p_responder = ss.bernoulli(p=self.p_responder)
        self.just_treated = ss.uids() # List to track agents who have just been treated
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
        self.set_responders()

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
        
        # Reset list of just treated agents
        self.just_treated = ss.uids()
        bv = self.sim.diseases.bv
        self.set_responders(upper_age=self.t.dt)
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
                bv.results["new_treated"][self.ti] += len(seeks_care)
                self.results["new_treated"][self.ti] += len(seeks_care)
                

        # Identify agents who have completed treatment
        done_treated = (self.on_tx & (self.ti_treated < self.ti)).uids
        if len(done_treated):
            # Add all agents who have completed treatment to the list of just treated
            self.just_treated = done_treated
            self.on_tx[done_treated] = False
            bv.on_tx[done_treated] = False
            self.ti_treated[done_treated] = np.nan
            responders = self.responder.uids.intersect(done_treated)
            tx_effective = self.p_tx_effectiveness.filter(responders)
            # Process each CST state
            if len(tx_effective):
                # Get the stable CST values for the treated agents
                stable_cst_val = sc.dcp(bv.stable_cst[tx_effective])
                stable_cst1 = tx_effective[stable_cst_val == 1]
                stable_cst34 = tx_effective[(stable_cst_val == 3) | (stable_cst_val == 4)]
                bv.cst[stable_cst1] = 1
                bv.cst[stable_cst34] = 3
                if self.pars.durable_cst1_change:
                    bv.cst[stable_cst34] = 1
                    if len(stable_cst34):
                        self.orig_CST[stable_cst34] = sc.dcp(bv.stable_cst[
                                        stable_cst34
                                    ])
                        bv.stable_cst[stable_cst34] = 1
                        dur_stable_cst_change = (
                                        self.tx_cst1_change_duration(stable_cst34)
                                    )
                        self.ti_return_stable_cst[stable_cst34] = np.round(
                                        self.ti + dur_stable_cst_change
                                    )
                        self.post_tx_effect[stable_cst34] = True
                        
                        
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

            # Increment the number of courses for treated agents
            self.n_courses[done_treated] += 1

        # Return agents to their original CST state
        treatment_waned = (
                self.post_tx_effect & (self.ti_return_stable_cst <= self.ti)
            ).uids
        if len(treatment_waned):
            bv.stable_cst[treatment_waned] = self.orig_CST[treatment_waned]
            self.post_tx_effect[treatment_waned] = False
            if "pregnancy" in self.sim.demographics:
                self.sim.demographics.pregnancy.rel_sus_ptb[
                                treatment_waned
                            ] = 1
        return

    
class prevent_BV(ss.Intervention):
    
    @staticmethod
    def p_responder(self, sim, uids):
        """
        Calculate the probability of responding to treatment based on stable CST.
        """
        bv = sim.diseases.bv
        stable_cst_val = bv.stable_cst[uids]
        p_responder = np.zeros_like(uids, dtype=float)
        
        # Apply the treatment response probabilities based on stable CST
        p_responder[stable_cst_val == 1] = self.pars.responders["stable_cst1"]
        p_responder[stable_cst_val == 3] = self.pars.responders["stable_cst3"]
        p_responder[stable_cst_val == 4] = self.pars.responders["stable_cst4"]
        
        return p_responder
    
    def set_responders(self, upper_age=None):
        sim = self.sim
        bv = sim.diseases.bv
        f_uids = bv._get_uids(upper_age=upper_age)
        self.responder[f_uids] = self.p_responder.rvs(f_uids)
        return
    
    def __init__(self, *args, pars=None, eligibility=None, **kwargs):
        super().__init__(*args)

        self.define_pars(
            unit="month",
            # Prevention effects
            start_year=0,  # Day to start prevention
            stop_year=None,  # Day to stop prevention
            p_seek_care=ss.bernoulli(p=0.9),  # Distribution of care-seeking behavior
            rr_douching=0.5,  # Relative risk of stably transitioning to CST 1 due to douching
            rr_poor_menstrual_hygiene=0.5,  # Relative risk of stably transitioning to CST 1 due to poor menstrual hygiene
            p_tx_effectiveness=ss.bernoulli(p=0.95),
            responders=dict(
                stable_cst1=1,  # Proportion of agents with stable CST 1 who respond to treatment
                stable_cst3=0.5,  # Proportion of agents with stable CST 3 who respond to treatment
                stable_cst4=0,  # Proportion of agents with stable CST 4 who respond to treatment
            ),
            dur_stable_cst_change=ss.dur(
                6, "month"
            ),  # Duration of stable CST change 

        ),
        self.update_pars(pars, **kwargs)
        self.eligibility = eligibility

        self.define_states(
            ss.BoolArr("responder"),  # Flag for agents who respond to treatment
            ss.FloatArr("ti_treated"),
            ss.FloatArr("orig_CST"),
            ss.BoolArr("on_tx"),
            ss.FloatArr(
                "ti_return_stable_cst"
            ),  # Timestep to return to original stable CST when post-treatment effect wanes
            ss.BoolArr(
                "post_tx_effect"
            ),  # Flag for ongoing post-treatment effect (durable CST change)
        )
        self.p_responder = ss.bernoulli(p=self.p_responder)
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
            return (self.sim.people.female).uids
        else:
            return self.eligibility(self.sim)
        

    def init_post(self):
        super().init_post()
        sim = self.sim
        self.orig_CST[:] = sim.diseases.bv.stable_cst
        self.set_responders()
        
    
    def step(self):
        bv = self.sim.diseases.bv
        self.set_responders(upper_age=self.t.dt)
        if 'LBP Treatment' in self.sim.interventions:
            # If LBP Treatment intervention exists, use its just_treated list to update responders
            just_treated = self.sim.interventions['LBP Treatment'].just_treated
            self.responder[just_treated] = self.p_responder.rvs(just_treated)
        
        if 'LBP Treatment Prenatally' in self.sim.interventions:
            # If LBP Treatment Prenatally intervention exists, use its just_treated list to update responders
            just_treated = self.sim.interventions['LBP Treatment Prenatally'].just_treated
            self.responder[just_treated] = self.p_responder.rvs(just_treated)

        if self.pars.stop_year >= self.ti >= self.pars.start_year:
            # Identify eligible agents for prevention
            eligible_inds = self.check_eligibility()
            seeks_care = self.pars.p_seek_care.filter(eligible_inds)
            if len(seeks_care):
                self.ti_treated[seeks_care] = self.ti
                self.on_tx[seeks_care] = True
                responders = self.responder.uids.intersect(seeks_care)
                tx_effective = self.pars.p_tx_effectiveness.filter(responders)
                if len(tx_effective):
                    self.orig_CST[tx_effective] = sc.dcp(bv.stable_cst[tx_effective])
                    bv.stable_cst[tx_effective] = 1  # Set stable CST to 1 for those who are effectively treated
                    bv.cst[tx_effective] = 1  # Set current CST to 1 for those who are effectively treated
                    dur_stable_cst_change = self.pars.dur_stable_cst_change(tx_effective)
                    self.ti_return_stable_cst[tx_effective] = np.round(
                                        self.ti + dur_stable_cst_change
                                    )
                    self.post_tx_effect[tx_effective] = True
                    self.results["new_doses"][self.ti] += len(seeks_care)
                    self.results["new_treated"][self.ti] += len(seeks_care)
                    
                    # Update LBP intervention if it exists
                    # if 'LBP Treatment' in self.sim.interventions: # TODO: make this more robust! 
                        
                    #     # Turn off the post-treatment effect for LBP Treatment so that they never return to original CST
                    #     self.sim.interventions['LBP Treatment'].post_tx_effect[tx_effective] = False
                    #     self.sim.interventions['LBP Treatment'].ti_return_stable_cst[tx_effective] = np.nan
                    
                    # if 'LBP Treatment Prenatally' in self.sim.interventions: # TODO: make this more robust!
                    #     # Turn off the post-treatment effect for LBP Treatment Prenatally so that they never return to original CST
                    #     self.sim.interventions['LBP Treatment Prenatally'].post_tx_effect[tx_effective] = False
                    #     self.sim.interventions['LBP Treatment Prenatally'].ti_return_stable_cst[tx_effective] = np.nan
                    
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