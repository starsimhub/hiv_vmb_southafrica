import numpy as np
import stisim as sti
import starsim as ss
import sciris as sc
import stisim.utils as ut


class BVPars(sti.BaseSTIPars):
    """Parameters for the BV model"""

    def __init__(self, **kwargs):
        super().__init__()

        # Transmission
        self.eff_condom = 0.45  # Condom effectiveness in reducing BV risk https://journals.lww.com/epidem/Fulltext/2007/11000/Condom_Use_and_its_Association_With_Bacterial.9.aspx
        self.p_symp = sc.objdict(  # Probability of symptomatic BV for women given stable CST state
            durable_cst1=ss.bernoulli(p=0.8),
            durable_cst3=ss.bernoulli(p=0.7),
        )
        self.init_prev = ss.bernoulli(
            p=0.23
        )  # Initial prevalence of BV (https://www.who.int/news-room/fact-sheets/detail/bacterial-vaginosis)
        self.durable_cst_distribution = ss.choice(
            [1, 3], p=[0.30, 0.70]
        )  # Distribution of durable CST states https://microbiomejournal.biomedcentral.com/articles/10.1186/s40168-021-01096-9
        self.dur2clear = sc.objdict(  # Time until transitioning back to stable CST state
            cst3=ss.uniform(ss.weeks(1), ss.weeks(18)),  #
            cst4=ss.uniform(
                ss.weeks(5), ss.weeks(50)
            ),  # Natural clearance https://www.sciencedirect.com/science/article/abs/pii/S0002937803010421?via%3Dihub
            male=ss.uniform(ss.weeks(1), ss.weeks(18)),
        )
        self.spontaneous_clearance = (
            sc.objdict(  # Where to transition to after spontaneous clearance
                durable_cst1=1,  # https://pmc.ncbi.nlm.nih.gov/articles/PMC9387550/
                durable_cst3=3,  # https://pmc.ncbi.nlm.nih.gov/articles/PMC9387550/
            )
        )
        self.basal_crispatus = sc.objdict(
            durable_cst1=1,  # Probability of basal crispatus in stable CST1
            durable_cst3=0.25,  # Probability of basal crispatus in stable CST3
        )
        self.dur_presymp = ss.uniform(ss.weeks(1), ss.weeks(2))
        self.p_spontaneous = ss.bernoulli(
            p=0.1
        )  # Placeholder for probability of spontaneous transition to worse CST state (overwritten)
        self.rr_durable_cst1 = (
            0.1  # Relative risk of CST transition for those in stable CST 1
        )
        self.rr_durable_cst3 = (
            1  # Relative risk of CST transition for those in stable CST 3 (reference)
        )

        self.p_cst_change = sc.objdict(
            cst1=0.1,  # Probability of transition from CST 1 to CST 3
            cst3=0.05,  # Probability of transition from CST 3 to CST 4
        )
        # Share of population douching
        #   - Nigeria (https://www.sciencedirect.com/science/article/abs/pii/S1083318820302400)
        #   - Ghana (https://pmc.ncbi.nlm.nih.gov/articles/PMC6368746/)
        # adjust OR for age (OR, 0.2; 95% CI = 0.063-0.603)
        self.p_douching = ss.bernoulli(p=0.64)

        # Share of population with poor menstrual hygiene https://pmc.ncbi.nlm.nih.gov/articles/PMC9817285/
        # adjust for ubanicity (OR, 0.33 CI = 0.25, 0.43) and SES (OR 0.46, CI = (0.30, 0.70))
        self.p_poor_menstrual_hygiene = ss.bernoulli(p=0.55)

        # Relative risks
        self.rr_douching = 1.21  # Douching CI = 1.08, 1.38 https://pmc.ncbi.nlm.nih.gov/articles/PMC2574994/
        self.rr_poor_menstrual_hygiene = (
            4.1  # Poor menstrual hygiene - pulled from best GOF Kenya Calibration
        )
        self.rr_sex = 1.28  # TODO: figure out this value
        self.p_circumcised = ss.bernoulli(0.4)  # Proportion of men who are circumcised
        self.p_condom = ss.bernoulli(0.3)  # Proportion of acts with condom usage
        self.rr_uncircumcised = 4.0  # RR insertive sex with uncircumcised penis, from best GOF Kenya Calibration
        self.or_ptb = {  # PTB https://www.frontiersin.org/journals/public-health/articles/10.3389/fpubh.2020.567885/full
            1: 3,  # First trimester study on CST IV and sPTB: https://pmc.ncbi.nlm.nih.gov/articles/PMC8117784/
            2: 2,
            3: 1,
        }
        self.update(kwargs)
        return


class BV(sti.BaseSTI):

    def __init__(self, pars=None, name="bv", **kwargs):
        super().__init__(name=name)

        # Handle parameters
        default_pars = BVPars()
        self.define_pars(**default_pars)
        self.update_pars(pars, **kwargs)

        # Define states
        self.define_states(
            ss.BoolState("asymptomatic", default=False, label="Asymptomatic"),
            ss.BoolState("symptomatic", default=False, label="Symptomatic"),
            ss.FloatArr("ti_cst_change", label="Time of CST change"),
            ss.FloatArr("ti_symptomatic", label="Time of clearance"),
            ss.FloatArr("ti_clearance", label="Time of clearance"),
            ss.FloatArr("ti_treated", label="Time of treatment"),
            ss.FloatArr(
                "ti_return_durable_cst",
                default=np.nan,
                label="Time of return to original stable CST",
            ),
            ss.BoolArr("douching", label="Douching"),
            ss.BoolArr("poor_menstrual_hygiene", label="Poor menstrual hygiene"),
            ss.BoolArr("condom_use", label="Consistent Condom use"),
            ss.BoolArr("circumcised", label="Circumcised"),
            ss.FloatArr("cst", default=np.nan, label="Current CST"),
            ss.FloatArr("durable_cst", default=np.nan, label="Stable CST"),
            ss.FloatArr(
                "orig_durable_cst", default=np.nan, label="Original stable CST"
            ),
            ss.BoolArr(
                "basal_crispatus", default=False, label="Basal crispatus levels"
            ),
            ss.BoolArr("on_tx", default=False, label="On treatment"),
        )

        self.p_basal_crispatus = ss.bernoulli(p=self.p_basal_crispatus)
        return

    def init_results(self):
        """Initialize results"""
        super().init_results()
        results = [
            ss.Result("cst1_prevalence", scale=False, label="CST 1 Prevalence"),
            ss.Result("cst3_prevalence", scale=False, label="CST 3 Prevalence"),
            ss.Result("cst4_prevalence", scale=False, label="CST 4 Prevalence"),
            ss.Result("symp_prevalence", scale=False, label="Symptomatic prevalence"),
            ss.Result("new_symptomatic", dtype=int, label="New symptomatic"),
            ss.Result("new_MTZ_doses", dtype=int, label="New MTZ doses administered"),
        ]
        self.define_results(*results)
        return

    def _get_fuids(self, upper_age=None):
        """Get uids of females younger than upper_age"""
        people = self.sim.people
        if upper_age is None:
            upper_age = 1000
        within_age = people.age < upper_age
        return (within_age & people.female).uids

    def _get_muids(self, upper_age=None):
        """Get uids of males younger than upper_age"""
        people = self.sim.people
        if upper_age is None:
            upper_age = 1000
        within_age = people.age < upper_age
        return (within_age & people.male).uids

    def bv_sus(self):
        return self.sim.people.female & (self.sim.people.age > 15) & ~self.cst4

    @property
    def cst1(self):
        return self.sim.people.female & (self.sim.people.age > 15) & (self.cst == 1)

    @property
    def cst3(self):
        return self.sim.people.female & (self.sim.people.age > 15) & (self.cst == 3)

    @property
    def cst4(self):
        return self.sim.people.female & (self.sim.people.age > 15) & (self.cst == 4)

    @property
    def durable_cst1(self):
        return (
            self.sim.people.female
            & (self.sim.people.age > 15)
            & (self.durable_cst == 1)
        )

    @property
    def durable_cst3(self):
        return (
            self.sim.people.female
            & (self.sim.people.age > 15)
            & (self.durable_cst == 3)
        )

    @staticmethod
    def p_basal_crispatus(self, sim, uids):
        """
        Calculate the probability of having basal crispatus based on stable CST.
        """

        durable_cst_val = self.durable_cst[uids]
        p_basal_crispatus = np.zeros_like(uids, dtype=float)

        # Apply the response probabilities based on stable CST
        p_basal_crispatus[durable_cst_val == 1] = self.pars.basal_crispatus[
            "durable_cst1"
        ]
        p_basal_crispatus[durable_cst_val == 3] = self.pars.basal_crispatus[
            "durable_cst3"
        ]

        return p_basal_crispatus

    def set_basal_crispatus(self, upper_age=None):

        f_uids = self._get_uids(upper_age=upper_age)
        self.basal_crispatus[f_uids] = self.p_basal_crispatus.rvs(f_uids)
        return

    def set_cst(self, upper_age=None):
        f_uids = self._get_fuids(upper_age=upper_age)
        cst = self.pars.durable_cst_distribution.rvs(f_uids)
        self.cst[f_uids] = cst
        self.durable_cst[f_uids] = cst
        self.orig_durable_cst[f_uids] = self.durable_cst[f_uids]
        self.set_basal_crispatus(upper_age=upper_age)

        return

    def _get_uids(self, upper_age=None):
        """Get uids of females younger than upper_age"""
        people = self.sim.people
        if upper_age is None:
            upper_age = 1000
        within_age = people.age < upper_age
        return (within_age & people.female).uids

    def set_hygiene_states(self, upper_age=None):
        """Set vaginal hygiene states"""
        f_uids = self._get_fuids(upper_age=upper_age)
        self.douching[f_uids] = self.pars.p_douching.rvs(f_uids)
        self.poor_menstrual_hygiene[f_uids] = self.pars.p_poor_menstrual_hygiene.rvs(
            f_uids
        )
        return

    def set_circumcision(self, upper_age=None):
        """Set circumcision status"""
        m_uids = self._get_muids(upper_age=upper_age)
        self.circumcised[m_uids] = self.pars.p_circumcised.rvs(m_uids)
        return

    def compute_sex_impact(self):
        """
        Compute the relative impact of sex (including number of partners, circumcision and condom usage) on susceptibility for women.
        """

        # Use sexual network to determine sex risk
        # TODO: figure out how to incorporate condom use and circumcision!
        not_bv_uids = self.bv_sus().uids
        for _, net in self.sim.networks.items():
            if isinstance(net, ss.SexualNetwork):
                # First filter to women with at least one sexual partner
                not_bv_sexually_active = not_bv_uids[net.partners[not_bv_uids] > 0]
                n_partners = net.partners[not_bv_sexually_active]

                # Pull out concurrent partners
                concurrent = not_bv_sexually_active[n_partners > 1]
                # if len(concurrent):
                #     print("iamhere")
                # Find partners of uncircumcised men
                uncirc = (~self.circumcised).uids

                f_partners = ss.uids(net.find_contacts(uncirc))
                condoms = self.pars.p_condom.filter(not_bv_sexually_active)

                # Find women who are susceptible to BV and have an uncircumcised partner
                f_partner_uncirc = f_partners.intersect(not_bv_sexually_active)
                f_partner_circ = np.setdiff1d(not_bv_sexually_active, f_partner_uncirc)

                self.rel_sus[condoms] *= self.pars.eff_condom
                self.rel_sus[f_partner_uncirc] *= self.pars.rr_uncircumcised
                self.rel_sus[f_partner_circ] *= self.pars.rr_sex
        return

    def set_rel_sus(self):

        self.rel_sus[self.douching.uids] *= self.pars.rr_douching
        self.compute_sex_impact()
        self.rel_sus[
            self.poor_menstrual_hygiene.uids
        ] *= self.pars.rr_poor_menstrual_hygiene
        self.rel_sus[self.durable_cst1.uids] *= self.pars.rr_durable_cst1

        return

    def init_post(self):
        """Initialize with sim properties"""
        ss.Module.init_post(
            self
        )  # Skip the disease init_post() since we create infections in a different way
        for state in self.state_list:
            if not state.initialized:
                state.init_vals()
        self.initialized = True

        # Set cst, hygiene states and circumcision
        self.set_cst()
        self.set_hygiene_states()
        self.set_circumcision()
        return

    def spontaneous(self, uids, cst="cst1"):
        """
        Determine the probability of transitioning to worse CST states
        for agents in CST 1, we determine probability of transitioning to CST 3 (assuming no transition directly to CST 4)
        for agents in CST 3, we determine probability of transitioning to CST 4
        agents in CST 4 have no further transitions

        """
        p_cst_change = np.full_like(uids, fill_value=0, dtype=float)
        p_cst_change = self.pars.p_cst_change[cst] * self.rel_sus[uids]
        return p_cst_change

    def change_cst(self):
        # Transition CST states
        for cst, new_cst in zip(["cst1", "cst3"], [3, 4]):
            cst_uids = getattr(self, cst).uids
            p_cst = self.spontaneous(cst_uids, cst)
            self.pars.p_spontaneous.set(p_cst)
            cst_cases = self.pars.p_spontaneous.filter(cst_uids)
            self.set_prognoses(cst_cases, new_cst)
        return

    def step(self):
        upper_age = self.t.dt.years  # TODO this looks wrong!
        self.set_cst(upper_age=upper_age)
        self.set_hygiene_states(upper_age=upper_age)
        self.set_circumcision(upper_age=upper_age)
        self.set_rel_sus()

        # First, spontaneous transitions
        self.change_cst()

    def clear_infection(self, uids):
        """Clear infection"""
        # First we need to determine where they are going, which depends upon stable CST state
        clearing_bv_uids = uids[self.cst[uids] == 4]
        durable_cst1 = uids.intersect(self.durable_cst1)
        durable_cst3 = uids.intersect(self.durable_cst3)
        self.cst[durable_cst1] = self.pars.spontaneous_clearance.durable_cst1
        self.cst[durable_cst3] = self.pars.spontaneous_clearance.durable_cst3
        self.infected[uids] = False
        self.susceptible[uids] = True
        self.ti_clearance[uids] = self.ti
        self.symptomatic[uids] = False
        self.asymptomatic[uids] = False
        if len(clearing_bv_uids):
            self.update_pregnancy(
                clearing_bv_uids, cleared=True
            )  # TODO: check this for women who are "clearing" infection but actually going from CST3 to 1

    def update_pregnancy(self, uids, cleared=False):
        pregnancy = self.sim.demographics.pregnancy
        if cleared:  # Update PTB risk for those who have cleared infection
            pregnant = uids.intersect(pregnancy.pregnant.uids)
            pregnant_ptbs = pregnant[pregnancy.ptb[pregnant]]
            if len(pregnant_ptbs):
                pregnancy.set_prognoses(pregnant_ptbs, bv_update=True, resample=True)
            pregnancy.rel_sus_ptb[uids] = 1

        else:  # Update PTB risk for those who are newly infected
            bv_pregnant = uids.intersect(pregnancy.pregnant.uids)
            bv_not_pregnant = np.setdiff1d(uids, bv_pregnant)
            pregnancy.rel_sus_ptb[bv_not_pregnant] = self.pars.or_ptb[1]
            # calculate trimester of pregnancy
            if len(bv_pregnant):
                # Subset this to women who were NOT getting ptbs
                pregnant_no_ptb = bv_pregnant[~pregnancy.ptb[bv_pregnant]]
                trimester = pregnancy.trimester[pregnant_no_ptb]
                trimester_or_ptb = [self.pars.or_ptb[i] for i in trimester]
                pregnancy.rel_sus_ptb[pregnant_no_ptb] = trimester_or_ptb
                pregnancy.set_prognoses(pregnant_no_ptb, bv_update=True)

    def step_state(self):
        """Updates for this timestep"""
        ti = self.ti

        # Reset susceptibility and infectiousness
        self.rel_sus[:] = 1
        self.rel_trans[:] = 1

        # Presymptomatic -> symptomatic
        new_symptomatic = (self.asymptomatic & (self.ti_symptomatic <= ti)).uids
        if len(new_symptomatic):
            self.asymptomatic[new_symptomatic] = False
            self.symptomatic[new_symptomatic] = True
            self.ti_symptomatic[new_symptomatic] = ti

        # Return to stable CST states
        new_cleared = (self.ti_clearance <= ti).uids
        if len(new_cleared):
            self.clear_infection(new_cleared)

        # transient stable cst state change
        new_stable = (self.ti_return_durable_cst <= ti).uids
        if len(new_stable):
            self.durable_cst[new_stable] = self.orig_durable_cst[new_stable]
            self.ti_return_durable_cst[new_stable] = np.nan  # Reset

        return

    def wipe_dates(self, uids):
        """Clear all previous dates"""
        self.ti_cst_change[uids] = np.nan
        self.ti_clearance[uids] = np.nan
        self.ti_symptomatic[uids] = np.nan
        return

    def set_symptoms(self, uids):
        p = self.pars
        self.asymptomatic[uids] = True
        durable_cst1 = uids.intersect(self.durable_cst1)
        durable_cst3 = uids.intersect(self.durable_cst3)
        for cst_uids, cst in zip(
            [durable_cst1, durable_cst3],
            ["durable_cst1", "durable_cst3"],
        ):
            if len(cst_uids):
                symp, asymp = p.p_symp[cst].split(cst_uids)
                dur_presymp = self.pars.dur_presymp.rvs(symp)
                self.ti_symptomatic[symp] = self.ti_cst_change[symp] + dur_presymp
                dur = self.pars.dur2clear["cst4"].rvs(symp)
                self.ti_clearance[symp] = dur + dur_presymp + self.ti_cst_change[symp]
                dur = self.pars.dur2clear["cst4"].rvs(asymp)
                self.ti_clearance[asymp] = dur + self.ti_cst_change[asymp]
                # self.results.new_symptomatic[self.ti] += len(symp)

        return

    def set_duration(self, uids, cst=3):
        dur = self.pars.dur2clear[f"cst{cst}"].rvs(uids)
        self.ti_clearance[uids] = dur + self.ti_cst_change[uids]
        return

    def update_pregnancy(self, uids, cleared=False):
        pregnancy = self.sim.demographics.pregnancy
        if cleared:  # Update PTB risk for those who have cleared infection
            pregnancy.rel_sus_ptb[uids] = 1
            pregnant = uids.intersect(pregnancy.pregnant.uids)
            pregnancy.set_prognoses(pregnant, bv_update=True)

        else:  # Update PTB risk for those who are newly infected
            bv_pregnant = uids.intersect(pregnancy.pregnant.uids)
            bv_not_pregnant = np.setdiff1d(uids, bv_pregnant)
            pregnancy.rel_sus_ptb[bv_not_pregnant] = self.pars.or_ptb[1]
            # calculate trimester of pregnancy
            if len(bv_pregnant):
                trimester = pregnancy.trimester[bv_pregnant]
                trimester_or_ptb = [self.pars.or_ptb[i] for i in trimester]
                pregnancy.rel_sus_ptb[bv_pregnant] = trimester_or_ptb
                pregnancy.set_prognoses(bv_pregnant, bv_update=True)

    def set_prognoses(self, uids, new_cst=3):
        """
        Set initial prognoses for newly infected females
        """
        # Check that all the UIDS are female
        if ut.count(uids & self.sim.people.male) > 0:
            errormsg = "set_prognoses should only be used for female agents"
            raise ValueError(errormsg)

        self.wipe_dates(uids)  # Clear prior dates
        self.cst[uids] = new_cst
        self.ti_cst_change[uids] = self.ti
        if new_cst == 4:
            self.ti_infected[uids] = self.ti
            self.infected[uids] = True
            self.susceptible[uids] = False
            self.set_symptoms(uids)  # Set symptoms and duration
            if "pregnancy" in self.sim.demographics:
                self.update_pregnancy(uids)
        else:
            self.set_duration(uids, new_cst)  # Set duration of CST transition

        return

    def update_results(self):
        super().update_results()
        ti = self.ti
        women = (self.sim.people.age >= 15) & self.sim.people.female
        self.results["cst1_prevalence"][ti] = ut.cond_prob(self.cst1, women)
        self.results["cst3_prevalence"][ti] = ut.cond_prob(self.cst3, women)
        self.results["cst4_prevalence"][ti] = ut.cond_prob(self.cst4, women)
        self.results["symp_prevalence"][ti] = ut.cond_prob(self.symptomatic, women)
        return
