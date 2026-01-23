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
from enum import IntEnum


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


def make_intvs(
    mtz_pars=None,
    nugent_pars=None,
    time_units=None,
    year_end=2050,
    use_pathways=False,
    routine_prenatal_start_year=None,
    p_non_bv_vds=0.2,
):
    """
    Create interventions for the simulation.

    Args:
        use_pathways: If True, use CarePathway framework for screening.
                     If False, use legacy direct eligibility (backward compatible).
        routine_prenatal_start_year: If set, pregnancy_screening switches from symptomatic-only
                                     to routine (all pregnant) screening starting this year.
        p_non_bv_vds: Prevalence of non-BV vaginal discharge symptoms in women 15-49.
                     These women will also be eligible for symptomatic screening.
    """
    hiv = hiv_intvs(time_units=time_units, year_end=year_end)

    if use_pathways:
        # NEW ARCHITECTURE: Care pathway-based screening
        # Allows different coverage rates for different populations

        # =====================================================================
        # SYMPTOMATIC CARE SEEKING (NON-PREGNANT)
        # =====================================================================
        # Symptomatic screening pathway (7.5% seek care)
        # These women get IMMEDIATE treatment (no nugent test)
        # Includes both BV symptomatic women AND women with non-BV VDS
        symptomatic_pathway = CarePathway(
            name="symptomatic_screening",
            pars=dict(
                p_seek_care=ss.bernoulli(p=0.075),
                start_year=0,
                p_non_bv_vds=p_non_bv_vds,  # Add non-BV VDS prevalence
            ),
            eligibility=lambda sim: (sim.diseases.bv.symptomatic == True).uids,
            **time_units,
        )

        # =====================================================================
        # PRENATAL CARE SEEKING (3RD MONTH OF PREGNANCY)
        # =====================================================================
        # Pregnancy screening pathway (72% seek care at 3rd month of pregnancy)
        # Split into two sub-pathways:
        #   1. Symptomatic pregnant → immediate treatment (no nugent)
        #   2. Asymptomatic pregnant → nugent test first

        # Calculate routine screening start time if specified
        if routine_prenatal_start_year is not None:
            routine_start_ti = int(
                (routine_prenatal_start_year - 1990) * 12
            )  # Assumes monthly timesteps starting 1990
        else:
            routine_start_ti = None

        # Pathway for SYMPTOMATIC pregnant women (immediate treatment, no nugent)
        def pregnancy_symptomatic_eligibility(sim):
            """3rd month pregnant AND symptomatic → immediate treatment"""
            pregnant_month3 = (
                sim.demographics.pregnancy.ti_pregnant == sim.ti - 3
            ).uids
            symptomatic = (sim.diseases.bv.symptomatic == True).uids
            return ss.uids(np.intersect1d(pregnant_month3, symptomatic))

        pregnancy_symptomatic_pathway = CarePathway(
            name="pregnancy_symptomatic_screening",
            pars=dict(
                p_seek_care=ss.bernoulli(p=0.72),
                start_year=0,
            ),
            eligibility=pregnancy_symptomatic_eligibility,
            **time_units,
        )

        # Pathway for ASYMPTOMATIC pregnant women (nugent test first)
        def pregnancy_asymptomatic_eligibility(sim):
            """3rd month pregnant AND asymptomatic → nugent test"""
            pregnant_month3 = (
                sim.demographics.pregnancy.ti_pregnant == sim.ti - 3
            ).uids
            symptomatic = (sim.diseases.bv.symptomatic == True).uids

            if routine_start_ti is not None and sim.ti >= routine_start_ti:
                # After routine screening starts: asymptomatic pregnant women only
                # Return pregnant women who are NOT symptomatic
                return ss.uids(np.setdiff1d(pregnant_month3, symptomatic))
            else:
                # Before routine screening: no asymptomatic screening
                return ss.uids([])

        pregnancy_asymptomatic_pathway = CarePathway(
            name="pregnancy_asymptomatic_screening",
            pars=dict(
                p_seek_care=ss.bernoulli(p=0.72),
                start_year=0,
            ),
            eligibility=pregnancy_asymptomatic_eligibility,
            **time_units,
        )

        # =====================================================================
        # NUGENT TESTING (only for asymptomatic pregnant women)
        # =====================================================================
        nugent_intv = nugent(
            name="nugent",
            pars=nugent_pars,
            pathways=["pregnancy_asymptomatic_screening"],
            **time_units,
        )

        # =====================================================================
        # MTZ TREATMENT
        # =====================================================================
        # Treatment #1: Symptomatic women (immediate, no nugent needed)
        # This includes both non-pregnant symptomatic AND pregnant symptomatic
        mtz_symptomatic = treat_BV(
            name="mtz",
            pars=mtz_pars,
            pathways=["symptomatic_screening", "pregnancy_symptomatic_screening"],
            require_nugent=False,  # Immediate treatment without nugent test
            **time_units,
        )

        # Treatment #2: BV+ from nugent test (asymptomatic prenatal)
        mtz_prenatal_bv = treat_BV(
            name="mtz_prenatal_bv",
            pars=mtz_pars,
            pathways=["pregnancy_asymptomatic_screening"],
            require_nugent=True,  # Only treat if nugent test shows BV+
            **time_units,
        )

        # Order matters: pathways → nugent → treatment
        interventions = hiv + [
            symptomatic_pathway,
            pregnancy_symptomatic_pathway,
            pregnancy_asymptomatic_pathway,
            nugent_intv,
            mtz_symptomatic,
            mtz_prenatal_bv,
        ]

    else:
        # LEGACY ARCHITECTURE: Direct eligibility (backward compatible)
        # Uses default 7.5% care-seeking for all symptomatic women

        nugent_intv = nugent(
            name="nugent",
            pars=nugent_pars,
            **time_units,
        )

        mtz = treat_BV(
            name="mtz",
            pars=mtz_pars,
            **time_units,
        )

        interventions = hiv + [nugent_intv, mtz]

    return interventions


# %% Care Pathway Framework
class CarePathway(ss.Intervention):
    """
    Orchestrates a care-seeking pathway that connects multiple interventions.

    This intervention manages:
    1. Eligibility screening (e.g., symptomatic women, pregnant women)
    2. Care-seeking behavior (probability of seeking care)
    3. Sequential execution of interventions (e.g., testing → treatment)

    The pathway stores which agents are seeking care at each timestep, and the
    child interventions check if they should operate on those agents.

    Example usage:
        # Symptomatic screening pathway
        symptomatic_pathway = CarePathway(
            name='symptomatic_screening',
            pars=dict(p_seek_care=ss.bernoulli(p=0.075)),
            eligibility=lambda sim: (sim.diseases.bv.symptomatic == True).uids,
        )

        # Pregnancy screening pathway
        pregnancy_pathway = CarePathway(
            name='pregnancy_screening',
            pars=dict(p_seek_care=ss.bernoulli(p=0.75)),
            eligibility=lambda sim: # 3rd month pregnant women
        )

        # Then nugent and treat_BV check which pathway the agents came from
    """

    def __init__(self, *args, pars=None, eligibility=None, **kwargs):
        super().__init__(*args, **kwargs)

        self.define_pars(
            start_year=0,
            stop_year=None,
            p_seek_care=ss.bernoulli(p=0.075),  # Probability of seeking care
            p_non_bv_vds=0.0,  # Prevalence of non-BV vaginal discharge symptoms (VDS) in women 15-49
            non_bv_vds_min_age=15,  # Minimum age for non-BV VDS eligibility
            non_bv_vds_max_age=50,  # Maximum age for non-BV VDS eligibility (exclusive)
        )
        self.update_pars(pars, **kwargs)

        # Store eligibility function
        self.eligibility = eligibility

        # Track which agents sought care at this timestep
        self.seeking_care = ss.uids()  # Reset each timestep

        # Create distribution for non-BV VDS sampling
        self.p_non_bv_vds_dist = ss.bernoulli(p=self.pars.p_non_bv_vds)

    def init_results(self):
        super().init_results()
        results = [
            ss.Result("n_eligible", dtype=int, label="Number eligible for pathway"),
            ss.Result("n_seeking_care", dtype=int, label="Number seeking care"),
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
        """Determine which agents are eligible for this care pathway"""
        if self.eligibility is None:
            # Default: symptomatic BV
            eligible = (self.sim.diseases.bv.symptomatic == True).uids
        else:
            eligible = self.eligibility(self.sim)

        # Add non-BV VDS if enabled
        if self.pars.p_non_bv_vds > 0:
            # Get reproductive age women
            female = self.sim.people.female.uids
            age = self.sim.people.age[female]
            reproductive_age = female[
                (age >= self.pars.non_bv_vds_min_age) & (age < self.pars.non_bv_vds_max_age)
            ]

            # Sample from reproductive age women to represent non-BV VDS
            non_bv_vds = self.p_non_bv_vds_dist.filter(reproductive_age)

            # Combine BV symptomatic and non-BV VDS
            eligible = eligible.union(non_bv_vds)

        return eligible

    def step(self):
        """Identify agents seeking care through this pathway"""
        # Reset seeking_care at beginning of timestep
        self.seeking_care = ss.uids()

        if self.pars.stop_year >= self.ti >= self.pars.start_year:
            # Find eligible agents
            eligible_uids = self.check_eligibility()
            self.results["n_eligible"][self.ti] = len(eligible_uids)

            if len(eligible_uids) == 0:
                return

            # Determine who seeks care
            seeking_care_uids = self.pars.p_seek_care.filter(eligible_uids)
            self.results["n_seeking_care"][self.ti] = len(seeking_care_uids)

            # Store agents seeking care (nugent and treat_BV will access this)
            self.seeking_care = seeking_care_uids

        return


# %% Nugent Score Categories
class NugentScore(IntEnum):
    """
    Nugent score categories for vaginal microbiome health.
    Based on Gram stain interpretation of vaginal flora.
    """

    NORMAL = 0  # Nugent score 0-3: Normal flora (Lactobacillus-dominant)
    INTERMEDIATE = 1  # Nugent score 4-6: Intermediate flora
    BV = 2  # Nugent score 7-10: Bacterial vaginosis

    @staticmethod
    def all():
        """Return all Nugent score categories"""
        return [NugentScore.NORMAL, NugentScore.INTERMEDIATE, NugentScore.BV]


class nugent(ss.Intervention):
    """
    Intervention to assign Nugent score category based on current CST.

    Uses NugentScore IntEnum to track three categories:
    - NORMAL (0): Nugent score 0-3
    - INTERMEDIATE (1): Nugent score 4-6
    - BV (2): Nugent score 7-10

    The outcomes dictionary tracks which agents tested positive for each
    category at the current timestep and can be used by other interventions
    (e.g., treat_BV) to determine treatment eligibility.
    """

    def __init__(self, *args, pars=None, eligibility=None, pathways=None, **kwargs):
        super().__init__(*args)

        self.define_pars(
            start_year=0,  # Day to start assignment
            stop_year=None,  # Day to stop assignment
            tpm=dict(
                cst1=ss.choice(
                    a=[NugentScore.NORMAL, NugentScore.INTERMEDIATE, NugentScore.BV],
                    p=[0.95, 0.04, 0.01],
                ),  # Nugent score category if in CST 1
                cst3=ss.choice(
                    a=[NugentScore.NORMAL, NugentScore.INTERMEDIATE, NugentScore.BV],
                    p=[0.84, 0.14, 0.02],
                ),  # Nugent score category if in CST 3
                cst4=ss.choice(
                    a=[NugentScore.NORMAL, NugentScore.INTERMEDIATE, NugentScore.BV],
                    p=[0.15, 0.27, 0.58],
                ),  # Nugent score category if in CST 4
            ),
        )
        self.update_pars(pars, **kwargs)
        self.eligibility = eligibility
        # List of CarePathway intervention names to draw agents from
        self.pathway_names = pathways if pathways is not None else []
        self.define_states(
            ss.FloatArr(
                "nugent_category",
                default=NugentScore.NORMAL,
            ),  # Nugent score category using IntEnum
            ss.FloatArr("ti_nugent"),  # Time index when Nugent score was assigned
        )
        # Initialize outcomes dictionary to track agents testing positive for each category
        self.outcomes = {
            NugentScore.NORMAL: ss.uids(),
            NugentScore.INTERMEDIATE: ss.uids(),
            NugentScore.BV: ss.uids(),
        }
        return

    def init_results(self):
        super().init_results()
        results = [
            ss.Result("new_tests", dtype=int, label="New Nugent tests performed"),
            ss.Result("n_normal", dtype=int, label="Number tested Normal"),
            ss.Result("n_intermediate", dtype=int, label="Number tested Intermediate"),
            ss.Result("n_bv", dtype=int, label="Number tested BV"),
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

    def step(self):
        """Assign Nugent score categories based on current CST and update outcomes"""
        # Reset outcomes dictionary at the beginning of each timestep
        self.outcomes = {
            NugentScore.NORMAL: ss.uids(),
            NugentScore.INTERMEDIATE: ss.uids(),
            NugentScore.BV: ss.uids(),
        }

        if self.pars.stop_year >= self.ti >= self.pars.start_year:
            bv = self.sim.diseases.bv
            cst = bv.cst

            # Get eligible agents from care pathways or custom eligibility
            uids = ss.uids()

            if len(self.pathway_names) > 0:
                # Collect agents from specified care pathways
                for intv_name in self.sim.interventions:
                    if (
                        isinstance(self.sim.interventions[intv_name], CarePathway)
                        and intv_name in self.pathway_names
                    ):
                        intv = self.sim.interventions[intv_name]
                        uids = uids.union(intv.seeking_care)
            elif self.eligibility is not None:
                # Use custom eligibility function
                uids = self.eligibility(self.sim)
            else:
                # Default: symptomatic agents
                uids = (self.sim.diseases.bv.symptomatic == True).uids

            if len(uids) == 0:
                return

            # Get CST values for eligible agents
            cst_vals = cst[uids]

            # Assign Nugent categories based on CST
            for cst_type in [1, 3, 4]:
                cst_mask = cst_vals == cst_type
                cst_uids = uids[cst_mask]

                if len(cst_uids) == 0:
                    continue

                # Sample from the choice distribution for this CST type
                nugent_categories = self.pars.tpm[f"cst{cst_type}"].rvs(cst_uids)
                self.nugent_category[cst_uids] = nugent_categories
                self.ti_nugent[cst_uids] = self.ti

            # Populate outcomes dictionary with agents testing positive for each category
            for category in NugentScore.all():
                category_uids = (self.nugent_category == category).uids.intersect(uids)
                self.outcomes[category] = category_uids

            # Record results
            self.results["new_tests"][self.ti] = len(uids)
            self.results["n_normal"][self.ti] = len(self.outcomes[NugentScore.NORMAL])
            self.results["n_intermediate"][self.ti] = len(
                self.outcomes[NugentScore.INTERMEDIATE]
            )
            self.results["n_bv"][self.ti] = len(self.outcomes[NugentScore.BV])

        return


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
        return efficacy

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

    def __init__(
        self,
        *args,
        pars=None,
        eligibility=None,
        pathways=None,
        require_nugent=True,
        **kwargs,
    ):
        super().__init__(*args)

        self.define_pars(
            # Treatment effects
            start_year=0,  # Day to start treatment
            stop_year=None,  # Day to stop treatment
            p_seek_care=ss.bernoulli(p=0.075),  # DEPRECATED: Now handled by CarePathway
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
        # List of CarePathway intervention names to draw agents from
        self.pathway_names = pathways if pathways is not None else []
        # Whether to require nugent BV+ result for pathway-based treatment
        self.require_nugent = require_nugent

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
        """
        Determine which agents are eligible for BV treatment.

        Priority order:
        1. If self.eligibility is defined, use that custom eligibility function
        2. If pathways specified:
           a. If require_nugent=False: treat ALL agents from those pathways (immediate treatment)
           b. If require_nugent=True: treat agents from pathways who tested BV+ via nugent
        3. If nugent exists (legacy mode), treat all BV+ agents
        4. Otherwise, fall back to symptomatic agents

        Example with multiple pathways:
            - Symptomatic pathway → treat_BV(require_nugent=False) → immediate treatment
            - Prenatal pathway → nugent → treat_BV(require_nugent=True) → treat if BV+
        """
        if self.eligibility is not None:
            # Custom eligibility function
            return self.eligibility(self.sim)

        if len(self.pathway_names) > 0:
            # PATHWAY MODE
            if not self.require_nugent:
                # IMMEDIATE TREATMENT MODE: Treat all agents from specified pathways
                # (no nugent test required - for symptomatic women)
                pathway_agents = ss.uids()
                for intv_name in self.sim.interventions:
                    if (
                        isinstance(self.sim.interventions[intv_name], CarePathway)
                        and intv_name in self.pathway_names
                    ):
                        intv = self.sim.interventions[intv_name]
                        pathway_agents = pathway_agents.union(intv.seeking_care)
                return pathway_agents
            else:
                # NUGENT-DEPENDENT MODE: Treat BV+ agents from specified care pathways
                # Find nugent intervention for BV+ outcomes
                nugent_intv = None
                for intv_name in self.sim.interventions:
                    if isinstance(self.sim.interventions[intv_name], nugent):
                        nugent_intv = self.sim.interventions[intv_name]
                        break

                if nugent_intv is None:
                    # No nugent intervention - can't determine BV+
                    return ss.uids()

                # Get all agents from specified pathways who tested BV+
                pathway_bv_positive = ss.uids()
                for intv_name in self.sim.interventions:
                    if (
                        isinstance(self.sim.interventions[intv_name], CarePathway)
                        and intv_name in self.pathway_names
                    ):
                        intv = self.sim.interventions[intv_name]
                        # Get agents from this pathway who are also BV+ from nugent
                        pathway_agents = intv.seeking_care.intersect(
                            nugent_intv.outcomes[NugentScore.BV]
                        )
                        pathway_bv_positive = pathway_bv_positive.union(pathway_agents)

                return pathway_bv_positive

        else:
            # Find nugent intervention for BV+ outcomes
            nugent_intv = None
            for intv_name in self.sim.interventions:
                if isinstance(self.sim.interventions[intv_name], nugent):
                    nugent_intv = self.sim.interventions[intv_name]
                    break

            if nugent_intv is not None:
                # LEGACY MODE: Treat all BV+ agents (no pathway filtering)
                return nugent_intv.outcomes[NugentScore.BV]
            else:
                # FALLBACK: Symptomatic agents
                return (self.sim.diseases.bv.symptomatic == True).uids

    def step(self):

        # Reset list of just treated agents
        self.just_treated = ss.uids()
        bv = self.sim.diseases.bv
        self.set_responders()
        if self.pars.stop_year >= self.ti >= self.pars.start_year:
            # Identify eligible agents for treatment
            eligible_inds = self.check_eligibility()

            # If using pathway mode, eligible_inds already includes care-seeking
            # If legacy mode, apply care-seeking filter here for backward compatibility
            if len(self.pathway_names) > 0:
                # PATHWAY MODE: Care-seeking already happened in CarePathway
                treating = eligible_inds
            else:
                # LEGACY MODE: Apply care-seeking filter
                treating = self.pars.p_seek_care.filter(eligible_inds)

            if len(treating):
                # Add all agents who have completed treatment to the list of just treated
                self.just_treated = treating
                self.ti_treated[treating] = self.ti
                bv.ti_treated[treating] = self.ti
                self.on_tx[treating] = True
                self.results["new_doses"][self.ti] += len(treating) * self.pars.tx_doses
                self.results["new_treated"][self.ti] += len(treating)

                self.results["tx_coverage"][self.ti] = sti.cond_prob(
                    self.on_tx, bv.symptomatic
                )
                responders = self.responder.uids.intersect(treating)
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
            scaleup_duration=0,  # Duration of linear scale-up in years (0 = no scale-up)
            scaleup_start_year=None,  # Year to start scale-up (None = use start_year)
            scaleup_max_coverage=None,  # Maximum coverage after scale-up (None = use p_seek_care initial p)
            tx_doses=14,  # Number of doses of treatment administered (2x/day for 7 days)
            responders=dict(
                cst1=1,  # Proportion of agents with CST 1 who respond to treatment
                cst3=1,  # Proportion of agents with CST 3 who respond to treatment
                cst4=0.0,  # Proportion of agents with CST 4 who respond to treatment
            ),
            responder_mode="static",  # 'static' (fixed at birth) or 'dynamic' (re-sampled each timestep)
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

        # Set scale-up start year if not specified
        if self.pars.scaleup_start_year is None:
            self.pars.scaleup_start_year = self.pars.start_year

        # Set scale-up max coverage if not specified
        if self.pars.scaleup_max_coverage is None:
            # Get initial p value from the bernoulli distribution
            self.pars.scaleup_max_coverage = self.pars.p_seek_care.pars.p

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
            # Update p_seek_care based on scale-up if enabled
            if self.pars.scaleup_duration > 0:
                current_year = self.sim.t.year
                years_since_start = current_year - self.pars.scaleup_start_year

                if years_since_start < 0:
                    # Before scale-up starts
                    current_coverage = 0.0
                elif years_since_start >= self.pars.scaleup_duration:
                    # After scale-up completes
                    current_coverage = self.pars.scaleup_max_coverage
                else:
                    # During scale-up: linear interpolation
                    current_coverage = (years_since_start / self.pars.scaleup_duration) * self.pars.scaleup_max_coverage

                # Update the bernoulli distribution parameter
                self.pars.p_seek_care.set(p=current_coverage)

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


# %%
