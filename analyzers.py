# Analyzer to compute results that will be used in calibration

import numpy as np
import starsim as ss
import sciris as sc
import pandas as pd
import matplotlib.pyplot as plt


class calibresults(ss.Analyzer):

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.define_states(
            ss.FloatArr("treated_ti", default=np.nan, label="Time of MTZ treatment"),
            ss.BoolArr("treated", default=False, label="Agents treated with MTZ"),
        )
        return

    def init_results(self):
        """Initialize results"""
        super().init_results()
        results = [
            ss.Result(
                "cst1_prevalence",
                label="CST I prevalence",
                scale=False,
                summarize_by="mean",
            ),
            ss.Result(
                "cst3_prevalence",
                label="CST III prevalence",
                scale=False,
                summarize_by="mean",
            ),
            ss.Result(
                "cst4_prevalence",
                label="CST4 prevalence",
                scale=False,
                summarize_by="mean",
            ),
            # ss.Result(
            #     'cst4_prevalence_hiv_pos',
            #     label='CST 4 prevalence in HIV negative',
            #     scale=False,
            #     summarize_by="mean",
            # ),
            ss.Result(
                "hiv_incidence_cst4",
                label="HIV incidence in CST4",
                scale=False,
                summarize_by="mean",
            ),
            ss.Result(
                "hiv_incidence_cst3",
                label="HIV incidence in CST3",
                scale=False,
                summarize_by="mean",
            ),
            ss.Result(
                "hiv_incidence_cst34",
                label="HIV incidence in CST3 and 4",
                scale=False,
                summarize_by="mean",
            ),
            ss.Result(
                "hiv_incidence_cst1",
                label="HIV incidence in CST1",
                scale=False,
                summarize_by="mean",
            ),
            ss.Result(
                "cst4_incidence",
                label="CST 4 incidence in each month",
                scale=False,
                summarize_by="mean",
            ),
            ss.Result(
                "cst4_incidence_3m",
                label="CST 4 incidence at 3m post MTZ",
                scale=False,
                summarize_by="mean",
            ),
            ss.Result(
                "cst4_incidence_3m_sexually_active",
                label="CST 4 incidence at 3m post MTZ among sexually active",
                scale=False,
                summarize_by="mean",
            ),
            ss.Result(
                "cst4_incidence_3m_sexually_inactive",
                label="CST 4 incidence at 3m post MTZ among sexually inactive",
                scale=False,
                summarize_by="mean",
            ),
            ss.Result(
                "cst4_prevalence_6m",
                label="CST 4 prevalence at 6m post MTZ",
                scale=False,
                summarize_by="mean",
            ),
        ]
        self.define_results(*results)
        return

    def update_results(self):
        """Update results"""
        ti = self.ti
        people = self.sim.people
        hiv = self.sim.diseases.hiv
        vmb = self.sim.diseases.bv
        age_group_15_49 = (people.age >= 15) & (people.age <= 49)

        def cond_prob(num, denom):
            n_num = np.count_nonzero(num & denom)
            n_denom = np.count_nonzero(denom)
            return sc.safedivide(n_num, n_denom)

        # CST prevalence in HIV negative & positive women
        self.results["cst1_prevalence"][ti] = cond_prob(
            vmb.cst1, (people.female & age_group_15_49)
        )
        self.results["cst3_prevalence"][ti] = cond_prob(
            vmb.cst3, (people.female & age_group_15_49)
        )
        self.results["cst4_prevalence"][ti] = cond_prob(
            vmb.cst4, (people.female & age_group_15_49)
        )
        # self.results['cst4_prevalence_hiv_pos'][ti] = cond_prob(vmb.cst4, (people.female & hiv.infected & age_group_15_49))

        # BV incidence/prevalence post MTZ

        treated = (vmb.ti_treated == ti) & people.female & age_group_15_49
        self.treated[treated] = True
        self.treated_ti[treated] = ti

        for followup, result_key in zip(
            [3, 6], ["cst4_incidence_3m", "cst4_prevalence_6m"]
        ):
            treated_then = (self.treated_ti == (ti - followup)) & self.treated
            prevalence = cond_prob(vmb.cst4, treated_then)
            self.results[result_key][ti] = prevalence
            if followup == 3:
                # Find people with current partners
                sexually_active = people.structuredsexual.partners > 0
                incidence_active = cond_prob(vmb.cst4, treated_then & sexually_active)
                self.results["cst4_incidence_3m_sexually_active"][ti] = incidence_active

                incidence_inactive = cond_prob(
                    vmb.cst4, treated_then & ~sexually_active
                )
                self.results["cst4_incidence_3m_sexually_inactive"][
                    ti
                ] = incidence_inactive

        # CST 4 incidence on monthly basis
        at_risk = np.count_nonzero(people.female & ~vmb.cst4 & age_group_15_49)
        new_cases = np.count_nonzero(
            (vmb.ti_infected == ti) & people.female & age_group_15_49
        )
        self.results["cst4_incidence"][ti] = sc.safedivide(new_cases, at_risk)

        # HIV incidence in BV positive and negative women
        new_cases_cst4 = np.count_nonzero(
            (hiv.ti_infected == ti) & people.female & vmb.cst4 & age_group_15_49
        )
        new_cases_cst3 = np.count_nonzero(
            (hiv.ti_infected == ti) & people.female & vmb.cst3 & age_group_15_49
        )
        new_cases_cst1 = np.count_nonzero(
            (hiv.ti_infected == ti) & people.female & vmb.cst1 & age_group_15_49
        )
        at_risk_cst4 = np.count_nonzero(
            people.female & ~hiv.infected & vmb.cst4 & age_group_15_49
        )
        at_risk_cst3 = np.count_nonzero(
            people.female & ~hiv.infected & vmb.cst3 & age_group_15_49
        )
        at_risk_cst1 = np.count_nonzero(
            people.female & ~hiv.infected & vmb.cst1 & age_group_15_49
        )
        self.results["hiv_incidence_cst4"][ti] = sc.safedivide(
            new_cases_cst4, at_risk_cst4
        )
        self.results["hiv_incidence_cst3"][ti] = sc.safedivide(
            new_cases_cst3, at_risk_cst3
        )
        self.results["hiv_incidence_cst1"][ti] = sc.safedivide(
            new_cases_cst1, at_risk_cst1
        )
        self.results["hiv_incidence_cst34"][ti] = sc.safedivide(
            (new_cases_cst3 + new_cases_cst4), (at_risk_cst3 + at_risk_cst4)
        )

        return

    def step(self):
        return


class cst_tracker(ss.Analyzer):
    """Analyzer to track cst dynamics over time for a select group of uids"""

    def __init__(
        self, start_year=2024, stop_year=2025, who_to_track=None, *args, **kwargs
    ):
        super().__init__(*args, **kwargs)
        self.define_states(
            ss.BoolArr(
                "tracked",
                default=False,
                label="Agents tracked in this analyzer",
            ),
        )
        self.define_pars(
            start_year=start_year,  # Day to start Analyzer
            stop_year=stop_year,  # Day to stop Analyzer
            who_to_track=who_to_track,  # Who to track in the cohort
        )

        return

    def init_pre(self, sim):
        ti_start = sc.findfirst(sim.t.yearvec, self.pars.start_year)
        self.pars.start_year = ti_start
        ti_stop = sc.findfirst(sim.t.yearvec, self.pars.stop_year)
        self.pars.stop_year = ti_stop

        super().init_pre(sim)
        return

    def step(self):
        """Step function to update the cohort tracker"""
        ti = self.ti
        if self.pars.start_year == ti:
            if self.pars.who_to_track is not None:
                if callable(self.pars.who_to_track):
                    elig = self.pars.who_to_track(self.sim)
                    self.tracked[elig] = True

                    # create pandas dataframe to store results with column for each timestep and indexed by uid
                    df = pd.DataFrame(index=elig, columns=np.arange(0, 12))
                    self.df = df

        if self.pars.stop_year >= ti >= self.pars.start_year:
            who_to_track = self.tracked.uids
            if len(who_to_track) > 0:
                bv = self.sim.diseases.bv
                cst = bv.cst[who_to_track]
                # self.df[ti - self.pars.start_year] = np.nan
                self.df.loc[who_to_track, ti - self.pars.start_year] = cst


class pregnancy_tracker(ss.Analyzer):
    """Analyzer to track cst dynamics during pregnancy"""

    def __init__(self, stop_year=2025, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.define_pars(
            stop_year=stop_year,  # Day to stop Analyzer
            dur_refractory=ss.months(
                18
            ),  # Duration of refractory period after delivery
        )
        self.define_states(
            ss.BoolArr("refractory", default=False, label="In refractory period"),
            ss.FloatArr(
                "ti_refractory_end",
                default=np.nan,
                label="Time of refractory period ends",
            ),
        )
        # create pandas dataframe to store results with column for each timestep and indexed by uid

        self.df = pd.DataFrame(
            columns=np.arange(0, (9 + 19))
        )  # Adjust the range as needed

        return

    def init_pre(self, sim):

        ti_stop = sc.findfirst(sim.t.yearvec, self.pars.stop_year)
        self.pars.stop_year = ti_stop

        super().init_pre(sim)
        return

    def step(self):
        """Step function to update the pregnancy tracker"""
        ti = self.ti
        if ti <= self.pars.stop_year:
            pregnancy = self.sim.demographics.pregnancy
            bv = self.sim.diseases.bv

            # Pull out women who became pregnant on this timestep
            pregnant_today = (pregnancy.ti_pregnant == self.ti).uids

            # Remove women who have had a prior pregnancy from the dataframe
            if len(self.df) > 0:
                prior_pregnant = np.intersect1d(self.df.index, pregnant_today)
                if len(prior_pregnant) > 0:
                    self.df.drop(index=prior_pregnant, inplace=True)

            # add a new row to the dataframe for each uid
            df = pd.DataFrame(index=pregnant_today, columns=np.arange(0, (9 + 19)))
            cst = bv.cst[pregnant_today]
            df[0] = cst

            # add df to self.df
            self.df = pd.concat([self.df, df], axis=0)

            # find pregnant women and update dataframe with current CST and gestation age
            still_pregnant = np.setdiff1d(pregnancy.pregnant.uids, pregnant_today)
            ga = pregnancy.gestational_age[still_pregnant]
            for ga_i in range(0, 9):
                these_uids = still_pregnant[ga == float(ga_i)]
                if len(these_uids) > 0:
                    self.df.loc[these_uids, ga_i] = bv.cst[these_uids]

            # Pull out women who delivered on this timestep
            delivered_today = (pregnancy.ti_delivery == self.ti).uids
            if len(delivered_today) > 0:
                self.refractory[delivered_today] = True
                self.ti_refractory_end[delivered_today] = np.round(
                    self.ti + self.pars.dur_refractory.value
                )

            postpartum_uids = self.refractory.uids
            ti_postpartum = self.ti - pregnancy.ti_delivery[postpartum_uids]
            # Update dataframe for postpartum
            for i, ga_i in enumerate(range(9, 28)):
                these_uids = postpartum_uids[ti_postpartum == float(i)]
                if len(these_uids) > 0:
                    self.df.loc[these_uids, ga_i] = bv.cst[these_uids]

            # Find women who are done with refractory period
            refractory_done = (
                self.refractory & (self.ti_refractory_end <= self.ti)
            ).uids
            self.refractory[refractory_done] = False
            self.ti_refractory_end[refractory_done] = np.nan

        return


class cohort_tracker(ss.Analyzer):
    """Analyzer to track cohorts getting interventions"""

    def __init__(
        self, start_year=2024, start_beginning=True, who_to_track=None, *args, **kwargs
    ):
        super().__init__(*args, **kwargs)
        self.define_states(
            ss.BoolArr(
                "treated",
                default=False,
                label="Agents treated with any BV intervention",
            ),
        )
        self.define_pars(
            start_year=start_year,  # Day to start Analyzer
            start_beginning=start_beginning,  # Whether to start at the beginning or end of the year
            who_to_track=who_to_track,  # Who to track in the cohort (defaults to intv list)
        )
        return

    def init_results(self):
        """Initialize results"""
        super().init_results()
        results = [
            ss.Result(
                "new_hiv_infections",
                label="New HIV infections",
                scale=True,
                summarize_by="sum",
            ),
            ss.Result(
                "durablecst1_prevalence",
                label="Durable CST 1 prevalence",
                scale=False,
                summarize_by="mean",
            ),
            ss.Result(
                "durablecst3_prevalence",
                label="Durable CST 3 prevalence",
                scale=False,
                summarize_by="mean",
            ),
            ss.Result(
                "cst1_prevalence",
                label="CST 1 prevalence",
                scale=False,
                summarize_by="mean",
            ),
            ss.Result(
                "cst3_prevalence",
                label="CST 3 prevalence",
                scale=False,
                summarize_by="mean",
            ),
            ss.Result("cst4_prevalence", label="CST4 prevalence", scale=False),
            ss.Result(
                "ptbs",
                label="PTBs",
                scale=True,
                summarize_by="sum",
            ),
            ss.Result(
                "ptb_prevalence_cst1",
                label="PTB prevalence in durable CST 1",
                scale=False,
                summarize_by="mean",
            ),
            ss.Result(
                "ptb_prevalence_cst3",
                label="PTB prevalence in durable CST 3",
                scale=False,
                summarize_by="mean",
            ),
            ss.Result(
                "ptbs_bv",
                label="PTBs attributable to BV",
                scale=True,
                summarize_by="sum",
            ),
            ss.Result(
                "deliveries",
                label="Deliveries",
                scale=True,
                summarize_by="sum",
            ),
            ss.Result(
                "n_treated",
                label="Number of agents treated with any BV intervention",
                scale=True,
                summarize_by="mean",
            ),
            ss.Result(
                "pregnancy_inflammation_score",
                label="Inflammation score during pregnancy",
                scale=False,
                summarize_by="mean",
            ),
            ss.Result(
                "pregnancy_inflammation_score_exceeding_threshold",
                label="Inflammation score of women w/ LBP exceeding duration threshold",
                scale=False,
                summarize_by="mean",
            ),
            ss.Result(
                "pregnancy_inflammation_score_below_threshold",
                label="Inflammation score of women w/ LBP below duration threshold",
                scale=False,
                summarize_by="mean",
            ),
            ss.Result(
                "ptbs_inflam_above_threshold",
                label="PTBs among women w/ LBP exceeding duration threshold",
                scale=True,
                summarize_by="sum",
            ),
            ss.Result(
                "ptbs_inflam_below_threshold",
                label="PTBs among women w/ LBP below duration threshold",
                scale=True,
                summarize_by="sum",
            ),
            ss.Result(
                "inflam_above_threshold",
                label="Deliveries among women w/ LBP exceeding duration threshold",
                scale=True,
                summarize_by="sum",
            ),
            ss.Result(
                "inflam_below_threshold",
                label="Deliveries among women w/ LBP below duration threshold",
                scale=True,
                summarize_by="sum",
            ),
        ]
        self.define_results(*results)
        return

    def init_pre(self, sim):
        if self.pars.start_beginning:
            ti_start = sc.findfirst(sim.t.yearvec, self.pars.start_year)
        else:
            ti_start = sc.findfirst(sim.t.yearvec, self.pars.start_year + 1) - 1
        self.pars.start_year = ti_start

        super().init_pre(sim)
        return

    def step(self):
        """Step function to update the cohort tracker"""
        if self.pars.start_year == self.ti:
            if self.pars.who_to_track is not None:
                if isinstance(self.pars.who_to_track, list):
                    intv_list = self.pars.who_to_track
                    interventions = ss.ndict(self.sim.interventions)
                    for intv in intv_list:
                        if intv in interventions:
                            intv_obj = interventions[intv]
                            just_treated = intv_obj.just_treated
                            self.treated[just_treated] = True
                elif callable(self.pars.who_to_track):
                    elig = self.pars.who_to_track(self.sim)
                    self.treated[elig] = True
            else:
                intv_list = [
                    "mtz",
                    "lbp",
                    "lcfa",
                ]

                interventions = ss.ndict(self.sim.interventions)
                for intv in intv_list:
                    if intv in interventions:
                        intv_obj = interventions[intv]
                        just_treated = intv_obj.just_treated
                        self.treated[just_treated] = True

    def update_results(self):
        """Update results"""

        def cond_prob(num, denom):
            n_num = np.count_nonzero(num & denom)
            n_denom = np.count_nonzero(denom)
            return sc.safedivide(n_num, n_denom)

        ti = self.ti
        if ti >= self.pars.start_year:
            # PTBs
            pregnancy = self.sim.demographics.pregnancy
            # pregnant = pregnancy.pregnant
            ptbs = pregnancy.ptb
            deliveries = pregnancy.ti_delivery == ti
            ptb_deliveries = ptbs & deliveries
            vmb = self.sim.diseases.bv
            durable_cst3 = vmb.durable_cst3
            durable_cst1 = vmb.durable_cst1

            # HIV infections
            hiv = self.sim.diseases.hiv
            new_hiv_infections = hiv.ti_infected == ti

            if len(self.treated.uids):

                self.results["new_hiv_infections"][ti] = np.count_nonzero(
                    new_hiv_infections & self.treated
                )

                # Durable CST distribution in CST 3 and CST 4
                cst1 = vmb.cst1
                cst4 = vmb.cst4
                cst3 = vmb.cst3
                self.results["durablecst1_prevalence"][ti] = cond_prob(
                    durable_cst1, self.treated
                )
                self.results["durablecst3_prevalence"][ti] = cond_prob(
                    durable_cst3, self.treated
                )
                self.results["cst1_prevalence"][ti] = cond_prob(cst1, self.treated)
                self.results["cst3_prevalence"][ti] = cond_prob(cst3, self.treated)
                self.results["cst4_prevalence"][ti] = cond_prob(cst4, self.treated)

                ptbs_treated = ptb_deliveries & self.treated
                deliveries_treated = deliveries & self.treated
                ptbs_bv = ptbs_treated & vmb.cst4
                self.results["ptbs"][ti] = np.count_nonzero(ptbs_treated)
                self.results["ptbs_bv"][ti] = np.count_nonzero(ptbs_bv)
                self.results["deliveries"][ti] = np.count_nonzero(
                    deliveries & self.treated
                )

                if len(deliveries_treated.uids) > 0:
                    if "lbp" in self.sim.interventions:
                        lbp = self.sim.interventions.lbp
                        permanent_duration_threshold = lbp.achieved_permanent_cst1[
                            deliveries_treated.uids
                        ]
                        passed_permanent_duration_threshold = deliveries_treated.uids[
                            permanent_duration_threshold
                        ]
                        failed_permanent_duration_threshold = deliveries_treated.uids[
                            ~permanent_duration_threshold
                        ]
                        self.results["pregnancy_inflammation_score"][ti] = np.mean(
                            pregnancy.inflammation_score[deliveries_treated.uids]
                        )
                        if len(passed_permanent_duration_threshold) > 0:
                            self.results[
                                "pregnancy_inflammation_score_exceeding_threshold"
                            ][ti] = np.mean(
                                pregnancy.inflammation_score[
                                    passed_permanent_duration_threshold
                                ]
                            )
                            self.results["inflam_above_threshold"][ti] = len(
                                passed_permanent_duration_threshold
                            )
                            ptbs_inflam_above = (
                                passed_permanent_duration_threshold.intersect(
                                    ptb_deliveries.uids
                                )
                            )
                            self.results["ptbs_inflam_above_threshold"][ti] = len(
                                ptbs_inflam_above
                            )
                        if len(failed_permanent_duration_threshold) > 0:
                            self.results[
                                "pregnancy_inflammation_score_below_threshold"
                            ][ti] = np.mean(
                                pregnancy.inflammation_score[
                                    failed_permanent_duration_threshold
                                ]
                            )
                            self.results["inflam_below_threshold"][ti] = len(
                                failed_permanent_duration_threshold
                            )
                            ptbs_inflam_below = (
                                failed_permanent_duration_threshold.intersect(
                                    ptb_deliveries.uids
                                )
                            )
                            self.results["ptbs_inflam_below_threshold"][ti] = len(
                                ptbs_inflam_below
                            )
                # Number of agents treated with any BV intervention
                self.results["n_treated"][ti] = np.count_nonzero(self.treated)


class cst_distribution(ss.Analyzer):
    """Analyzer to compute the distribution of CSTs in the population"""

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        return

    def init_results(self):
        """Initialize results"""
        super().init_results()
        results = [
            ss.Result(
                "durablecst1_prevalence",
                label="Durable CST 1 prevalence",
                scale=False,
            ),
            ss.Result(
                "durablecst3_prevalence",
                label="Durable CST 3 prevalence",
                scale=False,
            ),
            ss.Result(
                "durablecst1_prevalence_cst4",
                label="Durable CST 1 prevalence in BV",
                scale=False,
            ),
            ss.Result(
                "durablecst3_prevalence_cst4",
                label="Durable CST 3 prevalence in BV",
                scale=False,
            ),
            ss.Result(
                "durablecst1_prevalence_sympcst4",
                label="Durable CST 1 prevalence in Symptomatic BV",
                scale=False,
            ),
            ss.Result(
                "durablecst3_prevalence_sympcst4",
                label="Durable CST 3 prevalence in Symptomatic BV",
                scale=False,
            ),
            ss.Result(
                "durablecst1_prevalence_asympcst4",
                label="Durable CST 1 prevalence in Asymptomatic BV",
                scale=False,
            ),
            ss.Result(
                "durablecst3_prevalence_asympcst4",
                label="Durable CST 3 prevalence in Asymptomatic BV",
                scale=False,
            ),
            ss.Result(
                "durablecst1_prevalence_cst3",
                label="Durable CST 1 prevalence in CST3",
                scale=False,
            ),
            ss.Result(
                "durablecst3_prevalence_cst3",
                label="Durable CST 3 prevalence in CST3",
                scale=False,
            ),
        ]
        self.define_results(*results)
        return

    def step(self):
        pass

    def update_results(self):
        """Update results"""
        ti = self.ti
        vmb = self.sim.diseases.bv
        women = (self.sim.people.age >= 15) & self.sim.people.female

        def cond_prob(num, denom):
            n_num = np.count_nonzero(num & denom)
            n_denom = np.count_nonzero(denom)
            return sc.safedivide(n_num, n_denom)

        # Durable CST distribution in CST 3 and CST 4
        cst4 = vmb.cst4
        asymp_bv = vmb.cst4 & vmb.asymptomatic
        symp_bv = vmb.cst4 & vmb.symptomatic
        cst3 = vmb.cst3
        durable_cst1 = vmb.durable_cst1
        durable_cst3 = vmb.durable_cst3

        self.results["durablecst1_prevalence_cst4"][ti] = cond_prob(durable_cst1, cst4)
        self.results["durablecst3_prevalence_cst4"][ti] = cond_prob(durable_cst3, cst4)

        self.results["durablecst1_prevalence_sympcst4"][ti] = cond_prob(
            durable_cst1, symp_bv
        )
        self.results["durablecst3_prevalence_sympcst4"][ti] = cond_prob(
            durable_cst3, symp_bv
        )

        self.results["durablecst1_prevalence_asympcst4"][ti] = cond_prob(
            durable_cst1, asymp_bv
        )
        self.results["durablecst3_prevalence_asympcst4"][ti] = cond_prob(
            durable_cst3, asymp_bv
        )

        self.results["durablecst1_prevalence_cst3"][ti] = cond_prob(durable_cst1, cst3)
        self.results["durablecst3_prevalence_cst3"][ti] = cond_prob(durable_cst3, cst3)
        self.results["durablecst1_prevalence"][ti] = cond_prob(durable_cst1, women)
        self.results["durablecst3_prevalence"][ti] = cond_prob(durable_cst3, women)
