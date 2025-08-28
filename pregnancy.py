import starsim as ss
import numpy as np
import sciris as sc

__all__ = ["Pregnancy"]


class Pregnancy(ss.Pregnancy):

    @staticmethod
    def p_ptb(self, sim, uids):
        # print(self.rel_sus_ptb[uids])
        ptb_probs = self.rel_sus_ptb[uids] * self.pars["p_ptb"]
        return ptb_probs

    @staticmethod
    def p_resample_ptb(self, sim, uids):
        trimester = self.trimester[uids]
        p_ptb = [1 / sim.diseases.bv.pars.or_ptb[i] for i in trimester]
        # p_ptb = [1 for _ in trimester]
        return p_ptb

    def __init__(self, pars=None, metadata=None, **kwargs):
        super().__init__(pars=pars, metadata=metadata, **kwargs)
        self.define_states(
            ss.FloatArr("rel_sus_ptb", default=1),
            ss.State("ptb", default=False, label="Preterm birth"),
            ss.FloatArr("trimester", default=0),
            ss.FloatArr(
                "ti_stable_cst_change",
                default=np.nan,
                label="Time of stable CST change",
            ),
            ss.FloatArr(
                "dur_refractory", default=np.nan, label="Duration of refractory period"
            ),
        )

        self.define_pars(
            p_ptb=0.057,  # Probability of preterm birth
            p_refractory=ss.bernoulli(
                p=0.5
            ),  # Probability of agent going into refractory period
            dur_stable_cst_change=ss.uniform(
                ss.dur(1, "months"), ss.dur(8, "months")
            ),  # When in pregnancy stable CST change occurs
            dur_refractory=ss.uniform(ss.dur(3, "months"), ss.dur(18, "months")),
            trimester_cutoff=2,  # Cutoff for VMB dynamics changing pregnancy outcomes
        )

        self.p_ptb = ss.bernoulli(p=self.p_ptb)
        self.p_resample_ptb = ss.bernoulli(p=self.p_resample_ptb)
        return

    @property
    def gestational_age(self):
        return self.ti - self.ti_pregnant

    def init_results(self):
        """
        Results could include a range of birth outcomes e.g. LGA, stillbirths, etc.
        Still unclear whether this logic should live in the pregnancy module, the
        individual disease modules, the connectors, or the sim.
        """
        super().init_results()
        self.define_results(
            ss.Result("ptbs", dtype=int, scale=True, label="New preterm births"),
            ss.Result("deliveries", dtype=int, scale=True, label="Deliveries"),
            ss.Result(
                "ptbs_cst1",
                dtype=int,
                scale=True,
                summarize_by="sum",
                label="New preterm births among stable CST 1",
            ),
            ss.Result(
                "ptbs_cst3",
                dtype=int,
                scale=True,
                summarize_by="sum",
                label="New preterm births among stable CST 3",
            ),
            ss.Result(
                "ptbs_cst4",
                dtype=int,
                scale=True,
                summarize_by="sum",
                label="New preterm births among stable CST 4",
            ),
            ss.Result(
                "deliveries_cst1",
                dtype=int,
                scale=True,
                summarize_by="sum",
                label="Deliveries among stable CST 1",
            ),
            ss.Result(
                "deliveries_cst3",
                dtype=int,
                scale=True,
                summarize_by="sum",
                label="Deliveries among stable CST 3",
            ),
            ss.Result(
                "deliveries_cst4",
                dtype=int,
                scale=True,
                summarize_by="sum",
                label="Deliveries among stable CST 4",
            ),
            ss.Result("ptb_prevalence", label="PTB prevalence", scale=False),
            ss.Result(
                "ptb_prevalence_cst1",
                label="PTB prevalence in stable CST 1",
                summarize_by="mean",
                scale=False,
            ),
            ss.Result(
                "ptb_prevalence_cst3",
                label="PTB prevalence in stable CST 3",
                scale=False,
                summarize_by="mean",
            ),
            ss.Result(
                "ptb_prevalence_cst4",
                label="PTB prevalence in stable CST 4",
                scale=False,
                summarize_by="mean",
            ),
            ss.Result(
                "ptb_prevalence_orig_cst1",
                label="PTB prevalence in original stable CST 1",
                scale=False,
                summarize_by="mean",
            ),
            ss.Result(
                "ptb_prevalence_orig_cst3",
                label="PTB prevalence in original stable CST 3",
                scale=False,
                summarize_by="mean",
            ),
            ss.Result(
                "ptb_prevalence_orig_cst4",
                label="PTB prevalence in original stable CST 4",
                scale=False,
                summarize_by="mean",
            ),
        )
        return

    def set_prognoses(self, uids, bv_update=False, resample=False):
        if bv_update is False:
            super().set_prognoses(uids)

            # Set trimester of pregnancy
            self.trimester[uids] = 1

            # Update VMB dynamics for responders
            bv = self.sim.diseases.bv

            # determine when individuals will change stable CST during pregnancy
            responders = bv.basal_crispatus.uids.intersect(uids)
            dur_stable_cst_change = self.pars.dur_stable_cst_change.rvs(responders)
            self.ti_stable_cst_change[responders] = np.round(
                self.ti + dur_stable_cst_change
            )

        if resample:
            # Resample PTB outcomes among women who were going to have PTBs
            prior_ptb = uids[self.ptb[uids]]
            # if len(prior_ptb):
            #     print("iamhere")
            ptb, no_ptb = self.p_resample_ptb.split(uids)
            # if len(self.sim.diseases.bv.cst1[uids]):
            #     print("iamhere")

        else:
            trimester = self.trimester[uids]
            # Determine pre-term birth for women in 1st and 2nd trimester
            ptb_uids = uids[trimester <= self.pars.trimester_cutoff]
            prior_ptb = ptb_uids[self.ptb[ptb_uids]]
            if len(prior_ptb):
                print("iamhere")

            ptb, no_ptb = self.p_ptb.split(ptb_uids)
            # if len(self.sim.diseases.bv.cst1[uids]):
            #     print("iamhere")

        self.ptb[ptb] = True
        self.ptb[no_ptb] = False
        return

    def cond_prob(self, num, denom):
        n_num = np.count_nonzero(num & denom)
        n_denom = np.count_nonzero(denom)
        return sc.safedivide(n_num, n_denom)

    def update_states(self):
        ptb_deliveries = self.pregnant & self.ptb & (self.ti_delivery <= self.ti)
        self.results["ptbs"][self.ti] = np.count_nonzero(ptb_deliveries)

        deliveries = self.pregnant & (self.ti_delivery <= self.ti)
        bv = self.sim.diseases.bv
        stable_cst4 = bv.stable_cst4
        stable_cst3 = bv.stable_cst3
        stable_cst1 = bv.stable_cst1
        orig_stable_cst = bv.orig_stable_cst
        orig_stable_cst1 = orig_stable_cst == 1
        orig_stable_cst3 = orig_stable_cst == 3
        orig_stable_cst4 = orig_stable_cst == 4

        orig_stable_cst1_deliveries = orig_stable_cst1 & deliveries
        orig_stable_cst3_deliveries = orig_stable_cst3 & deliveries
        orig_stable_cst4_deliveries = orig_stable_cst4 & deliveries
        self.results["ptbs_cst1"][self.ti] = np.count_nonzero(
            ptb_deliveries & stable_cst1
        )
        self.results["ptbs_cst3"][self.ti] = np.count_nonzero(
            ptb_deliveries & stable_cst3
        )
        self.results["ptbs_cst4"][self.ti] = np.count_nonzero(
            ptb_deliveries & stable_cst4
        )

        self.results["deliveries_cst1"][self.ti] = np.count_nonzero(
            deliveries & stable_cst1
        )
        self.results["deliveries_cst3"][self.ti] = np.count_nonzero(
            deliveries & stable_cst3
        )
        self.results["deliveries_cst4"][self.ti] = np.count_nonzero(
            deliveries & stable_cst4
        )
        self.results["ptb_prevalence_orig_cst1"][self.ti] = self.cond_prob(
            ptb_deliveries, orig_stable_cst1_deliveries
        )
        self.results["ptb_prevalence_orig_cst3"][self.ti] = self.cond_prob(
            ptb_deliveries, orig_stable_cst3_deliveries
        )
        self.results["ptb_prevalence_orig_cst4"][self.ti] = self.cond_prob(
            ptb_deliveries, orig_stable_cst4_deliveries
        )
        self.results["ptb_prevalence"][self.ti] = self.cond_prob(
            ptb_deliveries, deliveries
        )
        self.results["deliveries"][self.ti] = np.count_nonzero(deliveries)
        stable_cst4_deliveries = stable_cst4 & deliveries
        stable_cst3_deliveries = stable_cst3 & deliveries
        stable_cst1_deliveries = stable_cst1 & deliveries
        self.results["ptb_prevalence_cst1"][self.ti] = self.cond_prob(
            ptb_deliveries, stable_cst1_deliveries
        )
        self.results["ptb_prevalence_cst3"][self.ti] = self.cond_prob(
            ptb_deliveries, stable_cst3_deliveries
        )
        self.results["ptb_prevalence_cst4"][self.ti] = self.cond_prob(
            ptb_deliveries, stable_cst4_deliveries
        )

        # Make deliveries happen
        super().update_states()
        self.ptb[ptb_deliveries] = False

        # Pull out women whose CST changes on this timestep as a result of pregnancy
        stable_cst_change = (
            self.pregnant & (self.ti_stable_cst_change <= self.ti)
        ).uids
        stable_cst_val = bv.stable_cst[stable_cst_change]
        stable_cst34 = stable_cst_change[(stable_cst_val == 3) | (stable_cst_val == 4)]

        if len(stable_cst34) > 0:
            bv.stable_cst[stable_cst34] = 1
            bv.cst[stable_cst34] = 1

            bv.infected[stable_cst34] = False
            bv.susceptible[stable_cst34] = True
            bv.symptomatic[stable_cst34] = False
            bv.asymptomatic[stable_cst34] = False
            bv.ti_clearance[stable_cst34] = np.nan

            # update PTB risk
            ptb_change = stable_cst34[self.ptb[stable_cst34]]
            if len(ptb_change):
                # TODO: decide what we want to do here -- huge impact on CST 1 PTB prevalence
                # If we turn this off then CST 1 PTB prevalence is closer to expected level
                # Update prognoses for women who are destined to have PTBs
                self.set_prognoses(ptb_change, bv_update=True, resample=True)

            bv.ti_return_stable_cst[stable_cst34] = np.fmax(  # TODO: is this right?!
                self.ti_delivery[stable_cst34], bv.ti_return_stable_cst[stable_cst34]
            )
            self.rel_sus_ptb[stable_cst34] = 1
            self.ti_stable_cst_change[stable_cst34] = (
                np.nan
            )  # Reset the stable CST change time

        # Pull out women who delivered on this timestep for refractory period
        postpartum = self.pregnant & (self.ti_delivery <= self.ti)
        refractory_uids = self.pars.p_refractory.rvs(postpartum)
        if len(refractory_uids):
            dur_refractory = self.pars.dur_refractory.rvs(refractory_uids)
            self.dur_refractory[refractory_uids] = dur_refractory
            bv.cst[refractory_uids] = 4
            bv.set_prognoses(refractory_uids, new_cst=4)
            bv.stable_cst[refractory_uids] = (
                4  # Set stable CST to 4 for postpartum women
            )
            bv.ti_return_stable_cst[refractory_uids] = np.round(
                self.ti + dur_refractory
            )  # Set time to return to stable CST after end of refractory period

        # Find pregnant women and update trimester
        pregnant_uids = self.pregnant.uids
        time_pregnant = self.ti - self.ti_pregnant[pregnant_uids]
        trimester = np.select(
            [time_pregnant <= 3, time_pregnant <= 6], [1, 2], default=3
        )
        self.trimester[pregnant_uids] = trimester

        postpartum_uids = self.postpartum.uids
        self.trimester[postpartum_uids] = np.nan

        return
