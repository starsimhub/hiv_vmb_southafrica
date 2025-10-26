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

    def __init__(self, pars=None, metadata=None, **kwargs):
        super().__init__(metadata=metadata, **kwargs)
        self.define_states(
            ss.FloatArr("rel_sus_ptb", default=1),
            ss.BoolState("ptb", default=False, label="Preterm birth"),
            ss.FloatArr("trimester", default=0),
            ss.FloatArr(
                "ti_durable_cst_change",
                default=np.nan,
                label="Time of stable CST change",
            ),
            ss.FloatArr(
                "dur_refractory", default=np.nan, label="Duration of refractory period"
            ),
            ss.FloatArr(
                "inflammation_score",
                default=0,
                label="Cost of inflammation accrued during pregnancy",
            ),
        )

        self.define_pars(
            p_ptb=0.057,  # Probability of preterm birth TODO: change this to be based upon the cost of inflammation and calculated ONCE at delivery
            p_refractory=ss.bernoulli(
                p=0.5
            ),  # Probability of agent going into refractory period
            dur_durable_cst_change=ss.uniform(
                ss.months(1), ss.months(8)
            ),  # When in pregnancy stable CST change occurs
            dur_refractory=ss.uniform(ss.months(3), ss.months(9)),
            trimester_cutoff=2,  # Cutoff for VMB dynamics changing pregnancy outcomes
            inflammation_cost={
                1: {1: 0, 3: 1.5, 4: 2},
                2: {1: 0, 3: 1, 4: 1.5},
                3: {1: 0, 3: 0, 4: 0},
            },  # Cost of inflammation by trimester and CST
            inflammation_fn=None,
            # dict(
            #     inflammation_cost=[0, 4, 8, 12],  # Placeholder values
            #     rel_risk=[1, 1.5, 2, 3],
            # ),
        )
        self.update_pars(pars, **kwargs)
        if self.pars.inflammation_fn is None:
            inflammation_fn = self.make_inflammation_fn()
            self.update_pars(inflammation_fn=inflammation_fn)

        self.p_ptb = ss.bernoulli(p=self.p_ptb)
        return

    def make_inflammation_fn(self):
        ic = np.array([0, 4, 8, 12], dtype=float)  # Placeholder values
        rr = np.array([1, 1, 1.5, 2], dtype=float)

        return dict(inflammation_cost=ic, rel_risk=rr)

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
        )
        return

    def set_prognoses(self, uids):
        super().set_prognoses(uids)

        # Set trimester of pregnancy
        self.trimester[uids] = 1

        # Update VMB dynamics for responders
        bv = self.sim.diseases.bv

        # determine when individuals will change stable CST during pregnancy
        responders = bv.basal_crispatus.uids.intersect(uids)
        dur_durable_cst_change = self.pars.dur_durable_cst_change.rvs(responders)
        self.ti_durable_cst_change[responders] = np.round(
            self.ti + dur_durable_cst_change
        )
        # Reset PTB status and inflammation score to false/0 at start of pregnancy (in case of multiple pregnancies)
        self.ptb[uids] = False
        self.inflammation_score[uids] = 0

        return

    def cond_prob(self, num, denom):
        n_num = np.count_nonzero(num & denom)
        n_denom = np.count_nonzero(denom)
        return sc.safedivide(n_num, n_denom)

    def update_states(self):

        # Compute inflammation scores for pregnant women
        bv = self.sim.diseases.bv
        pregnant_uids = self.pregnant.uids
        if len(pregnant_uids) > 0:
            trimester = self.trimester[pregnant_uids]
            cst = bv.cst[pregnant_uids]
            inflammation_costs = np.array(
                [
                    self.pars.inflammation_cost.get(int(trimester[i]), {}).get(
                        int(cst[i]), 0
                    )
                    for i in range(len(pregnant_uids))
                ]
            )
            self.inflammation_score[pregnant_uids] += inflammation_costs

        # Determine if any deliveries are happening this timestep, check for pre-term births based upon inflammation score
        deliveries = self.pregnant & (self.ti_delivery <= self.ti)
        if len(deliveries.uids) > 0:
            # Update PTB status based upon inflammation score
            inflammation_scores = self.inflammation_score[deliveries.uids]
            inflammation_score_bins = np.searchsorted(
                self.pars["inflammation_fn"]["inflammation_cost"][1:],
                inflammation_scores,
                side="left",
            )
            rel_sus_ptb = self.pars["inflammation_fn"]["rel_risk"][
                inflammation_score_bins
            ]
            self.rel_sus_ptb[deliveries.uids] *= rel_sus_ptb
            ptb_deliveries = self.p_ptb.filter(deliveries.uids)
            self.ptb[ptb_deliveries] = True
            self.results["ptbs"][self.ti] = len(ptb_deliveries)

            cst4 = bv.cst4
            cst3 = bv.cst3
            cst1 = bv.cst1

            self.results["ptbs_cst1"][self.ti] = np.count_nonzero(ptb_deliveries & cst1)
            self.results["ptbs_cst3"][self.ti] = np.count_nonzero(ptb_deliveries & cst3)

            self.results["ptbs_cst4"][self.ti] = np.count_nonzero(ptb_deliveries & cst4)

            self.results["deliveries_cst1"][self.ti] = np.count_nonzero(
                deliveries & cst1
            )
            self.results["deliveries_cst3"][self.ti] = np.count_nonzero(
                deliveries & cst3
            )
            self.results["deliveries_cst4"][self.ti] = np.count_nonzero(
                deliveries & cst4
            )
            self.results["ptb_prevalence"][self.ti] = self.cond_prob(
                ptb_deliveries, deliveries
            )
            self.results["deliveries"][self.ti] = np.count_nonzero(deliveries)
            cst4_deliveries = cst4 & deliveries
            cst3_deliveries = cst3 & deliveries
            cst1_deliveries = cst1 & deliveries
            self.results["ptb_prevalence_cst1"][self.ti] = self.cond_prob(
                ptb_deliveries, cst1_deliveries
            )
            self.results["ptb_prevalence_cst3"][self.ti] = self.cond_prob(
                ptb_deliveries, cst3_deliveries
            )
            self.results["ptb_prevalence_cst4"][self.ti] = self.cond_prob(
                ptb_deliveries, cst4_deliveries
            )

        # Make deliveries happen
        super().update_states()

        # Pull out women whose CST changes on this timestep as a result of pregnancy
        durable_cst_change = (
            self.pregnant & (self.ti_durable_cst_change <= self.ti)
        ).uids
        durable_cst_val = bv.durable_cst[durable_cst_change]
        durable_cst3 = durable_cst_change[durable_cst_val == 3]

        if len(durable_cst3) > 0:
            bv.durable_cst[durable_cst3] = 1
            bv.cst[durable_cst3] = 1

            bv.infected[durable_cst3] = False
            bv.susceptible[durable_cst3] = True
            bv.symptomatic[durable_cst3] = False
            bv.asymptomatic[durable_cst3] = False
            bv.ti_clearance[durable_cst3] = np.nan

            bv.ti_return_durable_cst[durable_cst3] = np.fmax(  # TODO: is this right?!
                self.ti_delivery[durable_cst3], bv.ti_return_durable_cst[durable_cst3]
            )
            self.rel_sus_ptb[durable_cst3] = 1
            self.ti_durable_cst_change[durable_cst3] = (
                np.nan
            )  # Reset the stable CST change time

        # Pull out women who delivered on this timestep for refractory period
        refractory_uids = self.pars.p_refractory.filter(deliveries.uids)
        if len(refractory_uids) > 0:
            dur_refractory = self.pars.dur_refractory.rvs(refractory_uids)
            self.dur_refractory[refractory_uids] = dur_refractory
            bv.cst[refractory_uids] = 4
            bv.set_prognoses(refractory_uids, new_cst=4)
            bv.durable_cst[refractory_uids] = (
                3  # Set stable CST to 3 for postpartum women
            )
            # ASSUME POST-PARTUM PERIOD REPLACES ANY EXISTING DURATION OF DURABLE CST CHANGE
            bv.ti_return_durable_cst[refractory_uids] = np.round(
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
