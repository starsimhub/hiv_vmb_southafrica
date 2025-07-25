import numpy as np
import stisim as sti
import starsim as ss


class BV(sti.BV):
    """
    This class extends the base BV class to include additional functionality
    for establishing whether a woman has basal crispatus levels, which is leveraged
    by oleic acid and pregnancy modules.
    """

    def __init__(self, pars=None, name="bv", **kwargs):
        super().__init__(name=name, **kwargs)
        self.define_states(
            ss.State("basal_crispatus", default=False, label="Basal crispatus levels"),
            ss.FloatArr("orig_stable_cst", default=np.nan, label="Original stable CST"),
            ss.FloatArr(
                "ti_return_stable_cst",
                default=np.nan,
                label="Time of return to original stable CST",
            ),
        )

        self.define_pars(
            basal_crispatus={
                "stable_cst1": 1,  # Probability of basal crispatus in stable CST1
                "stable_cst3": 0.5,  # Probability of basal crispatus in stable CST3
                "stable_cst4": 0.01,  # Probability of basal crispatus in stable CST4
            }
        )
        self.update_pars(pars, **kwargs)
        self.p_basal_crispatus = ss.bernoulli(p=self.p_basal_crispatus)
        return

    @staticmethod
    def p_basal_crispatus(self, sim, uids):
        """
        Calculate the probability of having basal crispatus based on stable CST.
        """

        stable_cst_val = self.stable_cst[uids]
        p_basal_crispatus = np.zeros_like(uids, dtype=float)

        # Apply the response probabilities based on stable CST
        p_basal_crispatus[stable_cst_val == 1] = self.pars.basal_crispatus[
            "stable_cst1"
        ]
        p_basal_crispatus[stable_cst_val == 3] = self.pars.basal_crispatus[
            "stable_cst3"
        ]
        p_basal_crispatus[stable_cst_val == 4] = self.pars.basal_crispatus[
            "stable_cst4"
        ]

        return p_basal_crispatus

    def set_basal_crispatus(self, upper_age=None):

        f_uids = self._get_uids(upper_age=upper_age)
        self.basal_crispatus[f_uids] = self.p_basal_crispatus.rvs(f_uids)
        return

    def set_cst(self, upper_age=None):
        """
        Override the set_cst method to include setting basal crispatus levels.
        """

        super().set_cst(upper_age=upper_age)
        f_uids = self._get_fuids(upper_age=upper_age)
        self.orig_stable_cst[f_uids] = self.stable_cst[f_uids]
        self.set_basal_crispatus(upper_age=upper_age)
        return

    def step_state(self):
        """
        Override the step method to update the time of original stable CST.
        """
        super().step_state()

        # transient stable cst state change
        ti = self.ti
        new_stable = (self.ti_return_stable_cst <= ti).uids
        if len(new_stable):
            self.stable_cst[new_stable] = self.orig_stable_cst[new_stable]
            self.ti_return_stable_cst[new_stable] = np.nan  # Reset

    def clear_infection(self, uids):
        """
        Override the clear_infection method to update pregnancy.
        """
        super().clear_infection(uids)
        self.update_pregnancy(uids, cleared=True)

    def update_pregnancy(self, uids, cleared=False):
        pregnancy = self.sim.demographics.pregnancy
        if cleared:  # Update PTB risk for those who have cleared infection
            pregnant = uids.intersect(pregnancy.pregnant.uids)
            stable_cst_val = self.stable_cst[pregnant]
            cst34_uids = pregnant[(stable_cst_val == 3) | (stable_cst_val == 4)]
            # TODO: figure out if this should be all pregnant women or just those who were going to have ptbs
            pregnant_ptbs = cst34_uids[pregnancy.ptb[cst34_uids]]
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
