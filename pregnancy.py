import starsim as ss
import numpy as np

__all__ = ["Pregnancy"]


class Pregnancy(ss.Pregnancy):

    @staticmethod
    def p_ptb(self, sim, uids):
        ptb_probs = self.rel_sus_ptb[uids] * self.pars["p_ptb"]
        return ptb_probs

    def __init__(self, pars=None, metadata=None, **kwargs):
        super().__init__(pars=pars, metadata=metadata, **kwargs)
        self.define_states(
            ss.FloatArr("rel_sus_ptb", default=1),
            ss.State("ptb", default=False, label="Preterm birth"),
            ss.FloatArr("trimester", default=0),
            ss.FloatArr("ti_stable_cst_change", default=np.nan, label="Time of stable CST change"),
            ss.FloatArr("dur_refractory", default=np.nan, label="Duration of refractory period"),
        )

        self.define_pars(
            p_ptb=0.057,  # Probability of preterm birth
            dur_stable_cst_change=ss.uniform(
                ss.dur(1, 'months'), ss.dur(6, 'months')),  # When in pregnancy stable CST change occurs
            dur_refractory=ss.uniform(
                ss.dur(9, 'months'), ss.dur(18, 'months')),
        )

        self.p_ptb = ss.bernoulli(p=self.p_ptb)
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
            ss.Result("ptbs_bv", dtype=int, scale=True, label="New preterm births associated BV"),
        )
        return
    

    def set_prognoses(self, uids, bv_update=False):
        if bv_update is False:
            super().set_prognoses(uids)

            # Set trimester of pregnancy
            self.trimester[uids] = 1
            
            # Update VMB dynamics for responders
            bv = self.sim.diseases.bv
            
            # determine when individuals will change stable CST during pregnancy
            responders = bv.basal_crispatus.uids.intersect(uids)
            dur_stable_cst_change = self.pars.dur_stable_cst_change.rvs(responders)
            self.ti_stable_cst_change[responders] = np.round(self.ti + dur_stable_cst_change)
            # bv.stable_cst[responders] = 1  # Set stable CST to 1 for responders

        
        # Determine pre-term birth
        ptb, no_ptb = self.p_ptb.split(uids)
        self.ptb[ptb] = True
        self.ptb[no_ptb] = False
        return

    def update_states(self):
        ptb_deliveries = self.pregnant & self.ptb & (self.ti_delivery <= self.ti)
        ptb_bv_deliveries = ptb_deliveries & self.sim.diseases.bv.infected
        self.results["ptbs"][self.ti] = np.count_nonzero(ptb_deliveries)
        self.results['ptbs_bv'][self.ti] = np.count_nonzero(ptb_bv_deliveries)
        
        # Pull out women whose CST changes on this timestep
        bv = self.sim.diseases.bv
        stable_cst_change = (self.pregnant & (self.ti_stable_cst_change <= self.ti)).uids
        if len(stable_cst_change) > 0:
            bv.stable_cst[stable_cst_change] = 1
            bv.cst[stable_cst_change] = 1
            
            # update PTB risk
            self.rel_sus_ptb[stable_cst_change] = 1
            self.set_prognoses(stable_cst_change, bv_update=True)
            
            bv.ti_return_stable_cst[stable_cst_change] = np.maximum(
                self.ti_delivery[stable_cst_change],
                bv.ti_return_stable_cst[stable_cst_change]
            )
            self.ti_stable_cst_change[stable_cst_change] = np.nan  # Reset the stable CST change time
        
        # Pull out women who delivered on this timestep for refractory period
        postpartum = self.pregnant & (self.ti_delivery <= self.ti)
        dur_refractory = self.pars.dur_refractory.rvs(postpartum)
        self.dur_refractory[postpartum] = dur_refractory
        bv.stable_cst[postpartum] = 4  # Set stable CST to 4 for postpartum women
        bv.ti_return_stable_cst[postpartum] = np.round(self.ti + dur_refractory) # Set time to return to stable CST after end of refractory period
        
        super().update_states()
        self.ptb[ptb_deliveries] = False

        # Find pregnant women and update trimester
        pregnant_uids = self.pregnant.uids
        time_pregnant = self.ti - self.ti_pregnant[pregnant_uids]
        trimester = np.select(
            [time_pregnant <= 3, time_pregnant <= 6], [1, 2], default=3
        )
        self.trimester[pregnant_uids] = trimester

        postpartum_uids = self.postpartum.uids
        self.trimester[postpartum_uids] = 0

        return