import numpy as np
import stisim as sti
import starsim as ss

class BV(sti.BV):
    """
    This class extends the base BV class to include additional functionality
    for establishing whether a woman has basal crispatus levels, which is leveraged
    by oleic acid and pregnancy modules.
    """

    def __init__(self, pars=None, name='bv', **kwargs):
        super().__init__(name=name, **kwargs)
        self.define_states(
            ss.State("basal_crispatus", default=False, label="Basal crispatus levels"),
            ss.FloatArr("orig_stable_cst", default=np.nan, label="Original stable CST"),
            ss.FloatArr("ti_return_stable_cst", default=np.nan, label="Time of return to original stable CST"),
        )
        
        self.define_pars(
            basal_crispatus={
                "stable_cst1": 1,  # Probability of basal crispatus in stable CST1
                "stable_cst3": 0.5,  # Probability of basal crispatus in stable CST3
                "stable_cst4": 0.05,  # Probability of basal crispatus in stable CST4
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
        p_basal_crispatus[stable_cst_val == 1] = self.pars.basal_crispatus["stable_cst1"]
        p_basal_crispatus[stable_cst_val == 3] = self.pars.basal_crispatus["stable_cst3"]
        p_basal_crispatus[stable_cst_val == 4] = self.pars.basal_crispatus["stable_cst4"]
        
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