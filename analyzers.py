# Analyzer to compute results that will be used in calibration

import numpy as np
import starsim as ss
import sciris as sc
import matplotlib.pyplot as plt

class calib_results(ss.Analyzer):

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.define_states(
            # define states we will need for calibration targets
        )
        self.treated_uids = {}
        self.treated_ti = {}
        return

    def init_results(self):
        """Initialize results"""
        super().init_results()
        results = [
            ss.Result(
                "cst1_prevalence_hiv_neg",
                label="CST I prevalence in HIV negative",
                scale=False,
            ),
            ss.Result(
                "cst3_prevalence_hiv_neg",
                label="CST III prevalence in HIV negative",
                scale=False,
            ),
            ss.Result(
                'cst4_prevalence_hiv_neg',
                label='CST4 prevalence in HIV negative',
                scale=False
            ),
            ss.Result(
                'cst4_prevalence_hiv_pos',
                label='CST 4 prevalence in HIV negative',
                scale=False
            ),
            ss.Result(
                'cst4_incidence_hiv_pos', 
                label='CST 4 incidence in HIV positive women each month',
                scale=False
            ),
            ss.Result(
                'cst4_incidence_3m_hiv_neg', 
                label='CST 4 incidence at 3m post MTZ in HIV negative',
                scale=False
            ),
            ss.Result(
                'cst4_prevalence_6m_hiv_neg', 
                label='CST 4 prevalence at 6m post MTZ in HIV negative',
                scale=False
            ),
            ]
        self.define_results(*results)
        return

    def update_results(self):
        """Update results"""
        ti = self.ti
        people = self.sim.people
        hiv = self.sim.diseases.hiv
        vmb = self.sim.diseases.vmb
        def cond_prob(num, denom):
            n_num = np.count_nonzero(num & denom)
            n_denom = np.count_nonzero(denom)
            return sc.safedivide(n_num, n_denom)
        
        # CST prevalence in HIV negative & positive women
        self.results['cst1_prevalence_hiv_neg'][ti] = cond_prob(vmb.cst1, ~hiv.infected)
        self.results['cst3_prevalence_hiv_neg'][ti] = cond_prob(vmb.cst3, ~hiv.infected)
        self.results['cst4_prevalence_hiv_neg'][ti] = cond_prob(vmb.cst4, ~hiv.infected)
        self.results['cst4_prevalence_hiv_pos'][ti] = cond_prob(vmb.cst4, hiv.infected)

        # BV incidence/prevalence post MTZ
        year = self.t.datevec[ti].year
        if self.t.datevec[ti].day_of_year < 30:
            treated = (vmb.ti_treated == ti) & people.female & ~hiv.infected
            self.treated_uids[year] = people.uids[treated]
            self.treated_ti[year] = ti

        for followup, result_key in zip([3, 6], ['cst4_incidence_3m_hiv_neg', 'cst4_prevalence_6m_hiv_neg']):
            if year in self.treated_ti and ti == self.treated_ti[year] + followup:
                treated_uids = self.treated_uids[year]
                prevalence = cond_prob(vmb.cst4, treated_uids)
                self.results[result_key][ti] = prevalence

        # CST 4 incidence in HIV positive women on monthly basis
        at_risk = np.count_nonzero(people.female & hiv.infected & ~vmb.cst4)
        new_cases = np.count_nonzero((vmb.ti_cst_change == ti) & people.female & hiv.infected)
        self.results['cst4_incidence_hiv_pos'][ti] = sc.safedivide(new_cases, at_risk)
        return
    
    def step(self):
        return