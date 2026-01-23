import starsim as ss


class hiv_bv(ss.Connector):

    def __init__(self, hiv_module, bv_module, pars=None, **kwargs):
        super().__init__()

        self.hiv = hiv_module
        self.bv = bv_module
        self.define_pars(
            # Changes to HIV due to BV
            rel_sus_hiv_cst4=2,  # PLACEHOLDER: BV leads to 2x risk of HIV acquisition
            rel_trans_hiv_cst4=2.5,  # PLACEHOLDER: BV leads to 2x risk of HIV transmission
            rel_sus_hiv_cst3=1.5,  # PLACEHOLDER: CST III leads to 2x risk of HIV acquisition
            rel_trans_hiv_cst3=1.75,  # PLACEHOLDER: CST III leads to 2x risk of HIV transmission
        )
        self.update_pars(pars, **kwargs)

        return

    def step(self):

        # Now apply relative risks for those with BV
        cst4 = self.bv.cst4.uids
        cst3 = self.bv.cst3.uids
        self.hiv.rel_trans[cst4] *= self.pars.rel_trans_hiv_cst4
        self.hiv.rel_sus[cst4] *= self.pars.rel_sus_hiv_cst4
        self.hiv.rel_trans[cst3] *= self.pars.rel_trans_hiv_cst3
        self.hiv.rel_sus[cst3] *= self.pars.rel_sus_hiv_cst3
        return
