"""
Create a model of HIV and BV in South Africa
"""

# %% Imports and settings
import sciris as sc
import starsim as ss
import stisim as sti
import pandas as pd
from bv import BV
from pregnancy import Pregnancy  # rel_sus_ptb patch for bug
from connectors import hiv_bv  # rel_sus rel_trans patch for bug
from interventions import make_intvs
from analyzers import calibresults

time_units = dict(dt=ss.months(1))


def make_hiv(hiv_pars=None, time_units=None):
    """Make HIV arguments for sim"""
    hiv_pars = sc.mergedicts(
        dict(
            beta_m2f=ss.permonth(0.03),
            beta_m2c=ss.permonth(0.2),
            eff_condom=0.95,
            rel_init_prev=0.02,
            dur_on_art=ss.lognorm_ex(ss.years(8), ss.years(5)),
            **time_units,
        ),
        hiv_pars,
    )
    hiv = sti.HIV(
        pars=hiv_pars,
        init_prev_data=pd.read_csv("data/init_prev_hiv.csv"),
    )
    return hiv


def make_vmb(pars=None, time_units=None):
    """Make VMB arguments for sim"""
    vmb_pars = sc.mergedicts(
        dict(
            p_douching=ss.bernoulli(p=0.0),
            p_poor_menstrual_hygiene=ss.bernoulli(p=0.0),
            p_circumcised=ss.bernoulli(
                p=0.45
            ),  # https://pophealthmetrics.biomedcentral.com/articles/10.1186/s12963-016-0073-5/tables/1
            durable_cst_distribution=ss.choice([1, 3], p=[0.15, 0.85]),
            rr_sex=2,
            p_cst_change=sc.objdict(
                cst1=0.1,  # Probability of transition from CST 1 to CST 3
                cst3=0.06,  # Probability of transition from CST 3 to CST 4
            ),
            dur2clear=sc.objdict(
                cst3=ss.uniform(ss.weeks(1), ss.weeks(18)),  #
                cst4=ss.lognorm_im(
                    2.03, 1.78
                ),  # Natural clearance https://www.sciencedirect.com/science/article/abs/pii/S0002937803010421?via%3Dihub
                male=ss.uniform(ss.weeks(1), ss.weeks(18)),
            ),
            **time_units,
        ),
        pars,
    )
    vmb = BV(pars=vmb_pars)
    return vmb


def make_sim_components(
    n_agents=2e4,
    start=1990,
    stop=2030,
    verbose=1 / 12,
    seed=1,
    vmb_pars=None,
    hiv_pars=None,
    mtz_pars=None,
    nw_pars=None,
    connector_pars=None,
    use_pathways=False,
    routine_prenatal_start_year=None,
    p_non_bv_vds=0.2,
):

    total_pop = {
        1990: 40746267,
        2000: 47159718,
        2010: 52344051,
        2020: 60562381,
    }[start]
    sim_args = dict(
        total_pop=total_pop,
        start=ss.date(start),
        stop=ss.date(stop),
        **time_units,
        verbose=verbose,
        rand_seed=seed,
    )

    ####################################################################################################################
    # Demographic modules
    ####################################################################################################################
    fertility_data = pd.read_csv(f"data/asfr.csv")
    pregnancy = Pregnancy(
        fertility_rate=fertility_data, **time_units  # pars=sc.objdict(p_ptb=0.09),
    )
    death_data = pd.read_csv(f"data/deaths.csv")
    death = ss.Deaths(death_rate=death_data, rate_units=1, **time_units)
    demographics = [pregnancy, death]

    ####################################################################################################################
    # People and networks
    ####################################################################################################################
    ppl = ss.People(
        n_agents,
        age_data=pd.read_csv(f"data/age_dist_{start}.csv", index_col="age")["value"],
    )

    sexual = sti.StructuredSexual(
        pars=nw_pars,
        condom_data=pd.read_csv(f"data/condom_use.csv"),
        **time_units,
    )
    maternal = ss.MaternalNet(**time_units)
    networks = [sexual, maternal]

    ####################################################################################################################
    # Diseases
    ####################################################################################################################
    vmb = make_vmb(vmb_pars, time_units)
    diseases = [vmb]
    hiv = make_hiv(hiv_pars, time_units)
    diseases.append(hiv)

    ####################################################################################################################
    # Connectors
    ####################################################################################################################
    connectors = []
    connector = hiv_bv(hiv_module=hiv, bv_module=vmb, pars=connector_pars, **time_units)
    connectors.append(connector)

    ####################################################################################################################
    # Interventions and analyzers
    ####################################################################################################################
    intvs = make_intvs(
        mtz_pars=mtz_pars,
        time_units=time_units,
        year_end=stop,
        use_pathways=use_pathways,
        routine_prenatal_start_year=routine_prenatal_start_year,
        p_non_bv_vds=p_non_bv_vds,
    )

    analyzers = [calibresults()]

    sim_args.update(
        dict(
            people=ppl,
            demographics=demographics,
            diseases=diseases,
            networks=networks,
            connectors=connectors,
            analyzers=analyzers,
            interventions=intvs,
        )
    )
    return sim_args


def make_sim(
    start=1990,
    stop=2030,
    seed=1,
    vmb_pars=None,
    hiv_pars=None,
    nw_pars=None,
    mtz_pars=None,
    verbose=1 / 12,
    art_coverage=0.9,  # 7,
):
    """Make the sim"""
    sim_args = make_sim_components(
        start=start,
        stop=stop,
        seed=seed,
        verbose=verbose,
        vmb_pars=vmb_pars,
        hiv_pars=hiv_pars,
        nw_pars=nw_pars,
        mtz_pars=mtz_pars,
        art_coverage=art_coverage,
    )
    sim = ss.Sim(
        **sim_args,
    )
    return sim


def load_calib_pars(calib, i=0):
    row = calib.df.iloc[i].to_dict()
    hiv_pars = {}
    nw_pars = {}
    vmb_pars = {}
    connector_pars = {}
    mtz_pars = {}
    mtz_pars["responders"] = dict(
        durable_cst1=1,
        durable_cst3=0.75,
    )

    p_cst_change = sc.objdict(
        cst1=0.1,  # Probability of transition from CST 1 to CST 3
        cst3=0.05,  # Probability of transition from CST 3 to CST 4
    )

    cst1 = None
    for k, v in row.items():
        if k.startswith("hiv_bv_"):
            connector_pars[k.replace("hiv_bv_", "")] = v
        elif k.startswith("hiv_"):
            hiv_pars[k.replace("hiv_", "")] = v
        elif k.startswith("nw_"):
            k = k.replace("nw_", "")  # As above
            nw_pars[k] = v
        elif k.startswith("vmb_"):
            key = k.replace("vmb_", "")
            if key.startswith("p_cst_change_"):
                cst = key.replace("p_cst_change_", "")
                p_cst_change[cst] = v
            elif key == "durable_cst_distribution_cst1":
                cst1 = v
            else:
                vmb_pars[key] = v
        elif k.startswith("mtz_"):
            mtz_pars["responders"]["durable_cst3"] = v

    if p_cst_change:
        vmb_pars["p_cst_change"] = p_cst_change

    if cst1 is not None:
        cst3 = 1 - cst1
        vmb_pars["durable_cst_distribution"] = ss.choice([1, 3], p=[cst1, cst3])

    return dict(
        hiv_pars=hiv_pars,
        nw_pars=nw_pars,
        vmb_pars=vmb_pars,
        connector_pars=connector_pars,
        mtz_pars=mtz_pars,
    )


if __name__ == "__main__":

    # SETTINGS
    seed = 1
    to_run = [
        "run_single",
        "plot_single",
    ]
    do_save = True
    use_calib = False

    if "run_single" in to_run:
        if use_calib:
            calib = sc.loadobj("results/southafrica_calib_BV_may27.obj")
            calib_pars = load_calib_pars(calib)
            sim = make_sim(seed=seed, start=1990, stop=2030, **calib_pars)
        else:
            sim = make_sim(seed=seed, start=1990, stop=2030)
        sim.run()
        print("Susceptible remaining:", sim.results.hiv["n_susceptible"][-1])
        print("Prevalence at end:", sim.results.hiv["prevalence_15_49"][-1])
        df = sim.to_df(
            resample="year", use_years=True, sep="_"
        )  # Export results aggregated annually for comparability with data

        rr_bv = (
            df["calibresults_hiv_incidence_bv_pos"]
            / df["calibresults_hiv_incidence_bv_neg"]
        )
        if do_save:
            sc.saveobj("results/hiv_bv_sim.df", df)

    if "plot_single" in to_run:
        df = sc.loadobj("results/hiv_bv_sim.df")
        from plot_sims import plot_hiv_sims

        plot_hiv_sims(
            df, start_year=1990, end_year=2030, which="single", title="hiv_bv"
        )
        print("Done.")
