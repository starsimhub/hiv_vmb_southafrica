import numpy as np
import starsim as ss
import sciris as sc

module = sc.objdict({"dt": ss.months(1)})
d = ss.lognorm_ex(
    mean=ss.months(24), std=ss.months(190.49), strict=False, module=module
)
print("1-month timesteps")
print(f"mean (number of timesteps): {np.mean(d.rvs(1000000))}")
print(f"median (number of timesteps): {np.median(d.rvs(10000000))}")
print(f"lower 30% quantile (number of timesteps): {np.quantile(d.rvs(10000000), 0.30)}")
print(f"upper 90% quantile (number of timesteps): {np.quantile(d.rvs(10000000), 0.90)}")
