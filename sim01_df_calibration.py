import numpy as np
from scipy import stats

rng = np.random.default_rng(20261124)

# Real design: n per ancestry group, k covariates partialled out within group.
n_eur, n_afr = 539, 110
# within-group residualization covariates: 4 PAM50 dummies + purity + stromal + immune + adipocyte
k = 8
R = 40000          # independent gene-pairs under the null
rho = 0.35         # true WITHIN-group partial correlation, EQUAL in both groups (null of no difference)

def one_group(n, k, rho):
    # design with intercept + k covariates
    Z = rng.standard_normal((n, k))
    # latent residual pair with correlation rho
    L = np.linalg.cholesky(np.array([[1.0, rho], [rho, 1.0]]))
    e = rng.standard_normal((n, 2)) @ L.T
    # covariate effects on X and Y (arbitrary, they get regressed out)
    bx = rng.standard_normal(k)
    by = rng.standard_normal(k)
    X = Z @ bx + e[:, 0]
    Y = Z @ by + e[:, 1]
    # residualize on [1, Z]
    D = np.column_stack([np.ones(n), Z])
    # projection residuals via lstsq
    bxh, *_ = np.linalg.lstsq(D, X, rcond=None)
    byh, *_ = np.linalg.lstsq(D, Y, rcond=None)
    rx = X - D @ bxh
    ry = Y - D @ byh
    r = np.corrcoef(rx, ry)[0, 1]
    r = np.clip(r, -0.999999, 0.999999)
    return np.arctanh(r)  # Fisher z

z_eur = np.empty(R)
z_afr = np.empty(R)
for i in range(R):
    z_eur[i] = one_group(n_eur, k, rho)
    z_afr[i] = one_group(n_afr, k, rho)

zdiff = z_eur - z_afr  # true value 0 under the null

var_uncorr = 1.0/(n_eur - 3) + 1.0/(n_afr - 3)
var_corr   = 1.0/(n_eur - k - 3) + 1.0/(n_afr - k - 3)

emp_var = zdiff.var(ddof=1)

def report(label, var):
    se = np.sqrt(var)
    stat = zdiff / se
    p = 2 * stats.norm.sf(np.abs(stat))
    t1 = np.mean(p < 0.05)
    mcse = np.sqrt(t1 * (1 - t1) / R)
    ks = stats.kstest(p, 'uniform').pvalue
    # 95% CI coverage of true 0
    lo = zdiff - 1.96 * se
    hi = zdiff + 1.96 * se
    cov = np.mean((lo <= 0) & (0 <= hi))
    print(f"  {label:12s} theoretical var={var:.6f} SE={se:.4f}")
    print(f"      type-I @0.05 = {t1:.4f} (MCSE {mcse:.4f}, nominal 0.0500)")
    print(f"      p-value uniform KS p = {ks:.3f}   95% CI coverage = {cov:.4f}")

print(f"n_eur={n_eur} n_afr={n_afr} k={k} rho={rho} reps={R}")
print(f"empirical var(zdiff) = {emp_var:.6f}")
print(f"ratio empirical/uncorrected theory = {emp_var/var_uncorr:.3f}")
print(f"ratio empirical/corrected   theory = {emp_var/var_corr:.3f}")
print()
report("uncorrected", var_uncorr)
report("corrected",   var_corr)
