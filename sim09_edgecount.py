import numpy as np
from scipy import stats

rng = np.random.default_rng(90909)

G = 40                      # genes
N_eur, N_afr = 220, 90      # scaled sample sizes (AFR kept small)
S = 4                       # subtypes
alpha_edge = 0.01           # per-edge two-sided threshold
zcut = stats.norm.isf(alpha_edge/2)
k_sub = S - 1
B = 199
reps = 400
iu = np.triu_indices(G, 1)
P = len(iu[0])

props_eur = np.array([0.45,0.25,0.15,0.15])
props_afr = np.array([0.20,0.20,0.35,0.25])

# one shared within-subtype covariance per subtype (same across ancestry under the null)
def rand_corr(G, rng, strength=0.4):
    A = rng.standard_normal((G, 3))
    C = A @ A.T
    d = np.sqrt(np.diag(C))
    C = C / np.outer(d, d)
    return (1-strength)*np.eye(G) + strength*C

cov_sub = [rand_corr(G, rng) for _ in range(S)]
chol_sub = [np.linalg.cholesky(c) for c in cov_sub]
mean_sub = rng.standard_normal((S, G)) * 1.2

def design_resid(M, sub):
    # residualize columns of M (n x G) on subtype dummies + intercept
    n = M.shape[0]
    D = np.zeros((n, S)); D[np.arange(n), sub] = 1.0
    beta, *_ = np.linalg.lstsq(D, M, rcond=None)
    return M - D @ beta

def corrmat(R):
    Rc = R - R.mean(0)
    s = np.sqrt((Rc**2).sum(0))
    s[s==0] = 1.0
    Rn = Rc / s
    return Rn.T @ Rn   # correlation matrix (G x G)

def gen(n, props, ancestry_shift=None):
    sub = rng.choice(S, size=n, p=props)
    M = np.empty((n, G))
    for s in range(S):
        idx = np.where(sub==s)[0]; m=len(idx)
        if m==0: continue
        M[idx] = mean_sub[s] + rng.standard_normal((m,G)) @ chol_sub[s].T
    if ancestry_shift is not None:
        mean_mult, var_mult = ancestry_shift
        # shift means and scale variances WITHOUT changing within-subtype correlations
        M = (M - M.mean(0)) * np.sqrt(var_mult) + M.mean(0) + mean_mult
    return M, sub

def edge_count(Me, se, Ma, sa):
    Re = design_resid(Me, se); Ra = design_resid(Ma, sa)
    Ce = corrmat(Re)[iu]; Ca = corrmat(Ra)[iu]
    ze = np.arctanh(np.clip(Ce,-0.999999,0.999999))
    za = np.arctanh(np.clip(Ca,-0.999999,0.999999))
    var = 1.0/(Me.shape[0]-k_sub-3) + 1.0/(Ma.shape[0]-k_sub-3)
    stat = (ze-za)/np.sqrt(var)
    return int(np.sum(np.abs(stat) > zcut))

def run(ancestry_shift_afr=None, label=""):
    rej = np.zeros(reps, bool)
    obs_counts = np.empty(reps)
    for i in range(reps):
        Me, se = gen(N_eur, props_eur)
        Ma, sa = gen(N_afr, props_afr, ancestry_shift=ancestry_shift_afr)
        obs = edge_count(Me, se, Ma, sa)
        obs_counts[i] = obs
        # subtype-matched permutation null for the edge count
        Mall = np.vstack([Me, Ma]); sall = np.concatenate([se, sa])
        grp = np.concatenate([np.zeros(N_eur,int), np.ones(N_afr,int)])
        null = np.empty(B)
        for b in range(B):
            g = grp.copy()
            for s in range(S):
                idx = np.where(sall==s)[0]
                g[idx] = rng.permutation(g[idx])
            ee = g==0; aa = g==1
            null[b] = edge_count(Mall[ee], sall[ee], Mall[aa], sall[aa])
        p = (1 + np.sum(null >= obs)) / (B+1)
        rej[i] = p < 0.05
    r = rej.mean(); mcse = np.sqrt(r*(1-r)/reps)
    print(f"  {label:42s} edge-count test rejection = {r:.3f} (MCSE {mcse:.3f}); mean obs edges {obs_counts.mean():.1f}/{P}")

print(f"G={G} pairs={P} N={N_eur}/{N_afr} S={S} alpha_edge={alpha_edge} B={B} reps={reps}")
print("nominal rejection under the null = 0.05\n")
print(" Scenario 9: edge-count permutation test ")
run(None, "null: equal within-subtype correlations")
run((1.5, 2.0), "exch-fail: AFR within-subtype mean+var shifted, corr equal")
run((3.0, 4.0), "exch-fail severe: larger AFR mean+var shift, corr equal")
