import numpy as np
from scipy import stats

rng = np.random.default_rng(424242)

n_eur, n_afr = 539, 110
S = 5

def resid_within_subtype(v, sub, S):
    # regress v on subtype dummies (with intercept) within this sample, return residuals
    D = np.zeros((len(v), S))
    D[np.arange(len(v)), sub] = 1.0
    beta, *_ = np.linalg.lstsq(D, v, rcond=None)  # per-subtype means
    return v - D @ beta

def gen_group(n, props, rho_by_sub, mean_by_sub):
    sub = rng.choice(S, size=n, p=props)
    X = np.empty(n); Y = np.empty(n)
    for s in range(S):
        idx = np.where(sub == s)[0]
        m = len(idx)
        if m == 0:
            continue
        L = np.linalg.cholesky(np.array([[1.0, rho_by_sub[s]],[rho_by_sub[s],1.0]]))
        e = rng.standard_normal((m, 2)) @ L.T
        X[idx] = mean_by_sub[s,0] + e[:,0]
        Y[idx] = mean_by_sub[s,1] + e[:,1]
    return X, Y, sub

def fisher_z(r):
    r = np.clip(r, -0.999999, 0.999999)
    return np.arctanh(r)

def corr(a, b):
    return np.corrcoef(a, b)[0,1]

# Scenario 2: subtype imbalance, NO ancestry effect
# different within-subtype correlations, imbalanced proportions, identical within-subtype dists across ancestry
props_eur = np.array([0.55,0.15,0.10,0.10,0.10])
props_afr = np.array([0.20,0.10,0.35,0.20,0.15])
rho_sub   = np.array([0.15,0.30,0.55,0.25,0.45])
means = rng.standard_normal((S,2)) * 1.5   # subtype-specific means, same for both ancestries

reps = 1000
B = 299
k_sub = S - 1   # covariates partialled (subtype), excluding intercept

p_naive = np.empty(reps)
p_resid = np.empty(reps)
p_perm  = np.empty(reps)

var_corr = 1.0/(n_eur-k_sub-3) + 1.0/(n_afr-k_sub-3)

for i in range(reps):
    Xe,Ye,se = gen_group(n_eur, props_eur, rho_sub, means)
    Xa,Ya,sa = gen_group(n_afr, props_afr, rho_sub, means)

    # (1) naive pooled correlation per group
    zdiff_naive = fisher_z(corr(Xe,Ye)) - fisher_z(corr(Xa,Ya))
    se_naive = np.sqrt(1.0/(n_eur-3)+1.0/(n_afr-3))
    p_naive[i] = 2*stats.norm.sf(abs(zdiff_naive/se_naive))

    # (2) residualize on subtype within group, then pooled correlation, df-corrected parametric test
    rXe = resid_within_subtype(Xe, se, S); rYe = resid_within_subtype(Ye, se, S)
    rXa = resid_within_subtype(Xa, sa, S); rYa = resid_within_subtype(Ya, sa, S)
    zdiff_resid = fisher_z(corr(rXe,rYe)) - fisher_z(corr(rXa,rYa))
    p_resid[i] = 2*stats.norm.sf(abs(zdiff_resid/np.sqrt(var_corr)))

    # (3) subtype-matched permutation of the residual statistic
    Xall = np.concatenate([Xe,Xa]); Yall = np.concatenate([Ye,Ya])
    sall = np.concatenate([se,sa])
    grp  = np.concatenate([np.zeros(n_eur,int), np.ones(n_afr,int)])
    obs = zdiff_resid
    null = np.empty(B)
    for b in range(B):
        g = grp.copy()
        for s in range(S):
            idx = np.where(sall==s)[0]
            g[idx] = rng.permutation(g[idx])
        ee = g==0; aa = g==1
        rXe2 = resid_within_subtype(Xall[ee], sall[ee], S); rYe2 = resid_within_subtype(Yall[ee], sall[ee], S)
        rXa2 = resid_within_subtype(Xall[aa], sall[aa], S); rYa2 = resid_within_subtype(Yall[aa], sall[aa], S)
        null[b] = fisher_z(corr(rXe2,rYe2)) - fisher_z(corr(rXa2,rYa2))
    p_perm[i] = (1 + np.sum(np.abs(null) >= np.abs(obs))) / (B+1)

def t1(p):
    r = np.mean(p<0.05); return r, np.sqrt(r*(1-r)/len(p))

print(" Scenario 2: subtype imbalance, NO true ancestry effect (nominal type-I = 0.05) ")
for name,p in [("naive pooled",p_naive),("residual-only parametric",p_resid),("subtype-matched permutation",p_perm)]:
    r,se_ = t1(p)
    print(f"  {name:28s} type-I = {r:.3f}  (MCSE {se_:.3f})")

# Scenario 3: estimand, pooled residual vs within-subtype meta
props_bal = np.array([0.2,0.2,0.2,0.2,0.2])
rho_base  = np.array([0.15,0.30,0.55,0.25,0.45])

def run_estimand(rho_eur, rho_afr, reps=1500):
    pooled = np.empty(reps); meta = np.empty(reps)
    p_pooled = np.empty(reps); p_meta = np.empty(reps)
    for i in range(reps):
        Xe,Ye,se = gen_group(n_eur, props_bal, rho_eur, means)
        Xa,Ya,sa = gen_group(n_afr, props_bal, rho_afr, means)
        rXe = resid_within_subtype(Xe, se, S); rYe = resid_within_subtype(Ye, se, S)
        rXa = resid_within_subtype(Xa, sa, S); rYa = resid_within_subtype(Ya, sa, S)
        zd_pool = fisher_z(corr(rXe,rYe)) - fisher_z(corr(rXa,rYa))
        vp = 1.0/(n_eur-k_sub-3)+1.0/(n_afr-k_sub-3)
        pooled[i] = zd_pool
        p_pooled[i] = 2*stats.norm.sf(abs(zd_pool/np.sqrt(vp)))
        # within-subtype meta
        num=0.0; den=0.0
        for s in range(S):
            ie = se==s; ia = sa==s
            ne=ie.sum(); na=ia.sum()
            if ne>5 and na>5:
                zd = fisher_z(corr(Xe[ie],Ye[ie])) - fisher_z(corr(Xa[ia],Ya[ia]))
                w = 1.0/(1.0/(ne-3)+1.0/(na-3))
                num += w*zd; den += w
        meta[i] = num/den
        p_meta[i] = 2*stats.norm.sf(abs((num/den)*np.sqrt(den)))
    return pooled, meta, p_pooled, p_meta

print("\n Scenario 3: pooled-residual vs within-subtype meta (estimand) ")
# (a) no ancestry effect anywhere
po,me,pp,pm = run_estimand(rho_base, rho_base)
print(f"(a) no effect: pooled mean zdiff={po.mean():+.3f}, meta mean={me.mean():+.3f}; power pooled={np.mean(pp<0.05):.3f}, meta={np.mean(pm<0.05):.3f}")
# (b) effect in ONE subtype (subtype 2 weaker in AFR)
rho_afr_b = rho_base.copy(); rho_afr_b[2] = 0.15
po,me,pp,pm = run_estimand(rho_base, rho_afr_b)
print(f"(b) one-subtype effect (s2 0.55->0.15 in AFR): pooled mean={po.mean():+.3f}, meta mean={me.mean():+.3f}; power pooled={np.mean(pp<0.05):.3f}, meta={np.mean(pm<0.05):.3f}")
# (c) opposing effects that cancel in the pool
rho_eur_c = rho_base.copy(); rho_afr_c = rho_base.copy()
rho_afr_c[0] = rho_base[0]+0.25   # AFR tighter in s0
rho_afr_c[2] = rho_base[2]-0.25   # AFR looser in s2
po,me,pp,pm = run_estimand(rho_eur_c, rho_afr_c)
print(f"(c) opposing (AFR +0.25 s0, -0.25 s2): pooled mean={po.mean():+.3f}, meta mean={me.mean():+.3f}; power pooled={np.mean(pp<0.05):.3f}, meta={np.mean(pm<0.05):.3f}")
print("    (meta uses signed fixed-effect combine; |pooled| small under cancellation shows masking)")
