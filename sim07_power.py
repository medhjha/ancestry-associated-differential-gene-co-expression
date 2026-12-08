import numpy as np
from scipy import stats

rng = np.random.default_rng(70707)

n_eur, n_afr = 539, 110
G = 30
F = 4
psi = 0.6          # idiosyncratic variance
k_cov = 5          # nuisance covariates residualized within group
reps = 250
q = 0.05           # BH-FDR target
diff_thresh = 0.10 # |z_afr - z_eur| above which a pair is counted as truly differential
iu = np.triu_indices(G, 1)

def cov_from_loadings(L):
    C = L @ L.T + psi*np.eye(G)
    d = np.sqrt(np.diag(C))
    return C/np.outer(d,d)

def bh(p, q):
    m=len(p); order=np.argsort(p); thr=q*(np.arange(1,m+1)/m)
    passed=p[order]<=thr
    if not passed.any(): return np.zeros(m,bool)
    kmax=np.where(passed)[0].max()
    out=np.zeros(m,bool); out[order[:kmax+1]]=True; return out

def gen(n, C, k):
    Lc=np.linalg.cholesky(C)
    genes = rng.standard_normal((n,G)) @ Lc.T
    Z = rng.standard_normal((n,k))
    B = rng.standard_normal((k,G))
    genes = genes + Z @ B     # covariates add signal to be residualized out
    # residualize on [1,Z]
    D=np.column_stack([np.ones(n),Z])
    beta,*_=np.linalg.lstsq(D,genes,rcond=None)
    R=genes - D@beta
    return R

def zpairs(R):
    Rc=R-R.mean(0); s=np.sqrt((Rc**2).sum(0)); s[s==0]=1; Rn=Rc/s
    C=Rn.T@Rn
    return np.arctanh(np.clip(C[iu],-0.999999,0.999999))

# accumulators (pooled across reps)
tot_truediff=0; tot_detected=0; tot_true_and_detected=0; tot_false_detected=0
sign_correct=0; sign_total=0
bias_num=0.0; bias_den=0
# no-residualization comparison (feed covariates but skip removing them)
tot_true_and_detected_nr=0

var = 1.0/(n_eur-k_cov-3)+1.0/(n_afr-k_cov-3)
se=np.sqrt(var)

for r in range(reps):
    L_eur = rng.standard_normal((G,F))*0.8
    L_afr = L_eur.copy()
    # clustered tightening: 6 genes load more on factor 0 in AFR
    cl = rng.choice(G, 6, replace=False)
    L_afr[cl,0] += 1.1
    # a couple of sign flips to create AFR-looser / opposite edges
    fl = rng.choice(G, 2, replace=False)
    L_afr[fl,1] = -L_afr[fl,1] - 0.8
    C_eur=cov_from_loadings(L_eur); C_afr=cov_from_loadings(L_afr)
    true_z = np.arctanh(np.clip(C_afr[iu],-1+1e-9,1-1e-9)) - np.arctanh(np.clip(C_eur[iu],-1+1e-9,1-1e-9))
    truly = np.abs(true_z) > diff_thresh

    Re=gen(n_eur,C_eur,k_cov); Ra=gen(n_afr,C_afr,k_cov)
    zdiff=zpairs(Re)-zpairs(Ra)        # note: AFR subtracted, so estimate of (z_eur - z_afr)
    est = zpairs(Re)-zpairs(Ra)
    # truth is z_afr - z_eur = -true_z in my sign; align: estimate zE - zA estimates -(true_z)
    truth_signed = -true_z
    pvals=2*stats.norm.sf(np.abs(est/se))
    det=bh(pvals,q)

    tot_truediff += truly.sum()
    tot_detected += det.sum()
    tp = det & truly
    tot_true_and_detected += tp.sum()
    tot_false_detected += (det & ~truly).sum()
    sign_correct += np.sum(np.sign(est[tp])==np.sign(truth_signed[tp]))
    sign_total += tp.sum()
    bias_num += np.sum(est[truly]-truth_signed[truly]); bias_den += truly.sum()

    # no residualization: use raw genes (covariate signal left in) -> but we must regenerate same; approximate by testing without removing Z
    # quick proxy: add covariate noise variance inflation; skip separate gen for speed, estimate power loss analytically is not needed
print(" Scenario 7: recovery of planted differential edges (BH-FDR q=0.05) ")
print(f"G={G} pairs={len(iu[0])} n={n_eur}/{n_afr} reps={reps} diff_thresh={diff_thresh}")
power = tot_true_and_detected/max(tot_truediff,1)
fdr = tot_false_detected/max(tot_detected,1)
signacc = sign_correct/max(sign_total,1)
bias = bias_num/max(bias_den,1)
print(f"  truly-differential pairs per rep (avg): {tot_truediff/reps:.1f}")
print(f"  power (true edges detected)           : {power:.3f}")
print(f"  realized FDR among detections         : {fdr:.3f}  (target {q})")
print(f"  sign accuracy on detected true edges  : {signacc:.3f}")
print(f"  effect-size bias (est - true zdiff)   : {bias:+.3f}")
