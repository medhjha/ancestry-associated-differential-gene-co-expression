import numpy as np
from scipy import stats

rng = np.random.default_rng(4646)
n_eur, n_afr = 539, 110

def fz(a,b):
    r=np.corrcoef(a,b)[0,1]; r=np.clip(r,-0.999999,0.999999); return np.arctanh(r)

def resid(v, Z):
    n=len(v); D=np.column_stack([np.ones(n),Z]) if Z is not None and Z.size else np.ones((n,1))
    beta,*_=np.linalg.lstsq(D,v,rcond=None); return v-D@beta

# Scenario 4: composition proxies
# target genes 0,1; stromal markers 2..5 (share latent A with target); immune markers 6..9
# ancestry differs in composition factor A distribution; NO true conditional ancestry corr difference (null)
def gen4(n, afac_mean, afac_sd, rho_target, extra_diff=0.0):
    A = rng.normal(afac_mean, afac_sd, n)     # stromal composition factor (differs by ancestry)
    Bf= rng.standard_normal(n)                # immune factor
    noise_corr = rho_target + extra_diff
    L=np.linalg.cholesky([[1,noise_corr],[noise_corr,1]])
    e=rng.standard_normal((n,2))@L.T
    g=np.zeros((n,12))
    g[:,0]=1.0*A + e[:,0]
    g[:,1]=1.0*A + e[:,1]
    for j in range(2,6): g[:,j]=0.9*A + rng.standard_normal(n)
    for j in range(6,10): g[:,j]=0.9*Bf + rng.standard_normal(n)
    g[:,10]=rng.standard_normal(n); g[:,11]=rng.standard_normal(n)
    return g

def proxyscore(g, cols):
    m=g[:,cols]; return (m-m.mean(0)).mean(1, keepdims=True)

def test4(adjust, rho=0.4, extra_e=0.0, extra_a=0.0, reps=3000):
    hit=0
    for _ in range(reps):
        ge=gen4(n_eur, 0.0, 1.0, rho, extra_e)
        ga=gen4(n_afr, 1.2, 1.6, rho, extra_a)   # AFR shifted + more variable composition
        def Z(g):
            if adjust=='none': return None
            if adjust=='true':  # true factor A proxied perfectly by its own construction is unknown; use markers 2-5 as near-true
                return proxyscore(g,[2,3,4,5])
            if adjust=='excl': return proxyscore(g,[2,3,4,5])          # markers only, target excluded
            if adjust=='incl': return proxyscore(g,[0,1,2,3,4,5])      # contaminated with target genes
        re0=resid(ge[:,0],Z(ge)); re1=resid(ge[:,1],Z(ge))
        ra0=resid(ga[:,0],Z(ga)); ra1=resid(ga[:,1],Z(ga))
        k = 0 if adjust=='none' else 1
        var=1.0/(n_eur-k-3)+1.0/(n_afr-k-3)
        zd=fz(re0,re1)-fz(ra0,ra1)
        p=2*stats.norm.sf(abs(zd/np.sqrt(var)))
        hit+= p<0.05
    return hit/reps

print(" Scenario 4: composition adjustment with proxy scores (true null unless noted) ")
print("  composition differs by ancestry; conditional correlation EQUAL (nominal type-I 0.05)")
for adj in ['none','excl','incl']:
    print(f"    adjust={adj:5s} type-I={test4(adj):.3f}")
print("  signal preservation: TRUE ancestry edge planted (AFR +0.25); report POWER")
# plant extra_a so AFR noise corr higher
for adj in ['none','excl','incl']:
    pw=test4(adj, rho=0.3, extra_e=0.0, extra_a=0.25)
    print(f"    adjust={adj:5s} power={pw:.3f}")

# Scenario 6: misspecification robustness
# null of equal correlation; vary distribution; compare parametric df-test vs plain-label permutation
def gen6(n, rho, kind):
    L=np.linalg.cholesky([[1,rho],[rho,1]])
    if kind=='normal':
        z=rng.standard_normal((n,2))@L.T
    elif kind=='t3':
        z=(rng.standard_t(3,(n,2))/np.sqrt(3))@L.T
    elif kind=='hetero':
        z=rng.standard_normal((n,2))@L.T
        s=np.exp(rng.standard_normal(n)*0.8)[:,None]   # per-sample scale
        z=z*s
    elif kind=='nonlin':
        base=rng.standard_normal((n,2))@L.T
        u=rng.standard_normal(n)[:,None]
        z=base + 0.6*np.sign(u)*(u**2)   # nonlinear shared covariate effect
    return z[:,0], z[:,1]

def test6(kind, reps=1500, B=299, rho=0.4):
    para=0; perm=0
    for _ in range(reps):
        xe,ye=gen6(n_eur,rho,kind); xa,ya=gen6(n_afr,rho,kind)
        var=1.0/(n_eur-3)+1.0/(n_afr-3)
        obs=fz(xe,ye)-fz(xa,ya)
        para+= 2*stats.norm.sf(abs(obs/np.sqrt(var)))<0.05
        xall=np.concatenate([xe,xa]); yall=np.concatenate([ye,ya])
        grp=np.concatenate([np.zeros(n_eur,int),np.ones(n_afr,int)])
        null=np.empty(B)
        for b in range(B):
            g=rng.permutation(grp); ee=g==0; aa=g==1
            null[b]=fz(xall[ee],yall[ee])-fz(xall[aa],yall[aa])
        perm+= ((1+np.sum(np.abs(null)>=abs(obs)))/(B+1))<0.05
    return para/reps, perm/reps

print("\n Scenario 6: misspecification (true null, nominal type-I 0.05) ")
for kind in ['normal','t3','hetero','nonlin']:
    pa,pe=test6(kind)
    print(f"    {kind:7s}  parametric df-test={pa:.3f}   plain-label permutation={pe:.3f}")
