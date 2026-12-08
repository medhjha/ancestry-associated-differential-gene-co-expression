import numpy as np
from scipy import stats

rng = np.random.default_rng(80808)
N_eur, N_afr = 220, 90
S = 4
Gtot = 80           # full gene universe
V = 30              # selected variable genes
alpha_edge = 0.01
zcut = stats.norm.isf(alpha_edge/2)
k_sub = S-1
B = 199
reps = 300

props_eur=np.array([0.45,0.25,0.15,0.15]); props_afr=np.array([0.20,0.20,0.35,0.25])

def rand_corr(G, strength=0.4):
    A=rng.standard_normal((G,3)); C=A@A.T; d=np.sqrt(np.diag(C)); C=C/np.outer(d,d)
    return (1-strength)*np.eye(G)+strength*C
cov_sub=[rand_corr(Gtot) for _ in range(S)]
chol_sub=[np.linalg.cholesky(c) for c in cov_sub]
mean_sub=rng.standard_normal((S,Gtot))*1.2

def gen(n, props):
    sub=rng.choice(S,n,p=props); M=np.empty((n,Gtot))
    for s in range(S):
        idx=np.where(sub==s)[0]; m=len(idx)
        if m: M[idx]=mean_sub[s]+rng.standard_normal((m,Gtot))@chol_sub[s].T
    return M, sub

def resid(M, sub):
    n=M.shape[0]; D=np.zeros((n,S)); D[np.arange(n),sub]=1.0
    beta,*_=np.linalg.lstsq(D,M,rcond=None); return M-D@beta

def count_edges(M, sub, genes):
    ee=sub>=0
    R=resid(M[:,genes], sub)
    Rc=R-R.mean(0); s=np.sqrt((Rc**2).sum(0)); s[s==0]=1; Rn=Rc/s
    C=Rn.T@Rn
    iu=np.triu_indices(len(genes),1)
    return C[iu]

def edge_count_stat(Me,se,Ma,sa,genes):
    ce=count_edges(Me,se,genes); ca=count_edges(Ma,sa,genes)
    ze=np.arctanh(np.clip(ce,-0.999999,0.999999)); za=np.arctanh(np.clip(ca,-0.999999,0.999999))
    var=1.0/(Me.shape[0]-k_sub-3)+1.0/(Ma.shape[0]-k_sub-3)
    return int(np.sum(np.abs((ze-za)/np.sqrt(var))>zcut))

def select_blind(Mall):          # ancestry-blind: pooled variance
    return np.argsort(Mall.var(0))[::-1][:V]
def select_aware(Me,Ma):         # ancestry-aware: top differential variance
    d=np.abs(Me.var(0)-Ma.var(0)); return np.argsort(d)[::-1][:V]

def run(mode):
    rej=0
    for _ in range(reps):
        Me,se=gen(N_eur,props_eur); Ma,sa=gen(N_afr,props_afr)
        Mall=np.vstack([Me,Ma]); sall=np.concatenate([se,sa])
        grp=np.concatenate([np.zeros(N_eur,int),np.ones(N_afr,int)])
        if mode in ('blind_fixed',):
            genes=select_blind(Mall)
        elif mode in ('aware_fixed','aware_redone'):
            genes=select_aware(Me,Ma)
        obs=edge_count_stat(Me,se,Ma,sa,genes)
        null=np.empty(B)
        for b in range(B):
            g=grp.copy()
            for s in range(S):
                idx=np.where(sall==s)[0]; g[idx]=rng.permutation(g[idx])
            ee=g==0; aa=g==1
            if mode=='aware_redone':
                gsel=select_aware(Mall[ee],Mall[aa])
            else:
                gsel=genes
            null[b]=edge_count_stat(Mall[ee],sall[ee],Mall[aa],sall[aa],gsel)
        p=(1+np.sum(null>=obs))/(B+1)
        rej+= p<0.05
    r=rej/reps; return r, np.sqrt(r*(1-r)/reps)

print(" Scenario 8: selection effects in the permutation (global null, nominal 0.05) ")
print(f"Gtot={Gtot} selected V={V} N={N_eur}/{N_afr} B={B} reps={reps}")
for mode,desc in [('blind_fixed','ancestry-BLIND selection, fixed across perms'),
                  ('aware_fixed','ancestry-AWARE selection, fixed (leakage)'),
                  ('aware_redone','ancestry-AWARE selection, redone inside each perm')]:
    r,se_=run(mode)
    print(f"    {desc:52s} rejection={r:.3f} (MCSE {se_:.3f})")
