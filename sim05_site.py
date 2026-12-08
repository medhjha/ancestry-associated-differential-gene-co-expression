import numpy as np
from scipy import stats

rng = np.random.default_rng(5050)

base_rho = 0.30        # true within-sample correlation, EQUAL across ancestry (null)
tau_site = 0.9         # site-level shared latent sd (loads +1 on both genes)
tau_plate = 0.7        # plate-level shared latent sd (nested in site; may be ancestry-confounded)
reps = 3000

def make_samples(site_alloc):
    # site_alloc: list of (n_eur, n_afr, n_plates) per site
    rows = []  # (ancestry, site, plate_global)
    pg = 0
    for t,(ne,na,npl) in enumerate(site_alloc):
        plates = list(range(pg, pg+npl)); pg += npl
        rows.append((t, plates, ne, na))
    return rows

def simulate(site_struct, plate_mode):
    # plate_mode: 'crossed' (plate independent of ancestry) or 'confounded' (separate plates per ancestry within site)
    anc=[]; site=[]; plate=[]
    pg_counter = [0]
    recs=[]
    pg=0
    for t,(ne,na,npl) in enumerate(site_struct):
        if plate_mode=='crossed':
            pls=list(range(pg,pg+npl)); pg+=npl
            for _ in range(ne): anc.append(0); site.append(t); plate.append(rng.choice(pls))
            for _ in range(na): anc.append(1); site.append(t); plate.append(rng.choice(pls))
        else: # confounded: EUR plates and AFR plates disjoint within site
            half=max(1,npl//2)
            pe=list(range(pg,pg+half)); pa=list(range(pg+half,pg+npl)) or pe; pg+=npl
            for _ in range(ne): anc.append(0); site.append(t); plate.append(rng.choice(pe))
            for _ in range(na): anc.append(1); site.append(t); plate.append(rng.choice(pa))
    anc=np.array(anc); site=np.array(site); plate=np.array(plate)
    nsite=site.max()+1; nplate=plate.max()+1
    Lsite = rng.standard_normal(nsite)*tau_site
    Lplate= rng.standard_normal(nplate)*tau_plate
    n=len(anc)
    L=np.linalg.cholesky(np.array([[1,base_rho],[base_rho,1]]))
    e=rng.standard_normal((n,2))@L.T
    shared = Lsite[site] + Lplate[plate]
    X = shared + e[:,0]; Y = shared + e[:,1]
    return anc, site, X, Y

def resid_on_sites(v, site, site_levels):
    n=len(v); D=np.zeros((n,len(site_levels)))
    for j,s in enumerate(site_levels): D[site==s, j]=1.0
    beta,*_=np.linalg.lstsq(D,v,rcond=None)
    return v-D@beta

def fz(a,b):
    r=np.corrcoef(a,b)[0,1]; r=np.clip(r,-0.999999,0.999999); return np.arctanh(r)

def test_siteadjust(anc, site, X, Y):
    ee=anc==0; aa=anc==1
    sl=np.unique(site)
    rXe=resid_on_sites(X[ee],site[ee],sl); rYe=resid_on_sites(Y[ee],site[ee],sl)
    rXa=resid_on_sites(X[aa],site[aa],sl); rYa=resid_on_sites(Y[aa],site[aa],sl)
    k=len(sl)-1
    zdiff=fz(rXe,rYe)-fz(rXa,rYa)
    var=1.0/(ee.sum()-k-3)+1.0/(aa.sum()-k-3)
    return 2*stats.norm.sf(abs(zdiff/np.sqrt(var)))

def test_sharedsite(anc, site, X, Y):
    # restrict to sites containing both ancestries
    shared=[s for s in np.unique(site) if ((anc[site==s]==0).any() and (anc[site==s]==1).any())]
    if len(shared)==0: return np.nan, 0
    keep=np.isin(site,shared)
    p=test_siteadjust(anc[keep],site[keep],X[keep],Y[keep])
    return p, keep.sum()

def run(site_struct, plate_mode, label):
    p_noadj=[]; p_site=[]; p_share=[]; nkeep=[]
    for _ in range(reps):
        anc,site,X,Y=simulate(site_struct, plate_mode)
        ee=anc==0; aa=anc==1
        p_noadj.append(2*stats.norm.sf(abs((fz(X[ee],Y[ee])-fz(X[aa],Y[aa]))/np.sqrt(1/(ee.sum()-3)+1/(aa.sum()-3)))))
        p_site.append(test_siteadjust(anc,site,X,Y))
        ps,nk=test_sharedsite(anc,site,X,Y); p_share.append(ps); nkeep.append(nk)
    def t1(p):
        p=np.array(p); p=p[~np.isnan(p)]; r=np.mean(p<0.05); return r, np.sqrt(r*(1-r)/len(p))
    rn,sn=t1(p_noadj); rs,ss=t1(p_site); rh,sh=t1(p_share)
    print(f"  {label}")
    print(f"      no adjustment        type-I={rn:.3f} (MCSE {sn:.3f})")
    print(f"      within-group site    type-I={rs:.3f} (MCSE {ss:.3f})")
    print(f"      shared-site+site adj type-I={rh:.3f} (MCSE {sh:.3f})  mean retained n={np.mean(nkeep):.0f}")

# site_struct entries: (n_eur, n_afr, n_plates_in_site)
full    = [(54,11,4)]*10                                 # every site has both ancestries
partial = [(108,0,4)]*5 + [(0,22,4)]*5                   # EUR-only and AFR-only sites, no overlap
mixed   = [(80,0,4)]*4 + [(43,22,4)]*5                   # some EUR-only, some shared
severe  = [(100,2,4)]*5 + [(8,20,4)]*2                   # ancestry nearly determines site

print(f"base_rho={base_rho} tau_site={tau_site} tau_plate={tau_plate} reps={reps}  nominal type-I=0.05\n")
print(" Scenario 5: site/plate confounding (true null: no ancestry correlation difference) \n")
print("Plate CROSSED with ancestry (plate independent of ancestry within site):")
run(full,'crossed',"full overlap")
run(mixed,'crossed',"partial overlap")
print("\nPlate CONFOUNDED with ancestry (EUR and AFR on different plates within each site):")
run(full,'confounded',"full site overlap, plate confounded")
run(mixed,'confounded',"partial overlap, plate confounded")
print("\nSevere site confounding (ancestry nearly determines site):")
run(severe,'confounded',"severe")
run(partial,'crossed',"no site overlap at all")
