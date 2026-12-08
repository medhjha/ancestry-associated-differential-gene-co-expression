import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"axes.spines.top":False,"axes.spines.right":False})
INVALID="#c0603a"; VALID="#2e6b8f"; NEUTRAL="#8a8f98"

fig = plt.figure(figsize=(11,5.2))
gs = fig.add_gridspec(1,2,width_ratios=[2.15,1.0],wspace=0.28)

# Panel A: type-I error, failing approach vs valid approach
axA = fig.add_subplot(gs[0,0])
rows = [
 ("Fisher-z df", "uncorrected", 0.058, "corrected", 0.050),
 ("Subtype mixing", "residualize only", 0.253, "matched permutation", 0.038),
 ("Composition", "no adjustment", 0.877, "proxy-adjusted", 0.054),
 ("Site (plate confounded)", "no adjustment", 0.178, "site regression", 0.117),
 ("Heavy tails", "parametric", 0.195, "permutation", 0.047),
 ("Heteroscedastic", "parametric", 0.422, "permutation", 0.048),
]
y = np.arange(len(rows))[::-1]
h=0.36
for i,(lab,fname,fval,vname,vval) in enumerate(rows):
    yy=y[i]
    axA.barh(yy+h/2, fval, height=h, color=INVALID)
    axA.barh(yy-h/2, vval, height=h, color=VALID)
    axA.text(fval+0.008, yy+h/2, f"{fname} {fval:.2f}", va="center", ha="left", fontsize=8, color=INVALID)
    axA.text(vval+0.008, yy-h/2, f"{vname} {vval:.2f}", va="center", ha="left", fontsize=8, color=VALID)
axA.axvline(0.05, color="#333", lw=1, ls="--")
axA.text(0.058, 0.15, "nominal 0.05", fontsize=8, color="#333", ha="left")
axA.set_yticks(y); axA.set_yticklabels([r[0] for r in rows], fontsize=9)
axA.set_xlim(0,1.0); axA.set_xlabel("Type I error under the null")
axA.set_title("A  Where the simple test fails, and what controls it", fontsize=10, loc="left")

# Panel B: recovery metrics (scenario 7) and edge-count calibration (scenario 9)
axB = fig.add_subplot(gs[0,1])
bars = [("Edge-count test\n(null)",0.050,VALID),
        ("FDR on planted\nedges",0.048,VALID),
        ("Sign accuracy\n(detected)",1.000,NEUTRAL),
        ("Power\n(dense alt.)",0.548,NEUTRAL)]
x=np.arange(len(bars))
axB.bar(x,[b[1] for b in bars],color=[b[2] for b in bars],width=0.62)
for xi,(lab,val,c) in zip(x,bars):
    axB.text(xi,val+0.02,f"{val:.2f}",ha="center",fontsize=8)
axB.axhline(0.05,color="#333",lw=1,ls="--")
axB.set_xticks(x); axB.set_xticklabels([b[0] for b in bars],fontsize=7.5,rotation=30,ha="right")
axB.set_ylim(0,1.12); axB.set_ylabel("Rate")
axB.set_title("B  Recovery and calibration", fontsize=10, loc="left")

fig.suptitle("Simulation validation of the ancestry-differential co-expression procedure",
             fontsize=12, x=0.01, ha="left", y=0.99)
fig.text(0.01,0.01,"Monte Carlo SE <= 0.015 throughout. Scenarios use the real 539/110 sample sizes where applicable.",
         fontsize=7.5, color="#555", ha="left")
fig.savefig("/mnt/user-data/outputs/simulation_summary.png", dpi=200, bbox_inches="tight")
print("saved simulation_summary.png")
