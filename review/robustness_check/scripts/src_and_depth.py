import warnings, inspect, re; warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, anndata as ad, yaml, decipher as dc, importlib.metadata as md
from scipy.stats import spearmanr
print("scdecipher", md.version("scdecipher"))
import decipher.tools._decipher.decipher as M
src=inspect.getsource(M)
for i,l in enumerate(src.split("\n"),1):
    if re.search(r"library|log1p|softmax|context|sum\(|NegativeBinomial|Poisson|total_count|def (model|guide|forward|impute)", l): print(i, l[:150])
print("== decipher_train signature"); print(inspect.signature(dc.tl.decipher_train))
import decipher.tools._decipher.data as Dm
dsrc=inspect.getsource(Dm)
for i,l in enumerate(dsrc.split("\n"),1):
    if re.search(r"context|def ", l): print("data.py", i, l[:150])
tsrc=inspect.getsource(dc.tl.decipher_train)
print("context in decipher_train source:", "context" in tsrc)
REPO="/home/gencore/gas361/3_DATA/VF/NM1_P0_cortex_trajectory_analysis"; D="/home/gencore/gas361/3_DATA/VF/drive_download/"
cfg=yaml.safe_load(open(REPO+"/config/manuscript.yaml")); pd.set_option("display.width",250); rows=[]
for lin,f in [("interneuron","decipher_cin_prog.h5"),("excitatory","decipher_exn_prog.h5")]:
    a=ad.read_h5ad(D+f,backed="r"); o=a.obs.copy(); L=cfg["lineages"][lin]; labels={str(k):v for k,v in L["state_labels"].items()}
    o["state"]=o["decipher_clusters"].astype(str).map(labels); o=o[o["decipher_time"].notna()&(o["state"]!="Microglia")]
    o["ld"]=np.log(o["total_counts"].astype(float))
    def r(d): return round(spearmanr(d["ld"],d["decipher_time"]).correlation,3) if len(d)>=50 else np.nan
    rows.append(dict(lineage=lin,level="all cells",group="all",n=len(o),rho=r(o)))
    for b,d in o.groupby("batch",observed=True): rows.append(dict(lineage=lin,level="within mouse",group=str(b),n=len(d),rho=r(d)))
    for s_,d in o.groupby("state",observed=True): rows.append(dict(lineage=lin,level="within state",group=str(s_),n=len(d),rho=r(d)))
    for (s_,b),d in o.groupby(["state","batch"],observed=True): rows.append(dict(lineage=lin,level="within state and mouse",group=f"{s_}|{b}",n=len(d),rho=r(d)))
    print("median counts per cell by state:", o.groupby("state",observed=True)["total_counts"].median().round(0).to_dict())
R=pd.DataFrame(rows); R.to_csv("extra/depth_pseudotime_within_groups.csv",index=False)
print(R[R.level!="within state and mouse"].to_string(index=False))
w=R[R.level=="within state and mouse"].copy(); w["state"]=w.group.str.split("|").str[0]
print(w.groupby(["lineage","state"]).rho.agg(["min","median","max","count"]).round(3).to_string())
