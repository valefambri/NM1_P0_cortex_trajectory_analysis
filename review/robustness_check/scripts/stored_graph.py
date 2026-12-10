import warnings, inspect; warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, anndata as ad, yaml, decipher as dc, scanpy as sc
from sklearn.metrics import adjusted_rand_score as ari
REPO="/home/gencore/gas361/3_DATA/VF/NM1_P0_cortex_trajectory_analysis"; D="/home/gencore/gas361/3_DATA/VF/drive_download/"
cfg=yaml.safe_load(open(REPO+"/config/manuscript.yaml")); pd.set_option("display.width",250)
print(inspect.getsource(dc.tl.cell_clusters))
rows=[]
for lin,f in [("excitatory","decipher_exn_prog.h5"),("interneuron","decipher_cin_prog.h5"),("astrocyte","decipher_astro_cycling_glia.h5")]:
    a=ad.read_h5ad(D+f); L=cfg["lineages"][lin]; labels={str(k):v for k,v in L["state_labels"].items()}
    print("##",lin,"obsp",list(a.obsp.keys()),"neighbors params",dict(a.uns["decipher_z_neighbors"].get("params",{})),"clusters params",dict(a.uns.get("decipher_z_clusters",{}).get("params",{})) if isinstance(a.uns.get("decipher_z_clusters",{}),dict) else a.uns.get("decipher_z_clusters"))
    stored=a.obs["decipher_clusters"].astype(str).copy(); refl=stored.map(labels)
    for r in [0.05,0.08,0.10,0.12,0.15,0.20,0.30]:
        for seed in [0,1,2]:
            sc.tl.leiden(a,resolution=r,random_state=seed,neighbors_key="decipher_z_neighbors",key_added="tmp")
            new=a.obs["tmp"].astype(str); row=dict(lineage=lin,resolution=r,seed=seed,n_clusters=new.nunique(),ARI_vs_stored=round(ari(stored,new),3),exact_partition=bool((pd.crosstab(new,stored)>0).sum(1).max()==1 and new.nunique()==stored.nunique()))
            rows.append(row); print(row,flush=True)
            if seed==0 and r in (0.10,0.15): print(pd.crosstab(new,refl).to_string(),flush=True)
pd.DataFrame(rows).to_csv("extra/leiden_on_stored_graph.csv",index=False); print("GRAPH DONE")
