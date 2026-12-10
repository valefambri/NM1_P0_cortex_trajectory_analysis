# (a) Leiden resolution sensitivity on the stored Decipher latent space (all three checkpoints)
# (b) reload the excitatory refit models and ask whether a Synaptogenic cluster appears at higher resolution
import sys, os, glob, json, warnings
warnings.filterwarnings("ignore"); os.environ["MPLBACKEND"]="Agg"
import torch; torch.set_num_threads(6)
import numpy as np, pandas as pd, anndata as ad, scanpy as sc, yaml
from scipy import sparse
from sklearn.metrics import adjusted_rand_score
import decipher as dc
from decipher.tools.decipher import _make_train_val_split
from decipher.tools._decipher.decipher import Decipher
REPO="/home/gencore/gas361/3_DATA/VF/NM1_P0_cortex_trajectory_analysis"; D="/home/gencore/gas361/3_DATA/VF/drive_download/"
W="/home/gencore/gas361/3_DATA/VF/nm1_check/"; OUT=W+"extra/"
cfg=yaml.safe_load(open(REPO+"/config/manuscript.yaml"))
FILES={"excitatory":"decipher_exn_prog.h5","interneuron":"decipher_cin_prog.h5","astrocyte":"decipher_astro_cycling_glia.h5"}
pd.set_option("display.width",250)
def P(*a): print(*a,flush=True)
rows=[]
for lin,f in FILES.items():
    a=ad.read_h5ad(D+f); L=cfg["lineages"][lin]; labels={str(k):v for k,v in L["state_labels"].items()}
    ref=a.obs["decipher_clusters"].astype(str).copy(); refl=ref.map(labels)
    b=ad.AnnData(X=sparse.csr_matrix((a.n_obs,1)),obs=pd.DataFrame(index=a.obs_names)); b.obsm["decipher_z"]=np.asarray(a.obsm["decipher_z"])
    for res in [0.05,0.10,0.15,0.20,0.30,0.50]:
        dc.tl.cell_clusters(b,leiden_resolution=res); new=b.obs["decipher_clusters"].astype(str)
        ct=pd.crosstab(new,refl); big=int((new.value_counts()>=50).sum())
        rows.append({"lineage":lin,"source":"stored latent space","resolution":res,"configured":res==float(L["leiden_resolution"]),"n_clusters":int(new.nunique()),"n_clusters_ge50cells":big,"ARI_vs_stored":round(float(adjusted_rand_score(ref,new)),3)})
        P(rows[-1])
    if lin!="excitatory": continue
    C=sparse.csr_matrix(a.layers["counts"]).astype(np.float32); obs=a.obs[["batch","condition","ann_broad","total_counts"]].copy(); var=pd.DataFrame(index=a.var_names); del a
    for tag,seed,nomicro in [("excitatory_seed0",0,False),("excitatory_seed1",1,False),("excitatory_seed0_nomicro",0,True)]:
        x=ad.AnnData(X=C.copy(),obs=obs.copy(),var=var.copy())
        if nomicro: x=x[x.obs["ann_broad"].astype(str)!="Microglia"].copy()
        c=dc.tl.DecipherConfig(); c.seed=seed
        _make_train_val_split(x,c.val_frac,c.seed); c.initialize_from_adata(x[x.obs["decipher_split"]=="train",:])
        mp=glob.glob(W+f"refit/{tag}/_decipher_models/*/decipher_model.pt")[0]
        m=Decipher(config=c); m.load_state_dict(torch.load(mp,map_location="cpu")); m.eval()
        v,z=m.compute_v_z_numpy(np.asarray(x.X.todense())); x.obsm["decipher_z"]=z; x.obsm["decipher_v"]=v
        r=refl[x.obs_names]
        for res in [0.10,0.15,0.20,0.30,0.50]:
            dc.tl.cell_clusters(x,leiden_resolution=res); new=x.obs["decipher_clusters"].astype(str)
            ct=pd.crosstab(new,r)
            out={"lineage":lin,"source":tag,"resolution":res,"configured":res==0.10,"n_clusters":int(new.nunique()),"n_clusters_ge50cells":int((new.value_counts()>=50).sum()),"ARI_vs_stored":round(float(adjusted_rand_score(r,new)),3)}
            for s in ["Synaptogenic","Progenitor"]:
                if s in ct.columns:
                    k=ct[s].idxmax(); out[f"{s}_recall"]=round(float(ct.loc[k,s]/ct[s].sum()),3); out[f"{s}_precision"]=round(float(ct.loc[k,s]/ct.loc[k].sum()),3)
            rows.append(out); P(out)
            if res in (0.10,0.30): P(ct.to_string())
pd.DataFrame(rows).to_csv(OUT+"leiden_resolution_sweep.csv",index=False); P("SWEEP DONE")
