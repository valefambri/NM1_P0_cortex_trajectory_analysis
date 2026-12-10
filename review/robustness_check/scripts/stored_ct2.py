import warnings; warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, anndata as ad, yaml, decipher as dc, scanpy as sc
from scipy import sparse
REPO="/home/gencore/gas361/3_DATA/VF/NM1_P0_cortex_trajectory_analysis"; D="/home/gencore/gas361/3_DATA/VF/drive_download/"
cfg=yaml.safe_load(open(REPO+"/config/manuscript.yaml")); pd.set_option("display.width",250)
print("scanpy",sc.__version__)
for lin,f,ress in [("excitatory","decipher_exn_prog.h5",[0.15,0.20,0.30]),("interneuron","decipher_cin_prog.h5",[]),("astrocyte","decipher_astro_cycling_glia.h5",[])]:
    a=ad.read_h5ad(D+f); L=cfg["lineages"][lin]; labels={str(k):v for k,v in L["state_labels"].items()}
    print("##",lin,"config resolution",L.get("leiden_resolution"),"state_labels",labels)
    print("stored cluster sizes:",a.obs["decipher_clusters"].astype(str).value_counts().to_dict())
    print("uns keys:",[k for k in a.uns.keys()][:20])
    refl=a.obs["decipher_clusters"].astype(str).map(labels)
    b=ad.AnnData(X=sparse.csr_matrix((a.n_obs,1)),obs=pd.DataFrame(index=a.obs_names)); b.obsm["decipher_z"]=np.asarray(a.obsm["decipher_z"])
    for r in ress:
        dc.tl.cell_clusters(b,leiden_resolution=r); ct=pd.crosstab(b.obs["decipher_clusters"].astype(str),refl)
        print("## stored latent, resolution",r); print(ct.to_string(),flush=True)
        if "Synaptogenic" in ct:
            i=ct["Synaptogenic"].idxmax(); print("Synaptogenic best cluster",i,"recall",round(ct.loc[i,"Synaptogenic"]/ct["Synaptogenic"].sum(),3),"precision",round(ct.loc[i,"Synaptogenic"]/ct.loc[i].sum(),3))
print("CT2 DONE")
