import warnings, os; warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, anndata as ad, yaml, decipher as dc
from scipy import sparse
REPO="/home/gencore/gas361/3_DATA/VF/NM1_P0_cortex_trajectory_analysis"; D="/home/gencore/gas361/3_DATA/VF/drive_download/"
cfg=yaml.safe_load(open(REPO+"/config/manuscript.yaml")); pd.set_option("display.width",250)
for lin,f,ress in [("excitatory","decipher_exn_prog.h5",[0.10,0.12]),("interneuron","decipher_cin_prog.h5",[0.10]),("astrocyte","decipher_astro_cycling_glia.h5",[0.10,0.15])]:
    a=ad.read_h5ad(D+f); L=cfg["lineages"][lin]; labels={str(k):v for k,v in L["state_labels"].items()}
    refl=a.obs["decipher_clusters"].astype(str).map(labels)
    b=ad.AnnData(X=sparse.csr_matrix((a.n_obs,1)),obs=pd.DataFrame(index=a.obs_names)); b.obsm["decipher_z"]=np.asarray(a.obsm["decipher_z"])
    for r in ress:
        dc.tl.cell_clusters(b,leiden_resolution=r); print("##",lin,"stored latent space, resolution",r,flush=True); print(pd.crosstab(b.obs["decipher_clusters"].astype(str),refl).to_string(),flush=True)
print("CT DONE")
