import warnings; warnings.filterwarnings("ignore")
import pandas as pd, anndata as ad, yaml, scanpy as sc, leidenalg, igraph
REPO="/home/gencore/gas361/3_DATA/VF/NM1_P0_cortex_trajectory_analysis"; D="/home/gencore/gas361/3_DATA/VF/drive_download/"
cfg=yaml.safe_load(open(REPO+"/config/manuscript.yaml")); pd.set_option("display.width",250)
print("scanpy",sc.__version__,"leidenalg",leidenalg.version,"igraph",igraph.__version__)
for lin,f in [("interneuron","decipher_cin_prog.h5"),("excitatory","decipher_exn_prog.h5")]:
    a=ad.read_h5ad(D+f); L=cfg["lineages"][lin]; labels={str(k):v for k,v in L["state_labels"].items()}
    refl=a.obs["decipher_clusters"].astype(str).map(labels)
    for seed in [1,2,3,4]:
        sc.tl.leiden(a,resolution=0.10,random_state=seed,neighbors_key="decipher_z_neighbors",key_added="tmp")
        ct=pd.crosstab(a.obs["tmp"].astype(str),refl); print("##",lin,"stored graph, resolution 0.10, Leiden seed",seed); print(ct.to_string(),flush=True)
        if lin=="interneuron":
            comp=pd.crosstab(a.obs["batch"],a.obs["tmp"].astype(str)); print("cells per mouse x cluster"); print(comp.to_string(),flush=True)
print("G2 DONE")
