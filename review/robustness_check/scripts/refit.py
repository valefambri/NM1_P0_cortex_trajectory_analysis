import sys, os, json, time, argparse, warnings
warnings.filterwarnings("ignore"); os.environ["MPLBACKEND"]="Agg"
ap=argparse.ArgumentParser(); ap.add_argument("--lineage"); ap.add_argument("--seed",type=int); ap.add_argument("--nomicro",action="store_true"); ap.add_argument("--threads",type=int,default=4)
A=ap.parse_args()
import torch; torch.set_num_threads(A.threads)
REPO="/home/gencore/gas361/3_DATA/VF/NM1_P0_cortex_trajectory_analysis"; sys.path.insert(0,REPO+"/src")
import numpy as np, pandas as pd, anndata as ad, scanpy as sc, yaml
from scipy import sparse, stats
from sklearn.metrics import adjusted_rand_score
import decipher as dc
from nm1_trajectory.nmf import run_nmf, module_condition_difference, rank_module_genes_by_delta_auc
D="/home/gencore/gas361/3_DATA/VF/drive_download/"
FILES={"excitatory":"decipher_exn_prog.h5","interneuron":"decipher_cin_prog.h5","astrocyte":"decipher_astro_cycling_glia.h5"}
FIG={("excitatory","selected_path"):["Ptprd","Satb2","Cadm2","Macrod2","Nrg3","Ralyl","Dlg2","Frmd4b","Dab1","Dbi","Mef2c","Nrxn1"],
     ("interneuron","selected_path"):["Dcc","Lsamp","Ccser1","Frmd4a","Foxp2","Mpped2","Ctnna2","Meis2","Robo1","Dlg2","Satb2","Kcnd2"],
     ("astrocyte","synaptogenic"):["Nrg1","Ctnna2","Zbtb20","Cadm2","Csmd1","Nlgn1","Grik2","Nkain2","Robo2","Adgrb3","Mt1","Ftl1"]}
tag=f"{A.lineage}_seed{A.seed}"+("_nomicro" if A.nomicro else "")
OUT=f"/home/gencore/gas361/3_DATA/VF/nm1_check/refit/{tag}/"; os.makedirs(OUT,exist_ok=True); os.chdir(OUT)
def P(*a): print(*a,flush=True)
cfg=yaml.safe_load(open(REPO+"/config/manuscript.yaml")); L=cfg["lineages"][A.lineage]
labels={str(k):v for k,v in L["state_labels"].items()}
a=ad.read_h5ad(D+FILES[A.lineage])
ref=a.obs["decipher_clusters"].astype(str).copy(); reft=a.obs["decipher_time"].astype(float).copy() if "decipher_time" in a.obs else None
a=ad.AnnData(X=sparse.csr_matrix(a.layers["counts"]).astype(np.float32),obs=a.obs[["batch","condition","ann_broad","total_counts"]].copy(),var=pd.DataFrame(index=a.var_names),layers={"counts":sparse.csr_matrix(a.layers["counts"])})
if A.nomicro: a=a[a.obs["ann_broad"].astype(str)!="Microglia"].copy()
P(tag,a.shape)
c=dc.tl.DecipherConfig(); c.seed=A.seed
t0=time.time()
dc.tl.decipher_train(a,c,plot_every_k_epochs=-2,plot_kwargs={"color":"batch","palette":None},device="cpu")
P("trained in %.0f s"%(time.time()-t0))
dc.tl.cell_clusters(a,leiden_resolution=float(L["leiden_resolution"]))
new=a.obs["decipher_clusters"].astype(str); r=ref[a.obs_names]
res={"tag":tag,"n_cells":int(a.n_obs),"train_seconds":time.time()-t0,"n_new_clusters":int(new.nunique()),"n_ref_clusters":int(r.nunique()),"ARI_vs_checkpoint":float(adjusted_rand_score(r,new))}
ct=pd.crosstab(new,r.map(lambda x:labels.get(x,x))); P("new clusters (rows) vs checkpoint states\n",ct.to_string())
mp=pd.crosstab(new,r).idxmax(axis=1); mapped=new.map(mp)
res["agreement_after_mapping"]=float((mapped.values==r.values).mean())
res["states_recovered"]=sorted(labels.get(x,x) for x in mapped.unique()); res["states_missing"]=sorted(labels.get(x,x) for x in set(r.unique())-set(mapped.unique()))
a.obs["refit_raw"]=new.values; a.obs["decipher_clusters"]=pd.Categorical(mapped.values)
P("ARI %.3f; agreement after mapping %.3f; missing states %s"%(res["ARI_vs_checkpoint"],res["agreement_after_mapping"],res["states_missing"]))
comp=pd.crosstab(a.obs["batch"],a.obs["decipher_clusters"].astype(str).map(labels),normalize="index").mul(100).round(1); P("state % by mouse under refit\n",comp.to_string()); comp.to_csv("state_pct_by_mouse.csv")
lt=np.log(a.obs["total_counts"].astype(float).values)
res["traj"]={}
for bname,T in L["trajectories"].items():
    cl=[str(x) for x in T["clusters"]]; R={}
    if not set(cl)<=set(mapped.unique()): R["skipped"]="state missing after refit"; res["traj"][bname]=R; P(bname,"skipped"); continue
    b=a[a.obs["decipher_clusters"].astype(str).isin(cl)].copy()
    dc.tl.trajectories(b,dc.tl.TConfig(T["trajectory_name"],cluster_ids_list=cl)); dc.tl.decipher_time(b)
    t=b.obs["decipher_time"].astype(float)
    R["frac_at_max_time"]=float((t==t.max()).mean()); R["spearman_depth_time"]=float(stats.spearmanr(np.log(b.obs["total_counts"].astype(float)),t).correlation)
    if reft is not None:
        rt=reft[b.obs_names]; ok=rt.notna().values&t.notna().values
        R["spearman_time_vs_checkpoint"]=float(stats.spearmanr(rt[ok],t[ok]).correlation); R["n_time_compared"]=int(ok.sum())
    dc.tl.decipher_gene_imputation(b)
    n,model=run_nmf(b,n_components=int(T["n_components"]),min_fraction_nonzero=T["min_fraction_nonzero_after_imputation"],exclude_genes=T["exclude_genes"],random_state=42)
    md=module_condition_difference(n,condition_key="condition",wt_label="WT",ko_label="NM1 KO")
    mods=[x for x in n.obs if str(x).startswith("Module_")]; pm=n.obs.groupby("batch",observed=True)[mods].mean()
    H=pd.DataFrame(np.asarray(n.varm["nmf_H"]),index=n.var_names,columns=mods)
    fig=FIG.get((A.lineage,bname))
    def chain(mi):
        rk=rank_module_genes_by_delta_auc(n,module_index=mi,time_key="decipher_time",condition_key="condition",wt_label="WT",ko_label="NM1 KO")
        m=f"Module_{mi}"; w=pm.loc[pm.index.str.startswith("wt"),m]; k=pm.loc[pm.index.str.startswith("ko"),m]
        return {"module":mi,"KO_minus_WT":float(md.set_index("module").loc[m,"KO_minus_WT"]),"rank_by_abs_diff":int(list(md["module"]).index(m)+1),"mice_separated":bool(k.max()<w.min() or w.max()<k.min()),
                "top12":rk["gene"].head(12).tolist(),"top12_overlap_figure":(len(set(rk["gene"].head(12))&set(fig)) if fig else None),"top50_overlap_figure":(len(set(rk["gene"])&set(fig)) if fig else None)}
    top=int(md["module"].iloc[0].split("_")[1]); R["most_divergent_module"]=chain(top)
    if fig:
        best=int(np.argmax([len(set(H[m].sort_values(ascending=False).index[:50])&set(fig)) for m in mods])); R["module_best_matching_figure"]=chain(best)
    R["module_table"]=md.round(4).to_dict("records")
    res["traj"][bname]=R; P(bname,json.dumps({k:v for k,v in R.items() if k!="module_table"},indent=1))
    b.obs[["batch","condition","decipher_clusters","decipher_time"]].assign(v0=b.obsm["decipher_v"][:,0],v1=b.obsm["decipher_v"][:,1]).to_csv(f"cells_{bname}.csv.gz")
json.dump(res,open("summary.json","w"),indent=1); P("DONE",tag)
