import sys, os, json, time, itertools, warnings
warnings.filterwarnings("ignore"); os.environ["MPLBACKEND"]="Agg"
REPO="/home/gencore/gas361/3_DATA/VF/NM1_P0_cortex_trajectory_analysis"; sys.path.insert(0,REPO+"/src")
import numpy as np, pandas as pd, anndata as ad, scanpy as sc, yaml
from scipy import sparse, stats
from verify_binning import rank_intervals
from nm1_trajectory.nmf import run_nmf, module_condition_difference, rank_module_genes_by_delta_auc
from nm1_trajectory.plotting import module_weight_difference_table, plot_state_composition, plot_observed_scores, save_figure
from nm1_trajectory.composition import state_fractions_by_sample
from nm1_trajectory.scoring import observed_pseudobulk_score
D="/home/gencore/gas361/3_DATA/VF/drive_download/"; OUT="/home/gencore/gas361/3_DATA/VF/nm1_check/robust/"; os.makedirs(OUT,exist_ok=True)
cfg=yaml.safe_load(open(REPO+"/config/manuscript.yaml")); WT,KO="WT","NM1 KO"
pd.set_option("display.width",250); pd.set_option("display.max_columns",60); pd.set_option("display.max_rows",300)
FIG={"excitatory":["Ptprd","Satb2","Cadm2","Macrod2","Nrg3","Ralyl","Dlg2","Frmd4b","Dab1","Dbi","Mef2c","Nrxn1"],
     "interneuron":["Dcc","Lsamp","Ccser1","Frmd4a","Foxp2","Mpped2","Ctnna2","Meis2","Robo1","Dlg2","Satb2","Kcnd2"],
     "astrocyte":["Nrg1","Ctnna2","Zbtb20","Cadm2","Csmd1","Nlgn1","Grik2","Nkain2","Robo2","Adgrb3","Mt1","Ftl1"]}
FILES={"excitatory":"decipher_exn_prog.h5","interneuron":"decipher_cin_prog.h5","astrocyte":"decipher_astro_cycling_glia.h5"}
def P(*a): print(*a,flush=True)
RES={}
def isko(ix): return pd.Index(ix).str.startswith("ko")
def pooled_log2cpm(C,groups,gi):
    out={}
    for g,pos in pd.Series(np.arange(len(groups))).groupby(np.asarray(groups)).indices.items():
        m=C[np.asarray(pos)]; out[g]=np.log2(np.asarray(m[:,gi].sum(axis=0)).ravel()/float(m.sum())*1e6+1)
    return pd.DataFrame(out)
def repo_plots(b,lin,L,genes,clusters,labels,tag):
    states=[str(s) for s in L["composition_states"]]
    lc=b[b.obs["decipher_clusters"].astype(str).isin(states)]
    comp,diff=state_fractions_by_sample(lc,states=states,state_labels=labels,sample_key="batch",condition_key="condition",wt_label=WT,ko_label=KO)
    comp.to_csv(OUT+f"{lin}_state_composition_by_mouse.csv",index=False)
    f=plot_state_composition(comp,diff,state_order=[labels[s] for s in states],condition_key="condition",wt_label=WT,ko_label=KO,title=f"{lin} state composition"); f.savefig(OUT+f"{lin}_state_composition.png",dpi=150,bbox_inches="tight")
    bb=b[b.obs["decipher_clusters"].astype(str).isin(clusters)].copy()
    ls=observed_pseudobulk_score(bb,genes=genes,sample_key="batch",condition_key="condition",counts_layer="counts",min_cells=50)
    ss=observed_pseudobulk_score(bb,genes=genes,sample_key="batch",condition_key="condition",counts_layer="counts",state_key="decipher_clusters",min_cells=50)
    ss["state"]=ss["decipher_clusters"].astype(str).map(labels)
    ls.to_csv(OUT+f"{lin}_{tag}_repo_score_by_mouse.csv",index=False); ss.to_csv(OUT+f"{lin}_{tag}_repo_score_by_mouse_state.csv",index=False)
    f=plot_observed_scores(ls,ss,condition_key="condition",state_order=[labels[s] for s in clusters],title=lin,wt_label=WT,ko_label=KO); f.savefig(OUT+f"{lin}_{tag}_observed_scores.png",dpi=150,bbox_inches="tight")
    return comp
def state_tests(C,batch,state,genes,var_names):
    gi=var_names.get_indexer(genes); rows=[]
    for s in sorted(set(state)):
        m=state==s; df=pooled_log2cpm(C[np.where(m)[0]],batch[m],gi); df.index=genes
        n=pd.Series(batch[m]).value_counts()
        ko=df.loc[:,isko(df.columns)]; wt=df.loc[:,~isko(df.columns)]
        d=ko.mean(axis=1)-wt.mean(axis=1); t=stats.ttest_ind(ko,wt,axis=1,equal_var=False)
        sep=(ko.max(axis=1)<wt.min(axis=1))|(ko.min(axis=1)>wt.max(axis=1))
        sc_=df.mean(axis=0); g=sc_[isko(sc_.index)].mean()-sc_[~isko(sc_.index)].mean()
        setsep=bool(sc_[isko(sc_.index)].max()<sc_[~isko(sc_.index)].min() or sc_[isko(sc_.index)].min()>sc_[~isko(sc_.index)].max())
        rows.append({"state":s,"min_cells_per_mouse":int(n.min()),"set_gap_log2cpm":round(float(g),3),"set_mice_separated":setsep,"genes_lower_in_KO":int((d<0).sum()),"genes_separated":int(sep.sum()),"genes_welch_p<0.05":int((t.pvalue<0.05).sum()),"n_genes":len(genes),"sign_test_p":float(stats.binomtest(int((d<0).sum()),len(genes),0.5).pvalue)})
    return pd.DataFrame(rows)

for lin in ["interneuron","excitatory"]:
    t0=time.time(); R={}; L=cfg["lineages"][lin]; T=L["trajectories"]["selected_path"]; sel=int(T["selected_module"]); K=int(T["n_components"])
    clusters=[str(c) for c in T["clusters"]]; labels={str(k):v for k,v in L["state_labels"].items()}; fig=FIG[lin]
    P("\n"+"="*90+"\n",lin)
    a=ad.read_h5ad(D+FILES[lin]); a.obs["decipher_clusters"]=a.obs["decipher_clusters"].astype(str)
    repo_plots(a,lin,L,fig,clusters,labels,"figure12")
    b=a[a.obs["decipher_clusters"].isin(clusters)].copy(); del a
    batch=b.obs["batch"].astype(str).values; state=b.obs["decipher_clusters"].map(labels).values; C=b.layers["counts"].tocsr()
    def fit(k=K,seed=42,init="nndsvd",hvg=2000):
        return run_nmf(b,n_components=k,min_fraction_nonzero=T["min_fraction_nonzero_after_imputation"],exclude_genes=T["exclude_genes"],random_state=seed,init=init,n_top_genes=hvg)[0]
    def proc(n,module=None,ck="condition",legacy=True,bins=25):
        md=module_condition_difference(n,condition_key=ck,wt_label=WT,ko_label=KO)
        mi=int(md["module"].iloc[0].split("_")[1]) if module is None else module
        rk=rank_module_genes_by_delta_auc(n,module_index=mi,time_key="decipher_time",condition_key=ck,wt_label=WT,ko_label=KO,legacy_binning=legacy,bins=bins)
        return mi,md,rk
    def Hof(n): return pd.DataFrame(np.asarray(n.varm["nmf_H"]),index=n.var_names)
    n0=fit(); H0=Hof(n0)[sel]; top50ref=set(H0.sort_values(ascending=False).index[:50])
    def summarize(n,name):
        H=Hof(n); common=H.index.intersection(H0.index)
        cs=[float(np.dot(H.loc[common,j],H0[common])/(np.linalg.norm(H.loc[common,j])*np.linalg.norm(H0[common])+1e-12)) for j in H.columns]
        j=int(np.argmax(cs)); mi,md,rk=proc(n); _,_,rkj=proc(n,module=j)
        mods=[c for c in n.obs if str(c).startswith("Module_")]; pm=n.obs.groupby("batch",observed=True)[mods].mean()[f"Module_{j}"]
        w=pm[~isko(pm.index)]; k_=pm[isko(pm.index)]
        return {"setting":name,"n_genes":n.n_vars,"match_module":j,"cosine":round(cs[j],3),"top50_overlap":len(set(H[j].sort_values(ascending=False).index[:50])&top50ref),
                "match_rank_by_divergence":list(md["module"]).index(f"Module_{j}")+1,"match_KO_minus_WT":round(float(md.set_index("module").loc[f"Module_{j}","KO_minus_WT"]),4),"match_mice_separated":bool(k_.max()<w.min() or w.max()<k_.min()),
                "match_top12_overlap_fig":len(set(rkj["gene"].head(12))&set(fig)),"most_divergent_module":mi,"most_divergent_is_match":mi==j,"procedure_top12_overlap_fig":len(set(rk["gene"].head(12))&set(fig))}
    # R1-R3
    rows=[summarize(n0,f"configured k={K}")]
    for k in range(4,13):
        if k==K: continue
        rows.append(summarize(fit(k=k),f"k={k}")); P(rows[-1])
    for s in [0,1,2,3]: rows.append(summarize(fit(seed=s),f"seed={s}")); P(rows[-1])
    rows.append(summarize(fit(init="nndsvda"),"init=nndsvda")); P(rows[-1])
    for h in [1000,3000]: rows.append(summarize(fit(hvg=h),f"hvg={h}")); P(rows[-1])
    st=pd.DataFrame(rows); st.to_csv(OUT+f"{lin}_nmf_stability.csv",index=False); P("\n[R1-3] NMF stability\n",st.to_string(index=False))
    # R4 leave-one-mouse-out
    rows=[]
    for m in sorted(set(batch)):
        ns=n0[n0.obs["batch"].astype(str)!=m].copy(); mi,md,rk=proc(ns); _,_,rks=proc(ns,module=sel)
        rows.append({"dropped":m,"most_divergent_module":mi,"selected_module_rank":list(md["module"]).index(f"Module_{sel}")+1,"selected_KO_minus_WT":round(float(md.set_index("module").loc[f"Module_{sel}","KO_minus_WT"]),4),"top12_overlap_fig(selected module)":len(set(rks["gene"].head(12))&set(fig)),"top12_overlap_fig(procedure)":len(set(rk["gene"].head(12))&set(fig))})
    loo=pd.DataFrame(rows); loo.to_csv(OUT+f"{lin}_leave_one_mouse_out.csv",index=False); P("\n[R4] leave-one-mouse-out\n",loo.to_string(index=False))
    # R5 binning
    t=n0.obs["decipher_time"].astype(float).values; cond=n0.obs["condition"].astype(str).values
    order=np.argsort(np.asarray(n0.varm["nmf_H"])[:,sel])[::-1][:50]; X50=n0.X[:,order]; X50=X50.toarray() if sparse.issparse(X50) else np.asarray(X50); g50=np.asarray(n0.var_names)[order]
    # Keep tied cells together, including those at the pseudotime boundaries.
    quantiles, edges = pd.qcut(t, 25, labels=False, retbins=True, duplicates="drop")
    rows = []
    for label, weights in [("equal weights", np.ones(len(edges) - 1)),
                           ("time-width weights", np.diff(edges))]:
        ranked, _ = rank_intervals(quantiles, weights, X50, cond)
        overlap = len(set(g50[ranked]) & set(fig))
        rows.append({"binning": f"tie-safe quantiles ({label})", "top12_overlap_fig": overlap})
    for legacy,bins in [(True,25),(False,25),(False,10),(False,50)]:
        _,_,rk=proc(n0,module=sel,legacy=legacy,bins=bins); rows.append({"binning":f"equal-width bins={bins} legacy={legacy}","top12_overlap_fig":len(set(rk['gene'].head(12))&set(fig))})
    bn=pd.DataFrame(rows); bn.to_csv(OUT+f"{lin}_binning.csv",index=False); P("\n[R5] binning\n",bn.to_string(index=False))
    # R6 direction of all top-50 in the manuscript's own metric
    _,_,rk=proc(n0,module=sel); wt_=module_weight_difference_table(n0,genes=rk["gene"].tolist(),module_index=sel,time_key="decipher_time",condition_key="condition",wt_label=WT,ko_label=KO,bins=25)
    wt_["deltaAUC_rank"]=np.arange(1,51); neg=wt_["median_KO_minus_WT"]<0
    gi=b.var_names.get_indexer(wt_["gene"]); obs=pooled_log2cpm(C,batch,gi); obs.index=wt_["gene"].values
    wt_["observed_KOminusWT_log2cpm"]=(obs.loc[:,isko(obs.columns)].mean(axis=1)-obs.loc[:,~isko(obs.columns)].mean(axis=1)).values
    wt_.to_csv(OUT+f"{lin}_top50_direction.csv",index=False)
    R["direction"]={"imputed_negative_top12":int(neg[:12].sum()),"imputed_negative_top30":int(neg[:30].sum()),"imputed_negative_top50":int(neg.sum()),
                    "observed_negative_top12":int((wt_["observed_KOminusWT_log2cpm"][:12]<0).sum()),"observed_negative_top30":int((wt_["observed_KOminusWT_log2cpm"][:30]<0).sum()),"observed_negative_top50":int((wt_["observed_KOminusWT_log2cpm"]<0).sum()),
                    "spearman_imputed_vs_observed":float(stats.spearmanr(wt_["median_KO_minus_WT"],wt_["observed_KOminusWT_log2cpm"]).correlation)}
    P("\n[R6] direction of top-50 genes\n",json.dumps(R["direction"],indent=1))
    # R7 selection null over mouse labellings
    hv=[g for g in n0.var_names]; gi=b.var_names.get_indexer(hv); ob=pooled_log2cpm(C,batch,gi); ob.index=hv
    mice=sorted(set(batch)); rows=[]
    for A_ in itertools.combinations(mice,3):
        if "ko2" not in A_ and A_!=("ko3","ko4","wt1"): pass
        n0.obs["perm"]=np.where(n0.obs["batch"].astype(str).isin(A_),KO,WT)
        for label,module in [("procedure (module re-chosen)",None),("manuscript module fixed",sel)]:
            mi,md,rk=proc(n0,module=module,ck="perm"); g12=rk["gene"].head(12).tolist()
            gap=ob.loc[g12,list(A_)].mean().mean()-ob.loc[g12,[m for m in mice if m not in A_]].mean().mean()
            rows.append({"groupA":",".join(A_),"mode":label,"module":mi,"abs_activity_diff":round(float(md.set_index("module").loc[f"Module_{mi}","absolute_difference"]),4),"observed_gap_top12":round(float(gap),3),"overlap_fig":len(set(g12)&set(fig))})
    nu=pd.DataFrame(rows); nu["abs_gap"]=nu["observed_gap_top12"].abs(); nu.to_csv(OUT+f"{lin}_selection_null.csv",index=False)
    for mode,gdf in nu.groupby("mode"):
        gdf=gdf.sort_values("abs_gap",ascending=False); true=gdf[gdf["groupA"]=="ko2,ko3,ko4"].iloc[0]
        P(f"\n[R7] {mode}: true split |gap|={true['abs_gap']:.3f}, abs activity diff={true['abs_activity_diff']}; rank of true split by |gap| among 10 distinct partitions: {int((gdf['abs_gap'].drop_duplicates().values>true['abs_gap']).sum()+1)}; by activity diff: {int((gdf['abs_activity_diff'].drop_duplicates().values>true['abs_activity_diff']).sum()+1)}")
        P(gdf.iloc[::2].to_string(index=False))
    # R8 per-state tests
    stt=state_tests(C,batch,state,[g for g in fig if g in b.var_names],b.var_names); stt.to_csv(OUT+f"{lin}_figure12_state_tests.csv",index=False); P("\n[R8] per-state, figure 12 genes\n",stt.to_string(index=False))
    top50genes=wt_["gene"].tolist(); stt50=state_tests(C,batch,state,top50genes,b.var_names); stt50.to_csv(OUT+f"{lin}_top50_state_tests.csv",index=False); P("per-state, module top-50 genes\n",stt50.to_string(index=False))
    RES[lin]=R; P("done",lin,"%.0fs"%(time.time()-t0))

# astrocytes: no trajectory or imputed layer in the checkpoint -> composition and observed counts only
lin="astrocyte"; L=cfg["lineages"][lin]; labels={str(k):v for k,v in L["state_labels"].items()}
a=ad.read_h5ad(D+FILES[lin]); a.obs["decipher_clusters"]=a.obs["decipher_clusters"].astype(str)
P("\n"+"="*90+"\n astrocyte (checkpoint clusters; figure 2k genes; branch progenitor->synaptogenic)")
genes=[g for g in FIG[lin] if g in a.var_names]; P("figure genes present:",len(genes),"of 12")
comp=repo_plots(a,lin,L,genes,["1","2"],labels,"figure12_synaptogenic")
P(comp.pivot(index="batch",columns="state",values="percentage").round(1).to_string())
for cl,name in [(["1","2"],"synaptogenic branch"),(["1","0"],"homeostatic branch")]:
    b=a[a.obs["decipher_clusters"].isin(cl)]; C=b.layers["counts"].tocsr(); batch=b.obs["batch"].astype(str).values; state=b.obs["decipher_clusters"].map(labels).values
    gi=b.var_names.get_indexer(genes); ob=pooled_log2cpm(C,batch,gi); ob.index=genes
    ob["KOminusWT"]=ob.loc[:,isko(ob.columns)].mean(axis=1)-ob.loc[:,~isko(ob.columns)].mean(axis=1); P(f"\n{name}: pooled log2CPM per mouse\n",ob.round(2).to_string())
    ob.to_csv(OUT+f"astrocyte_{name.split()[0]}_figure12_by_mouse.csv")
    P(state_tests(C,batch,state,genes,b.var_names).to_string(index=False))
json.dump(RES,open(OUT+"summary.json","w"),indent=1); P("ALL DONE")
