import sys, os, itertools, time, warnings
warnings.filterwarnings("ignore")
REPO="/home/gencore/gas361/3_DATA/VF/NM1_P0_cortex_trajectory_analysis"
sys.path.insert(0, REPO+"/src")
import numpy as np, pandas as pd, anndata as ad, scanpy as sc, yaml
from scipy import sparse, stats
from nm1_trajectory.nmf import prepare_nmf, run_nmf, module_condition_difference, rank_module_genes_by_delta_auc, module_loadings
D="/home/gencore/gas361/3_DATA/VF/drive_download/"
OUT="/home/gencore/gas361/3_DATA/VF/nm1_check/"
cfg=yaml.safe_load(open(REPO+"/config/manuscript.yaml"))
pd.set_option("display.width",250); pd.set_option("display.max_columns",60); pd.set_option("display.max_rows",200)
FIG={"excitatory":["Ptprd","Satb2","Cadm2","Macrod2","Nrg3","Ralyl","Dlg2","Frmd4b","Dab1","Dbi","Mef2c","Nrxn1"],
     "interneuron":["Dcc","Lsamp","Ccser1","Frmd4a","Foxp2","Mpped2","Ctnna2","Meis2","Robo1","Dlg2","Satb2","Kcnd2"]}
FILES={"excitatory":"decipher_exn_prog.h5","interneuron":"decipher_cin_prog.h5"}
WT,KO="WT","NM1 KO"
def P(*a): print(*a, flush=True)

def log2cpm(counts, obs, keys, genes_idx):
    rows=[]
    for g,pos in obs.groupby(keys,observed=True).indices.items():
        g=g if isinstance(g,tuple) else (g,)
        m=counts[np.asarray(pos)]
        tot=float(m.sum()); gc=np.asarray(m[:,genes_idx].sum(axis=0)).ravel()
        rows.append(tuple(g)+(len(pos),tot)+tuple(np.log2(gc/tot*1e6+1)))
    return rows

for lin in ["interneuron","excitatory"]:
    t0=time.time()
    L=cfg["lineages"][lin]; T=L["trajectories"]["selected_path"]
    clusters=[str(c) for c in T["clusters"]]; labels={str(k):v for k,v in L["state_labels"].items()}
    P("\n"+"="*100+"\n",lin,FILES[lin])
    a=ad.read_h5ad(D+FILES[lin])
    a.obs["decipher_clusters"]=a.obs["decipher_clusters"].astype(str)
    b=a[a.obs["decipher_clusters"].isin(clusters)].copy(); del a
    o=b.obs; cond=o["condition"].astype(str).values; batch=o["batch"].astype(str).values
    t=o["decipher_time"].astype(float).values
    P("cells in trajectory",b.shape,"NaN time",np.isnan(t).sum())
    # ---- A pseudotime saturation
    tmin,tmax=np.nanmin(t),np.nanmax(t)
    P("\n[A] pseudotime range",tmin,tmax)
    P("fraction of cells at exact max: %.3f (n=%d); at exact min: %.3f (n=%d)"%((t==tmax).mean(),(t==tmax).sum(),(t==tmin).mean(),(t==tmin).sum()))
    P("within 1%% of max: %.3f ; within 1%% of min: %.3f"%((t>=tmax-0.01*(tmax-tmin)).mean(),(t<=tmin+0.01*(tmax-tmin)).mean()))
    sat=pd.DataFrame({"batch":batch,"at_max":t==tmax,"at_min":t==tmin,"state":o["decipher_clusters"].map(labels).values})
    P(sat.groupby("batch")[["at_max","at_min"]].mean().round(3))
    P(sat.groupby("state")[["at_max","at_min"]].mean().round(3))
    edges=np.linspace(tmin,tmax,26); bid=np.digitize(t,edges)-1
    P("cells per 25 bins (bin 25 = dropped by legacy binning):")
    P(pd.crosstab(bid,cond).T.to_string())
    # ---- B depth
    P("\n[B] depth")
    lt=np.log(o["total_counts"].astype(float).values)
    P("spearman log(total_counts) vs decipher_time: %.3f"%stats.spearmanr(lt,t).correlation)
    for i in range(2): P("  vs decipher_v%d: %.3f"%(i,stats.spearmanr(lt,b.obsm["decipher_v"][:,i]).correlation))
    P("  vs decipher_z dims:",np.round([stats.spearmanr(lt,b.obsm["decipher_z"][:,i]).correlation for i in range(b.obsm["decipher_z"].shape[1])],2))
    dd=pd.DataFrame({"batch":batch,"state":o["decipher_clusters"].map(labels).values,"tc":o["total_counts"].values,"t":t})
    P("median total counts by batch x state\n",dd.pivot_table(index="batch",columns="state",values="tc",aggfunc="median").round(0))
    P("median pseudotime by batch\n",dd.groupby("batch")["t"].agg(["median","mean"]).round(3).T)
    comp=pd.crosstab(dd["batch"],dd["state"],normalize="index").mul(100).round(1); P("state % by batch\n",comp)
    # ---- C NMF as configured
    P("\n[C] NMF as configured: k=%d selected module %d"%(T["n_components"],T["selected_module"]))
    prep_nofilter=prepare_nmf(b,exclude_genes=T["exclude_genes"],min_fraction_nonzero=None,n_top_genes=2000)
    X=prep_nofilter.X; X=X.toarray() if sparse.issparse(X) else np.asarray(X)
    frac=(X>0).mean(axis=0)
    P("HVG after selection:",prep_nofilter.n_vars,"| genes with imputed>0 in <25%% cells: %d | min fraction>0: %.4f"%((frac<0.25).sum(),frac.min()))
    del X,prep_nofilter
    def fit(k):
        return run_nmf(b,n_components=k,min_fraction_nonzero=T["min_fraction_nonzero_after_imputation"],exclude_genes=T["exclude_genes"],random_state=42)
    n,model=fit(T["n_components"])
    P("NMF shape",n.shape,"iters",model.n_iter_,"(max_iter 500 -> converged=%s)"%(model.n_iter_<500))
    md=module_condition_difference(n,condition_key="condition",wt_label=WT,ko_label=KO)
    mods=[c for c in n.obs if str(c).startswith("Module_")]
    pm=n.obs.groupby("batch",observed=True)[mods].mean()
    grp=pd.Series({bb:("KO" if bb.startswith("ko") else "WT") for bb in pm.index})
    eff=[]
    for m in mods:
        w=pm.loc[grp=="WT",m]; k_=pm.loc[grp=="KO",m]
        sp=np.sqrt((w.var(ddof=1)+k_.var(ddof=1))/2)
        eff.append((m,n.obs[m].std(),(k_.mean()-w.mean())/n.obs[m].std(),(k_.mean()-w.mean())/sp, min(k_.min(),w.min())==0, (k_.max()<w.min()) or (w.max()<k_.min())))
    eff=pd.DataFrame(eff,columns=["module","cell_sd","diff_over_cell_sd","mouse_level_d","_","complete_separation"]).drop(columns="_")
    P("module ranking (repo method: abs diff of cell means)\n",md.merge(eff,on="module").round(4).to_string())
    P("per-mouse mean module activity\n",pm.round(4).T.to_string())
    md.merge(eff,on="module").to_csv(OUT+f"{lin}_module_ranking.csv",index=False); pm.to_csv(OUT+f"{lin}_module_by_mouse.csv")
    sel=T["selected_module"]
    # ---- D delta-AUC
    P("\n[D] delta-AUC ranking of selected module")
    rk={}
    for legacy in (True,False):
        r=rank_module_genes_by_delta_auc(n,module_index=sel,time_key="decipher_time",condition_key="condition",wt_label=WT,ko_label=KO,legacy_binning=legacy)
        rk[legacy]=r; r.to_csv(OUT+f"{lin}_top50_deltaAUC_legacy{legacy}.csv",index=False)
    top12=rk[True]["gene"].head(12).tolist(); top12c=rk[False]["gene"].head(12).tolist()
    P("top12 legacy :",top12); P("top12 clipped:",top12c); P("figure genes :",FIG[lin])
    P("overlap legacy vs figure: %d/12 ; clipped vs figure: %d/12 ; legacy vs clipped top30: %d/30"%(len(set(top12)&set(FIG[lin])),len(set(top12c)&set(FIG[lin])),len(set(rk[True]['gene'].head(30))&set(rk[False]['gene'].head(30)))))
    top50=rk[True]["gene"].tolist()
    P("figure genes in module top50: %d/12; missing: %s"%(len(set(FIG[lin])&set(top50)),sorted(set(FIG[lin])-set(top50))))
    # where do figure genes load across modules
    H=pd.DataFrame(np.asarray(n.varm["nmf_H"]),index=n.var_names,columns=mods)
    P("figure genes: module with max loading\n",H.reindex(FIG[lin]).idxmax(axis=1).value_counts().to_string())
    # ---- E stability over k
    P("\n[E] stability across number of components")
    ref=H[f"Module_{sel}"]; reftop=set(ref.sort_values(ascending=False).index[:50])
    for k in [T["n_components"]-2,T["n_components"]+2]:
        n2,_=fit(k); H2=pd.DataFrame(np.asarray(n2.varm["nmf_H"]),index=n2.var_names)
        common=H2.index.intersection(ref.index)
        cs=[float(np.dot(H2.loc[common,j],ref[common])/(np.linalg.norm(H2.loc[common,j])*np.linalg.norm(ref[common])+1e-12)) for j in H2.columns]
        j=int(np.argmax(cs)); top=set(H2[j].sort_values(ascending=False).index[:50])
        md2=module_condition_difference(n2,condition_key="condition",wt_label=WT,ko_label=KO)
        P(f"k={k}: best match module {j} cosine {cs[j]:.3f}; top50 overlap {len(top&reftop)}/50; figure genes in its top50 {len(top&set(FIG[lin]))}/12; rank of that module by abs diff: {list(md2['module']).index(f'Module_{j}')+1} of {k}")
        del n2
    # ---- F observed counts
    P("\n[F] observed counts, per mouse")
    C=b.layers["counts"].tocsr()
    for name,genes in [("figure12",FIG[lin]),("rerun_top12",top12)]:
        genes=[g for g in genes if g in b.var_names]; gi=b.var_names.get_indexer(genes)
        ob=pd.DataFrame({"batch":batch,"state":o["decipher_clusters"].map(labels).values})
        lw=pd.DataFrame(log2cpm(C,ob,["batch"],gi),columns=["batch","n","tot"]+genes).set_index("batch")
        st=pd.DataFrame(log2cpm(C,ob,["batch","state"],gi),columns=["batch","state","n","tot"]+genes)
        g_=pd.Series({bb:("KO" if bb.startswith("ko") else "WT") for bb in lw.index})
        P(f"\n-- gene set {name} ({len(genes)} genes): lineage log2CPM per mouse")
        P(lw[genes].round(2).T.assign(KOminusWT=lambda d:(d[[c for c in d.columns if c.startswith('ko')]].mean(axis=1)-d[[c for c in d.columns if c.startswith('wt')]].mean(axis=1)).round(3),
              separated=lambda d:(d[[c for c in d.columns if c.startswith('ko')]].max(axis=1)<d[[c for c in d.columns if c.startswith('wt')]].min(axis=1))|(d[[c for c in d.columns if c.startswith('ko')]].min(axis=1)>d[[c for c in d.columns if c.startswith('wt')]].max(axis=1))).to_string())
        raw=lw[genes].mean(axis=1); P("mean log2CPM over genes, per mouse (own mixture):",raw.round(3).to_dict())
        gap=raw[g_=="KO"].mean()-raw[g_=="WT"].mean()
        # within-state mean log2CPM
        st["score"]=st[genes].mean(axis=1)
        ws=st.pivot(index="batch",columns="state",values="score"); nn=st.pivot(index="batch",columns="state",values="n")
        P("within-state mean log2CPM per mouse\n",ws.round(3).to_string()); P("cells per mouse x state\n",nn.to_string())
        wsgap=ws[ws.index.str.startswith("ko")].mean()-ws[ws.index.str.startswith("wt")].mean(); P("within-state KO-WT gap:",wsgap.round(3).to_dict())
        mix=nn.div(nn.sum(axis=1),axis=0); common=mix.mean()
        own=(ws*mix).sum(axis=1); fixed=(ws*common).sum(axis=1)
        def gp(s): return s[s.index.str.startswith("ko")].mean()-s[s.index.str.startswith("wt")].mean()
        P("mixture-weighted score per mouse, own mixture :",own.round(3).to_dict(),"gap %.3f"%gp(own))
        P("mixture-weighted score per mouse, common mixture:",fixed.round(3).to_dict(),"gap %.3f"%gp(fixed))
        P("=> pooled-lineage gap %.3f ; own-mixture gap %.3f ; common-mixture gap %.3f ; share remaining after fixing mixture: %.0f%%"%(gap,gp(own),gp(fixed),100*gp(fixed)/gp(own)))
        nok4=[x for x in own.index if x!="ko4"]
        P("without ko4: own-mixture gap %.3f ; common-mixture gap %.3f"%(gp(own[nok4]),gp(fixed[nok4])))
        # all 3v3 splits
        bs=list(raw.index); res=[]
        for kk in itertools.combinations(bs,3):
            rest=[x for x in bs if x not in kk]
            res.append((kk,raw[list(kk)].mean()-raw[rest].mean(),fixed[list(kk)].mean()-fixed[rest].mean()))
        res=pd.DataFrame(res,columns=["groupA","gap_pooled","gap_fixedmix"]).sort_values("gap_pooled")
        P("all 20 labelled 3v3 splits (true split = ko2,ko3,ko4):\n",res.round(3).to_string(index=False))
        st.to_csv(OUT+f"{lin}_{name}_by_mouse_state.csv",index=False); lw.to_csv(OUT+f"{lin}_{name}_by_mouse.csv")
    # null: random 12-gene sets from the tested HVGs with similar expression
    genes_all=[g for g in n.var_names if g in b.var_names]; gi=b.var_names.get_indexer(genes_all)
    ob=pd.DataFrame({"batch":batch})
    lw=pd.DataFrame(log2cpm(C,ob,["batch"],gi),columns=["batch","n","tot"]+genes_all).set_index("batch")[genes_all]
    d=lw[lw.index.str.startswith("ko")].mean()-lw[lw.index.str.startswith("wt")].mean()
    sep=(lw[lw.index.str.startswith("ko")].max()<lw[lw.index.str.startswith("wt")].min())|(lw[lw.index.str.startswith("ko")].min()>lw[lw.index.str.startswith("wt")].max())
    P("\nall tested HVGs (n=%d): median KO-WT log2CPM %.3f; fraction KO<WT %.2f; fraction completely separated %.2f"%(len(d),d.median(),(d<0).mean(),sep.mean()))
    P("module top50: median KO-WT %.3f; fraction KO<WT %.2f; separated %.2f"%(d[top50].median(),(d[top50]<0).mean(),sep[top50].mean()))
    rng=np.random.default_rng(0); nulls=np.array([d.sample(12,random_state=int(rng.integers(1e9))).mean() for _ in range(5000)])
    for name,genes in [("figure12",[g for g in FIG[lin] if g in d.index]),("rerun_top12",top12)]:
        obs=d[genes].mean(); P(f"{name}: mean KO-WT {obs:.3f}; random 12-HVG sets as or more negative: {(nulls<=obs).mean():.4f}")
    n50=np.array([d[top50].sample(12,random_state=int(rng.integers(1e9))).mean() for _ in range(5000)])
    P("random 12 from module top50: mean %.3f, 5th-95th pct %.3f to %.3f"%(n50.mean(),np.percentile(n50,5),np.percentile(n50,95)))
    d.to_csv(OUT+f"{lin}_allHVG_KOminusWT_log2cpm.csv")
    P("done",lin,"%.0fs"%(time.time()-t0))
