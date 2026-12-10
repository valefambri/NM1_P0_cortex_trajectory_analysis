# Marker check per state, microglia-label check, pseudobulk export for DESeq2
import sys, os, warnings, json
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, anndata as ad, yaml
from scipy import sparse
REPO="/home/gencore/gas361/3_DATA/VF/NM1_P0_cortex_trajectory_analysis"
D="/home/gencore/gas361/3_DATA/VF/drive_download/"; OUT="/home/gencore/gas361/3_DATA/VF/nm1_check/extra/"; os.makedirs(OUT+"pb",exist_ok=True)
cfg=yaml.safe_load(open(REPO+"/config/manuscript.yaml"))
FILES={"excitatory":"decipher_exn_prog.h5","interneuron":"decipher_cin_prog.h5","astrocyte":"decipher_astro_cycling_glia.h5"}
MARK={"excitatory":{"Progenitor":["Hmgn2","Eomes"],"Migrating":["Sox11","Sox4"],"Synaptogenic":["Slit3","Nrp1"],"Postmitotic":["Ptprd","Dlg2","Celf2"]},
      "interneuron":{"Progenitor":["Hmgb2","H2afz"],"Migrating":["Meis2","Pbx1","Nav3"],"Postmitotic":["Erbb4","Grip1","Nrg3"]},
      "astrocyte":{"Progenitor":["H2afz","Hmgb2","Top2a"],"Homeostatic":["Csmd1","Nrg1"],"Synaptogenic":["Sparcl1","Ptn"]}}
MG=["Cx3cr1","P2ry12","C1qa","C1qb","Csf1r","Tmem119"]; NEU=["Neurod2","Neurod6","Satb2","Tubb3","Stmn2","Dlx5","Gad2","Slc1a3","Aldh1l1"]
pd.set_option("display.width",250)
def l2cpm(C,gi): return np.log2(np.asarray(C[:,gi].sum(axis=0)).ravel()/float(C.sum())*1e6+1)
for lin,f in FILES.items():
    a=ad.read_h5ad(D+f); L=cfg["lineages"][lin]; labels={str(k):v for k,v in L["state_labels"].items()}
    C=sparse.csr_matrix(a.layers["counts"]); st=a.obs["decipher_clusters"].astype(str).map(labels).values; batch=a.obs["batch"].astype(str).values; ab=a.obs["ann_broad"].astype(str).values
    print("="*80,"\n",lin,a.shape)
    # 1. markers named in the manuscript text, pooled log2CPM per state
    genes=[g for v in MARK[lin].values() for g in v if g in a.var_names]; gi=a.var_names.get_indexer(genes)
    tab=pd.DataFrame({s:l2cpm(C[np.where(st==s)[0]],gi) for s in sorted(set(st))},index=genes).round(2)
    tab.insert(0,"marker_of",[k for k,v in MARK[lin].items() for g in v if g in a.var_names])
    tab["highest_in"]=tab.drop(columns="marker_of").idxmax(axis=1); tab["ok"]=tab["highest_in"]==tab["marker_of"]
    print("[M1] state markers (pooled log2CPM)\n",tab.to_string()); tab.to_csv(OUT+f"{lin}_state_markers.csv")
    # per-mouse consistency: in how many of 6 mice is the marker highest in its named state
    rows=[]
    for g,mk in zip(genes,tab["marker_of"]):
        n=0
        for m in sorted(set(batch)):
            v={s:l2cpm(C[np.where((st==s)&(batch==m))[0]],a.var_names.get_indexer([g]))[0] for s in sorted(set(st)) if ((st==s)&(batch==m)).sum()>=20}
            n+=int(max(v,key=v.get)==mk)
        rows.append((g,mk,n))
    print("marker highest in named state, n mice of 6:",rows)
    # 2. microglia label vs decipher cluster; microglia and neuronal markers
    print("[M2] ann_broad x state\n",pd.crosstab(ab,st).to_string())
    mg=[g for g in MG+NEU if g in a.var_names]; gi2=a.var_names.get_indexer(mg)
    grp=np.where(ab=="Microglia","annot_Microglia","annot_other")
    t2=pd.DataFrame({s:l2cpm(C[np.where(grp==s)[0]],gi2) for s in sorted(set(grp))},index=mg).round(2)
    cm=C[np.where(ab=="Microglia")[0]]
    if cm.shape[0]>0:
        det=lambda gs: np.asarray((cm[:,a.var_names.get_indexer([g for g in gs if g in a.var_names])]>0).sum(axis=1)).ravel()
        nm=det(MG); nn=det(["Neurod2","Neurod6","Satb2","Dlx5","Gad2","Stmn2","Tubb3"])
        print(t2.to_string()); print("cells labelled Microglia:",cm.shape[0],"| with >=2 of 6 microglia markers detected: %.1f%%"%(100*(nm>=2).mean()),"| with 0 microglia markers: %.1f%%"%(100*(nm==0).mean()),"| 0 microglia markers and >=2 neuronal markers: %.1f%%"%(100*((nm==0)&(nn>=2)).mean()))
        print("Microglia-labelled cells per mouse:",pd.Series(batch[ab=="Microglia"]).value_counts().to_dict())
    # 3. pseudobulk export (states other than Microglia, plus whole lineage)
    keep=st!="Microglia"
    groups={"lineage":keep}; groups.update({s:(st==s) for s in sorted(set(st)) if s!="Microglia"})
    for gname,m in groups.items():
        mice=sorted(set(batch)); n={x:int(((batch==x)&m).sum()) for x in mice}
        if min(n.values())<50: print("skip",gname,n); continue
        pb=pd.DataFrame({x:np.asarray(C[np.where((batch==x)&m)[0]].sum(axis=0)).ravel().astype(int) for x in mice},index=a.var_names)
        pb.to_csv(OUT+f"pb/{lin}__{gname}.csv")
    del a,C
print("EXTRA DONE")
