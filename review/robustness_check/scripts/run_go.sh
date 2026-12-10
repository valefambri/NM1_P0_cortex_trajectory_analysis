#!/bin/bash
# Run the repo GO script on the reproduced top-30 lists (interneuron, excitatory)
set -u
cd /home/gencore/gas361/3_DATA/VF/nm1_check
PY=/home/gencore/gas361/decipher/bin/python
RS=/home/gencore/gas361/decipher/bin/Rscript
REPO=/home/gencore/gas361/3_DATA/VF/NM1_P0_cortex_trajectory_analysis
mkdir -p go
for lin in interneuron excitatory; do
  head -n 3 ${lin}_top50_deltaAUC_legacyTrue.csv | cut -c1-200
  head -n 2 ${lin}_allHVG_KOminusWT_log2cpm.csv | cut -c1-200
  $PY - <<PYEOF
import pandas as pd
lin="${lin}"
r=pd.read_csv(f"{lin}_top50_deltaAUC_legacyTrue.csv")
r.head(30).to_csv(f"go/{lin}_top30_genes.csv",index=False)
h=pd.read_csv(f"{lin}_allHVG_KOminusWT_log2cpm.csv")
col="gene" if "gene" in h.columns else h.columns[0]
open(f"go/{lin}_background_genes.txt","w").write("\n".join(map(str,h[col]))+"\n")
print(lin,"top30:",list(r.head(30)["gene"]))
print(lin,"background n:",h[col].nunique())
PYEOF
  $RS $REPO/scripts/03_run_go_enrichment.R go/${lin}_top30_genes.csv go/${lin}_background_genes.txt go/${lin} 2>&1 | tail -n 5
  $PY - <<PYEOF
import pandas as pd
lin="${lin}"
g=pd.read_csv(f"go/{lin}_enrichGO.csv")
print(lin,"n terms p.adjust<0.05:",(g["p.adjust"]<0.05).sum(),"of",len(g))
pd.set_option("display.width",250); pd.set_option("display.max_colwidth",70)
print(g[["Description","GeneRatio","BgRatio","pvalue","p.adjust","Count"]].head(25).to_string(index=False))
PYEOF
done
