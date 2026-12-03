#!/usr/bin/env bash
# Downloads all public inputs into ./data (about 1.5 GB, plus a 7.6 GB temporary file for the ILLUMINATE annotation).
set -euo pipefail
mkdir -p data/enrichr && cd data
GEO=https://ftp.ncbi.nlm.nih.gov/geo
series() { local g=$1 f=${2:-$1_series_matrix.txt.gz}; local p=${g:0:${#g}-3}nnn; curl -sSf -O "$GEO/series/$p/$g/matrix/$f"; echo "got $f"; }
# Blood / PBMC cohorts
for g in GSE65391 GSE49454 GSE61635 GSE50772 GSE121239 GSE81622 GSE88884; do series $g; done
# Kidney cohorts
for g in GSE32591 GSE112943 GSE200306 GSE113342; do series $g; done
# Platform annotations
curl -sSf -O $GEO/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz
curl -sSf -O $GEO/platforms/GPL10nnn/GPL10558/annot/GPL10558.annot.gz
curl -sSf -O $GEO/platforms/GPL13nnn/GPL13158/annot/GPL13158.annot.gz
curl -sSf -o hs_gene_info.gz https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz
# Drug and CRISPR signature libraries (Enrichr)
for L in LINCS_L1000_Chem_Pert_Consensus_Sigs Ginkgo_reFRAME_DrugSeq_2026 LINCS_L1000_CRISPR_KO_Consensus_Sigs Sciplex_Drug_Perturbation_Signatures_2025; do
  curl -sSf -o enrichr/$L.txt "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=$L"; done
# ILLUMINATE (optional, large): preprocessed matrix + HTA 2.0 transcript-to-gene map
if [[ "${SKIP_ILLUMINATE:-0}" != "1" ]]; then
  curl -sSf -O $GEO/series/GSE88nnn/GSE88884/suppl/GSE88884_ILLUMINATE1and2_SLEbaselineVsHealthy_preprocessed.txt.gz
  curl -sSf -o GPL17586_family.soft.gz $GEO/platforms/GPL17nnn/GPL17586/soft/GPL17586_family.soft.gz
  zcat GPL17586_family.soft.gz | awk -F'\t' '/^!platform_table_begin/{t=1;next} /^!platform_table_end/{exit} t && $1 ~ /^TC/ {split($8,a," // "); if(a[2]!="" && a[2]!="---") print $1"\t"a[2]}' > hta_map.tsv
  rm GPL17586_family.soft.gz
fi
echo done
