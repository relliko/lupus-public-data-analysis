# Lupus public-data analysis

A reproducible re-analysis of public gene-expression data in systemic lupus erythematosus (SLE). It asks three questions:

1. Which blood signals differ in SLE, and which track disease activity within the same patient over time?
2. What happens in the lupus kidney, and what distinguishes patients who respond to standard treatment?
3. Which drug and gene perturbations reverse the lupus signature?

This is exploratory research on public data. It is not medical advice, and none of the drug leads below has been tested in people with lupus.

## Main results

| Question | Result | Status |
|---|---|---|
| SLE vs healthy blood (6 cohorts) | Interferon genes dominate; 702 genes change strongly and consistently | Replicates known biology |
| Activity within patients (3 longitudinal cohorts, 217 patients, 1,261 visits) | Plasmablast/cell-cycle module tracks SLEDAI in all 3 cohorts after steroid adjustment; interferon moves only weakly | Confirms Banchereau et al. 2016 across cohorts |
| Flare prediction | No module predicts a flare at the next visit (AUC 0.45 to 0.66) | Negative result |
| Kidney biopsies (4 cohorts) | Complement, macrophage and interferon up in 7/7 datasets; more glomerular B-cell signal at baseline in non-responders (small n); complement clears in responders | Lead, needs validation |
| ILLUMINATE (1,760 SLE) | Interferon tracks anti-dsDNA, low C3/C4 and SLEDAI strongly; plasmablast genes incoherent on this array | Partial replication |
| Drug-signature reversal | JAK inhibitors and mercaptopurine rank in the top 0.5% (positive controls); new leads: cerdulatinib (SYK/JAK), C5aR1, STING | Hypotheses only |

## Data

All inputs are public:

- **GEO blood/PBMC:** GSE65391, GSE49454, GSE61635, GSE50772, GSE121239, GSE81622, GSE88884 (ILLUMINATE). GSE72326 was excluded because its SLE samples duplicate GSE49454.
- **GEO kidney:** GSE32591, GSE112943, GSE200306, GSE113342.
- **Open Targets Platform** SLE associations (MONDO_0007915).
- **Enrichr** signature libraries: LINCS L1000 chemical and CRISPR consensus signatures, Ginkgo reFRAME DrugSeq (THP-1), sci-Plex.

## Running it

```bash
pip install -r requirements.txt
./scripts/download_data.sh          # ~1.5 GB into ./data; SKIP_ILLUMINATE=1 to skip the large ILLUMINATE files
./scripts/run_all.sh                # writes CSVs and logs to ./results
```

Paths can be changed with `LUPUS_DATA` and `LUPUS_RESULTS`. The whole pipeline (excluding downloads) runs in a few minutes on a laptop, plus several more for ILLUMINATE.

## Pipeline

| Script | What it does |
|---|---|
| `src/common.py` | Reads GEO series matrices, maps probes to genes |
| `01_build_blood.py` | Builds gene-level matrices for the 6 blood cohorts |
| `02_meta_analysis.py` | Hedges' g per gene, DerSimonian-Laird random-effects meta-analysis, FDR |
| `03_within_patient_activity.py` | Patient-centered correlation of each gene with SLEDAI, combined across cohorts |
| `04_module_mixed_models.py` | Mixed models of immune modules vs SLEDAI, adjusted for steroids |
| `05_flare_prediction.py` | GEE: does a module now predict a flare at the next visit? |
| `06a_fetch_open_targets.py`, `06b_target_priority.py` | Integrates genetics, expression, activity and druggability into a target ranking |
| `07_signature_reversal.py` | Drug and CRISPR signature reversal with positive controls |
| `08`–`10_kidney_*.py` | Lupus nephritis vs control, response vs non-response, paired biopsies |
| `11`–`12_illuminate_*.py` | ILLUMINATE baseline cohort |

## Limitations

- Mostly microarray data from treated patients; drug effects can confound disease effects.
- Gene modules are hand-picked marker lists, not learned from the data.
- Signature reversal uses cancer cell lines, a weak proxy for immune cells in patients.
- Kidney response groups are small (7 and 3 non-responders).
- Target scores use judgment-based weights.

## Credits

Analysis written with AI assistance (Claude, Anthropic) and maintained by the repository owner. All credit for the underlying data goes to the original study authors; please cite their GEO series when using these results.
