# New public perturbation sources vs our 300 targets (research agent, 2026-10-06)

Coverage = number of the 300 `target_gene` in `challenge2026/pert_counts.csv` the dataset perturbs (exact from guide lists /
DE tables / per-cell guide calls unless marked est.). Metadata, guide lists and coverage matrix in the session scratchpad
`sources/` (`coverage_matrix_new_sources.csv`). Nothing large downloaded.

| # | dataset | cells | modality | readout | processed files | ours |
|---|---|---|---|---|---|---|
| 1 | IGVF TF Perturb-seq, iPSC cardiomyocytes (Hon lab, IGVFDS6332VCTO) | 1.56M, median 514 c/p for ours | CRISPRi, ~1,900 TFs | WT 10x 5' | h5 4.64 GB (no guides) + cell x guide pickle 71.1 GB | 87 |
| 2 | IGVF Hs27 fibroblasts (Norman lab) | 517k | CRISPRa (opposite modality) | WT 10x 3' | h5 2.00 GB | 83 |
| 3 | Genentech DLD-1 (Yeung et al. 2026, GSE337988) | 1.20M low-MOI arm, ~185 c/p est. | CRISPRi Zim3, 4,955 genes | WT 10x 3' v4 | Low_assays.h5 4.62 GB + Low_se.rds 0.67 GB; lfc/se/z matrices ~155 MB each | 67 |
| 4 | Whitehead H1 hESC (Saunders et al. 2026, GSE295214) | 1.52M, ~510 c/p est. | CRISPRi, 2,979 targets | WT 10x 5' | RAW.tar 8.34 GB (85 Cell Ranger h5 with guide capture) | 66 |
| 5 | Schnitzler 2024 TeloHAEC (GSE210523, IGVF IGVFDS7943IIWZ) | 214k, median 83 c/p | CRISPRi KRAB, 2,285 CAD genes | WT 10x 3' | IGVFFI8645YMGX.h5ad 1.47 GB; guide calls fetched | 66 |
| 6 | IGVF hepatocytes (Gersbach) | - | CRISPRi TF library | WT | FASTQ only (~3 TB) | 93 (library) |
| 7 | IGVF HCASMC (Quertermous) | - | CRISPRi 971 CAD genes | WT Parse | 3.7-43 GB | 29 |
| 8 | McFaline-Figueroa 2024 glioblastoma (GSE225775) | - | CRISPRi 522 kinases | sci-RNA-seq3 | 6.04 GB | 23 |
| 9 | A549 1,000-gene KO (GSE345058) | 606k | CRISPR KO | WT | h5ad 25 GB | 21 |
| 10 | Myllia A549 (GSE337804) | - | CRISPR KO 218 genes | WT | 1.2 GB | 15 |
| 11 | VCC 2025 H1 validation + test (Arc bucket) | ~1,100 c/p | CRISPRi | WT Flex | 6.93 + 11.95 GB | 12 new (25 with local train) |
| 12 | Jiang 2025 (Satija, NCB 2025; local) | 478-1,209 c/p | CRISPRi 218 regulators, 6 lines x 5 ligands | WT Parse | local | 9 |
| 14 | Feng 2026 HipSci fitness arm (figshare 51059483) | median 50 c/p | CRISPRi | WT | 1.45 GB | 31 |

Union DLD-1 + Whitehead H1 + TeloHAEC = 157 of 300; + cardiomyocytes = 202. No public HeLa or head-and-neck single-cell
screen; Xaira Pisces (Jurkat) still has no data files; EMBL CD4+ T genome-scale screen embargoed to 2027-03-05.

Top downloads (157 targets, ~15 GB): DLD-1 `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE337nnn/GSE337988/suppl/`
`GSE337988_sublib2_processed_objects_Low_assays.h5` (4,621,149,400 B) + `..._Low_se.rds` (670,285,340 B);
Whitehead H1 `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE295nnn/GSE295214/suppl/GSE295214_RAW.tar` (8,340,520,960 B);
TeloHAEC `https://api.data.igvf.org/matrix-files/IGVFFI8645YMGX/@@download/IGVFFI8645YMGX.h5ad` (1,473,190,952 B).
Caveats: platform mix (10x 3'/5', Parse vs Arc's Flex); Zim3 vs KRAB knockdown strength; CRISPRa/ORF sets must not be pooled
with CRISPRi.
