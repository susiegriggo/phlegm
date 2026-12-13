# Paper analysis notebooks

All seven notebooks have been executed and contain their figures and tables.
The first three cover benchmark evaluation; the remaining four cover
dataset construction, catalogue generation, structural clustering and t-SNE.

| Notebook | Contents |
|---|---|
| `01_interface_metrics.ipynb` | Binary interface scores, ROC/PR, reference-only classifier cross-validation and correlations; Figure 1B, S2A–D and S3. |
| `02_ranked_model_sensitivity.ipynb` | Ranked-model means/maxima and paired protein bootstrap intervals; Figure S2E. |
| `03_multiclass_benchmark.ipynb` | Curated multiclass reference/validation comparison, threshold selection, profiles, Figures 2/S4/S5, Tables S1/S4 and validation homology against reference sequences and pre-cutoff PDB entries. |
| `04_dataset_construction.ipynb` | Original representative sequence/monomer quality filtering; cached PDB matching and deposition-date pools; ambiguity and manual curation; classifier fold membership; Figure S1 and set summaries. |
| `05_catalogue_and_oligomeric_states.ipynb` | Regenerate all 22,554 catalogue assignments from ranks 1–3; function/state heatmap, tail-fibre/terminase and annotation distributions; Figures 4/S14. |
| `06_structural_clustering_comparison.ipynb` | Compare monomer/full-assembly/collapsed clusterings; exact cluster and singleton UpSets, ARI/NMI/Jaccard; Table S7 and Figure S13. |
| `07_tsne_and_functional_reassignment.ipynb` | Fit t-SNE from complete Foldseek pairwise scores, monomer comparison and cluster-based identification of 37 functional assignments; Figures 5B/C and S13E. |

The input datasets and supporting results are available from
[Zenodo](https://doi.org/10.5281/zenodo.24989044). Follow the
[main README setup instructions](../README.md#running-the-analysis-notebooks)
to extract the data and install the analysis packages. Then open the desired
notebook in JupyterLab and run its cells from top to bottom.

Inputs are read from the local `manuscript/data/` folder and outputs are written
to `manuscript/generated/` by default. Both are ignored by Git. Set
`PHLEGM_ANALYSIS_OUTPUT` before launching JupyterLab to choose another output
directory. Refitting both t-SNE layouts takes longer than the other analyses
and requires several hundred MB of RAM. PNG/SVG figures and CSV tables are
written by the notebooks.

Notebook 03 uses the included
[`summarize_validation_homology.py`](summarize_validation_homology.py) helper.

These notebooks cover the computational analyses. GPU folding, upstream
pretrained QUEEN/Seq2Symm inference, manual structural illustrations and
experimental measurements are separate steps; their saved scores and recorded
comparison values are supplied where used by the notebooks.
