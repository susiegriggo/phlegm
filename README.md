
# phlegm

**P**hage **H**omomer **L**evel **E**stimate and **G**eneration **M**ethod 

📄 Preprint: [Computational prediction resolves thousands of homooligomeric phage protein structures](https://doi.org/10.64898/2026.05.24.727406) (bioRxiv, 2026)
<p align="center">
  <img src="https://github.com/susiegriggo/phlegm/blob/main/phlegm.png" width="600" title="phlegm logo" alt="phlegm logo">
</p> 

**Manuscript datasets:** [Sequences, labels and splits](#manuscript-datasets-and-reproducibility) · [Analysis notebooks](notebooks/README.md) · [Dataset DOI](https://doi.org/10.5281/zenodo.24989044)

## Quick start

### 1. Install

Requires [conda/mamba](https://github.com/conda-forge/miniforge).

```bash
git clone https://github.com/susiegriggo/phlegm.git
cd phlegm
mamba env create -f environment.yml    # use -n NAME or -p /path to choose where it goes
conda activate phlegm
bash install.sh
```

Use `mamba` (included with [Miniforge](https://github.com/conda-forge/miniforge)) rather than `conda` to create the environment. Older conda versions (before 23.10) use a slow solver that can take 30+ minutes on this environment, while mamba takes a few minutes. With conda ≥ 23.10, `conda env create -f environment.yml` is equally fast.

`environment.yml` contains ColabFold v1.5.5, MMseqs2 15.6f452 and all Python dependencies (the versions used in the manuscript). You can create the environment however you like, or add these dependencies to an existing environment with `mamba env update -f environment.yml`.

`install.sh` then sets up PHLEGM inside whichever conda environment is active. It installs the `phlegm` command and, on Linux, GPU-enabled JAX (CUDA 12 via pip; needs NVIDIA driver ≥ 525 to use a GPU). GPU JAX falls back to the CPU when there's no GPU, so on a cluster you can install from the login node and use the same environment on CPU and GPU nodes. Use `bash install.sh --cpu` to skip it (saves ~3 GB if you'll never run `fold`). On macOS, JAX is CPU-only.

Nothing large is downloaded at install time:
- **AlphaFold-Multimer weights (~4 GB)** are downloaded automatically the first time you run `phlegm fold` (or `phlegm run`). On HPC, GPU nodes often have no internet access, so run `phlegm download-weights` once on the login node. The job scripts in `examples/` do this for you. Weights are stored in ColabFold's cache (`~/.cache/colabfold` on Linux); use `--weights-dir` or `$PHLEGM_WEIGHTS_DIR` to keep one shared copy elsewhere, e.g. for a whole lab.
- **ColabFold sequence databases** are not downloaded at all (see [Using a local database](#using-a-local-colabfold-database)).

### Test your installation

`test_data/phrog_807.faa` contains one protein: PHROG 807, a major tail protein, which the manuscript uses as a worked example. Its closest PDB homolog (8rk8) is a hexamer.

```bash
phlegm run -i test_data/phrog_807.faa -o phlegm_test
```

This models 2- to 10-mers with 5 models each and scores ranks 1–3 (the 10-mer is ~2,600 residues), so expect it to take roughly 6–12 hours on a single A40/A100 (mostly the 8- to 10-mers) and to need a GPU with plenty of memory (≥ 40 GB is safest for the largest assemblies). It uses the public ColabFold server for the MSA, so it needs internet access. `phlegm_test/phlegm_predictions.tsv` should report `predicted_subunits` = 6 (`predicted_state` = `5-6-mer`), with a max mean ipTM of around 0.75.

For a quicker check that everything runs (not a full prediction), limit the stoichiometries and models:

```bash
phlegm run -i test_data/phrog_807.faa -o phlegm_test --max-oligomer 6 --num-models 2 --min-structures 2
```

This two-model smoke test explicitly permits fewer models than the manuscript protocol; it does not reproduce the top three of five analysis.

### 2. Look up a phage genome in the precomputed resource (no GPU)

The PHLEGM resource holds predictions for the representative sequences of 22,554 PHROGs (`data/phlegm_phrog_predictions.csv.gz`, also the manuscript's supplementary table). If your proteins already have PHROG assignments, for example from [pharokka](https://github.com/gbouras13/pharokka) or [phold](https://github.com/gbouras13/phold), `phlegm lookup` gives each protein the prediction of its PHROG in seconds. It needs no GPU, MSAs or AlphaFold weights:

```bash
phlegm lookup -i phold_out/phold.gbk -o lookup_out        # or pharokka_out/pharokka.gbk
```

The GenBank output of phold or pharokka is the simplest input: it holds each CDS's PHROG (`/phrog`) and protein sequence (`/translation`). `-i` also accepts phold's `*_per_cds_predictions.tsv`, pharokka's `*_cds_final_merged_output.tsv`, or any TSV/CSV whose first two columns are a protein ID and a PHROG (`phrog_123` or `123`). With table input, add the protein sequences with `--proteins` (optional), e.g. `--proteins pharokka_out/prodigal-gv.faa`. Given the sequences, PHLEGM reports how similar each protein is to its PHROG's representative and writes `to_fold.faa`, the proteins without a lookup result, ready for step 3. Use unmasked sequences (the GenBank translations or pharokka's `prodigal-gv.faa`, not phold's `phold_aa.fasta`): residues masked as `X` are ignored when computing identity.

Results are written to `lookup_out/phlegm_lookup.tsv`:

| column | description |
|---|---|
| `protein_id`, `phrog` | protein and its PHROG assignment |
| `status` | `predicted`, `not_in_resource` (the PHROG representative was > 350 aa or its monomer model had pLDDT ≤ 70, so it was not modelled) or `no_phrog` |
| `predicted_state` / `predicted_subunits` / `max_mean_iptm` | the PHLEGM prediction for the PHROG representative |
| `phrog_annotation`, `phrog_category` | PHROG functional annotation |
| `protein_length_aa`, `representative_length_aa` | lengths of the protein and of the PHROG representative |
| `identity_to_representative` | local alignment identity (%) over residue pairs, excluding gaps and pairs containing `X` (needs sequences: GenBank input or `--proteins`) |
| `coverage_of_protein`, `coverage_of_representative` | local alignment span as a percentage of each sequence's full length; both are needed to recognise fragments or partial matches |
| `structure_url` | the PHLEGM structure of the representative: the predicted oligomer, or the monomer for monomer calls |
| `note` | why a protein has no prediction, why a sequence comparison is unavailable, or reasons to review the representative match |

A protein inherits the prediction made for its PHROG's representative. `max_mean_iptm` describes the representative's predicted assembly; identity and coverage describe the sequence correspondence between your protein and that representative. Lookup does not fit your protein into the assembly, calculate interface-residue conservation, or re-evaluate the original PHROG assignment. Its sequence measures are not a calibrated confidence score for transferring oligomeric state.

For example, a 60-residue fragment can have 100% identity and 100% protein coverage against part of a 300-residue representative, while covering only 20% of the representative. Check coverage of **both** sequences together with identity. Coverage uses the local alignment span, which can include internal insertions. Identity and coverage are calculated with Smith-Waterman using BLOSUM62, gap opening -11 and gap extension -1. Masked residues (`X`) are excluded from identity, and the `note` column reports when they affect the comparison or when a comparison cannot be made.

The existing review checks of identity <30% or protein coverage <50% are retained, and representative coverage <50% is also flagged. These are heuristic prompts for inspection, not validated cutoffs for PHROG assignment or oligomeric-state transfer. A missing warning does not establish that an assembly is appropriate for your protein. PHROGs assigned by structure (phold) can be remote homologs with low sequence identity. For a borderline PHROG assignment, also inspect the original annotation evidence; if necessary, fold your protein itself with `phlegm run`.

The transferred state, ipTM and `status=predicted` are retained when a sequence match needs review. `to_fold.faa` contains proteins without a resource prediction, so add any matched proteins you choose to model separately. Proteins not in the resource can be predicted directly:

```bash
phlegm run -i lookup_out/to_fold.faa -o phlegm_out
```

### 3. Run the whole pipeline from a FASTA file

```bash
phlegm run -i proteins.fasta -o phlegm_out
```

This runs the whole pipeline for every sequence in the FASTA file. It builds one MSA per protein and reuses it for each stoichiometry, predicts the 2-mer to 10-mer complexes with AlphaFold-Multimer, and calls the oligomeric state from the mean ipTM of ColabFold ranks 1–3 at each stoichiometry. By default MSAs come from the public ColabFold MMseqs2 server, so no database is needed. This suits a few to tens of proteins on a single GPU machine.

Five models are generated by default, but only **ranks 1, 2 and 3** contribute to prediction scores, matching the precomputed PHROG catalogue. Ranks refer to ColabFold's output ranking, not the AlphaFold parameter-set numbers. Generating only three models is a different procedure from ranking five and retaining the top three.

PHLEGM selects the stoichiometry with the highest mean ipTM, then requires **mean ipTM ≥0.65 and mean pLDDT ≥60** for that selected stoichiometry. Both means use the same three models. If the selected assembly fails either criterion, the output retains the legacy `Monomer` / `1` label; this means **no confident multimer prediction**, not experimental evidence of a biological monomer. It does not fall back to a different stoichiometry with higher pLDDT. Exact ipTM ties select the smaller subunit count, as in the catalogue.

All three ranked score JSONs must contain valid ipTM and residue pLDDT values. A stoichiometry with missing or invalid ranks is omitted and reported in the log; ranks 4–5 cannot replace a missing rank. The prediction is marked incomplete if any requested stoichiometry cannot be scored, and fails if none can be scored. `--min-structures 1` or `2` explicitly permits a nonstandard analysis with fewer consecutive ranks starting at 1, still capped at rank 3. All available ranks 1–3 are averaged when complete. The default remains three, and `--num-models` remains five.

Results are written to `phlegm_out/phlegm_predictions.tsv`:

| column | description |
|---|---|
| `protein_id` | first word of the FASTA header (file-name safe) |
| `predicted_subunits` / `predicted_state` | predicted number of subunits and binned state (Monomer, 2-mer, 3-mer, 4-mer, 5-6-mer, 7+-mer) |
| `max_mean_iptm` | highest mean ipTM across stoichiometries, averaging ranks 1–3 |
| `top_multimer_subunits` | stoichiometry with the highest mean ipTM (before applying the threshold) |
| `mean_iptm_<n>mer` | mean ipTM of ranks 1–3 for each stoichiometry |
| `top_multimer_mean_plddt` | mean pLDDT of the same models at the highest-ipTM stoichiometry, before confidence filtering |
| `confidence_passed` / `confidence_reason` | whether the selected assembly passes both confidence criteria, and why it fails |
| `status` | `ok`, `incomplete`, `not folded`, or the reason a protein failed |

### 4. Running the steps separately (HPC)

The pipeline has three steps with different hardware needs, and each is its own command:

| command | what it does | runs on | needs |
|---|---|---|---|
| `phlegm msa -i proteins.fasta -o out [--db DB]` | one MSA per protein | CPU node (high memory with `--db`) | ColabFold database, or internet for the server |
| `phlegm fold -o out [--shard I/N]` | predicts every stoichiometry with AlphaFold-Multimer | GPU node | AlphaFold weights only |
| `phlegm predict -o out` | calls oligomeric states, writes the TSV | anywhere | — |

`phlegm run` simply runs all three. All commands share the output directory, and any command can be re-run to resume. Before starting, `fold` checks three things and stops with a clear message if any fails:
- every MSA exists (it never builds MSAs itself, so it won't quietly fall back to the public server);
- JAX can see a GPU, rather than running AlphaFold on the CPU for days (override with `--allow-cpu`);
- the AlphaFold weights are present. Without `--shard`, it downloads them if they're missing. With `--shard`, it never downloads, so parallel jobs can't all download into the same folder at once; run `phlegm download-weights` first.

`--shard I/N` makes `fold` process only shard `I` of `N`, so the proteins can be split across a GPU job array. Ready-made submission scripts chain the three steps with job dependencies:

```bash
# SLURM: MSA job -> GPU job array (20 shards) -> predict job
bash examples/submit_slurm.sh proteins.fasta phlegm_out /path/to/colabfold_db 20

# PBS Pro (e.g. NCI Gadi, which has no job arrays): MSA job -> 20 GPU jobs -> predict job
bash examples/submit_pbs.sh proteins.fasta phlegm_out /path/to/colabfold_db 20
```

Edit the resource settings at the top of each script (account/project, queues, memory, walltime) for your cluster.

### Using a local ColabFold database

For more than a few dozen proteins, use a local database instead of the public server. PHLEGM does not install it: it is large (~1–2 TB with indices) and is often shared on clusters already. To build one, follow ColabFold's [`setup_databases.sh`](https://github.com/sokrypton/ColabFold/blob/v1.5.5/setup_databases.sh). Then pass `--db /path/to/colabfold_db` to `phlegm msa` or `phlegm run`.

### Options

`phlegm <command> --help` lists every option for a command. The main ones:

| option | command(s) | purpose |
|---|---|---|
| `--db DIR` | msa, run | local ColabFold database for `colabfold_search` |
| `--msa-dir DIR` | msa, run | use precomputed monomer MSAs named `<id>.a3m` |
| `--threads N` | msa, run | threads for `colabfold_search` |
| `--min-oligomer` / `--max-oligomer` | fold, predict, run | stoichiometries to model (default 2–10) |
| `--num-models` / `--num-recycle` | fold, run | AlphaFold-Multimer generation settings (default 5 models, 3 recycles); prediction averages ranks 1–3 |
| `--colabfold-args "..."` | fold, run | extra arguments for `colabfold_batch` |
| `--shard I/N` | fold | process one shard of the proteins (job arrays) |
| `--weights-dir DIR` | fold, run, download-weights | AlphaFold weights location (default: ColabFold's cache, or `$PHLEGM_WEIGHTS_DIR`) |
| `--keep-going` | fold, run | continue with other proteins if one fails |
| `-t/--threshold` | predict, run | mean ipTM threshold for calling a multimer (default 0.65); selected mean pLDDT must also be ≥60 |
| `-m/--min-structures` | predict, run | required consecutive ranks starting at 1 (default 3); 1 or 2 permits a nonstandard partial-model analysis, always capped at rank 3 |
| `--extended-metrics` | predict, run | also compute pDockQ2, interface contacts and PAE with `extract_metrics.py` |
| `--dry-run` | msa, fold, run | print commands without running them |
| `--proteins FASTA` / `--resource TABLE` | lookup | protein sequences for table input (GenBank input already has them); an alternative per-PHROG table |

Output layout:
```
phlegm_out/
├── phlegm_predictions.tsv     # one row per protein
├── phlegm_predictions.pkl     # full per-protein results (scores used, pLDDT means, ranks and exclusions)
├── input/                     # validated sequences used by every step
├── logs/                      # one log per command (and per fold shard)
├── msas/<id>.a3m              # monomer MSA (generated once per protein)
├── oligomer_msas/<id>/<id>.<n>.a3m
└── structures/<id>/           # colabfold_batch outputs for every stoichiometry
```

## How-to (individual steps)

The steps below are what the `phlegm` command runs. They are documented for users who want to run or customize each step by hand, for example as separate jobs on an HPC scheduler.

### Workflow Overview
The PHLEGM method predicts oligomeric states from protein sequences using [ColabFold](https://github.com/sokrypton/ColabFold) for AlphaFold structure prediction and ipTM scoring. If you use this method, please also cite ColabFold and AlphaFold Multimer:

```
Mirdita M, Schütze K, Moriwaki Y, Heo L, Ovchinnikov S, Steinegger M. ColabFold: Making protein folding accessible to all.
Nature Methods (2022) doi: 10.1038/s41592-022-01488-1

Evans R, O'Neill M, Pritzel A, et al. Protein complex prediction with AlphaFold-Multimer.
bioRxiv (2022) doi: 10.1101/2021.10.04.463034
```

The workflow consists of four main steps:

1. **Generate MSAs using colabfold_search**
   ```bash
   # For a single protein sequence
   colabfold_search protein.fasta /path/to/database protein_msas
   ```

2. **Generate alignments for different subunit stoichiometries**
   ```bash
   # Create MSAs for 2-mer through 10-mer configurations (9 alignments per protein)
   # Takes a directory of MSAs and generates modified MSAs for multimeric prediction
   bash src/generate_alignments.sh msas_output/ multimer_alignments
   ```
   
   This step creates one alignment file per stoichiometry for each protein, named like:
   ```
   protein1.2.a3m  # For 2-mer prediction
   protein1.3.a3m  # For 3-mer prediction
   ...
   protein1.10.a3m # For 10-mer prediction
   ```

3. **Run AlphaFold multimer prediction**
   ```bash
   # Create output directory
   mkdir -p alphafold_output
   
   # Run AlphaFold on each multimer configuration separately
   colabfold_batch --model-type alphafold2_multimer_v3 \
                   --num-recycle 3 \
                   --num-models 5 \
                   multimer_alignments/protein1.2.a3m \
                   alphafold_output/protein1.2
   
   # Repeat for each subunit configuration (3-mer, 4-mer, etc.)
   colabfold_batch --model-type alphafold2_multimer_v3 \
                   --num-recycle 3 \
                   --num-models 5 \
                   multimer_alignments/protein1.3.a3m \
                   alphafold_output/protein1.3
   
   # For a full directory of alignments (processing each protein and subunit count)
   for protein in multimer_alignments/*.a3m; do
     base=$(basename $protein .a3m)
     
     # Create a dedicated output directory
     mkdir -p alphafold_output/$base
     
     colabfold_batch --model-type alphafold2_multimer_v3 \
                     --num-recycle 3 \
                     --num-models 5 \
                     $protein \
                     alphafold_output/$base
   done
   
   # After all predictions are complete, collect all outputs into one directory for analysis
   mkdir -p alphafold_all_outputs
   find alphafold_output -name "*.pdb" -o -name "*.json" | xargs -I{} cp {} alphafold_all_outputs/
   ```

   ### Expected Output Structure
   After running AlphaFold, your combined output directory should contain files like:
   ```
   protein_name.2_unrelaxed_rank_001.pdb  # Structure for 2-mer
   protein_name.2_scores_rank_001.json    # Scores for 2-mer
   protein_name.3_unrelaxed_rank_001.pdb  # Structure for 3-mer
   protein_name.3_scores_rank_001.json    # Scores for 3-mer
   ...
   protein_name.10_unrelaxed_rank_001.pdb # Structure for 10-mer
   protein_name.10_scores_rank_001.json   # Scores for 10-mer
   ```

4. **Analyze results and predict oligomeric state**

   You can choose between two analysis approaches depending on your needs:
   
   **Option A: Fast prediction with `predict_oligomeric_state.py`**
   
   Use this when you need quick oligomeric state predictions:
   - Reads ipTM and residue pLDDT from score JSONs for ranks 1–3
   - Applies mean ipTM ≥0.65 and selected mean pLDDT ≥60, matching the catalogue
   - Provides simple binned classifications (Monomer, 2-mer, 3-mer, 4-mer, 5-6-mer, 7+-mer)
   - Ideal for high-throughput screening or automated pipelines
   
   ```bash
   # Basic usage (run on the directory with all protein outputs combined)
   python predict_oligomeric_state.py -i alphafold_all_outputs -o predictions.pkl
   
   # With custom threshold
   python predict_oligomeric_state.py -i alphafold_all_outputs -t 0.7 -o predictions.pkl
   ```
   
   **Option B: Comprehensive analysis with `extract_metrics.py`**
   
   Use this for detailed structural analysis:
   - Extracts ipTM, pTM, pLDDT scores
   - Calculates pDockQ2 scores per chain
   - Measures interface contacts at multiple distance thresholds
   - Computes average interface PAE values
   - Ideal for research, benchmarking, or generating ML datasets
   
   ```bash
   python extract_metrics.py -i alphafold_all_outputs -o metrics_output
   ```

### Checking prediction behaviour (no GPU)

```bash
python -m unittest discover -s tests -v
```

The tests cover ranked-model selection, confidence thresholds, incomplete outputs and both prediction entry points. Archived PHROG 807 and low-pLDDT catalogue examples are included as small score fixtures; no modelling or downloads are needed.

### Dependencies

All dependencies for the pipeline are installed by `bash install.sh` (see [Quick start](#quick-start)). The scripts require the following Python packages:

#### For extract_metrics.py:
- `click` - Command line interface
- `numpy` - Numerical computations
- `pandas` - Data manipulation
- `biopython` - PDB file parsing
- Standard library: `json`, `pickle`, `glob`, `re`, `tarfile`, `os`, `tempfile`, `shutil`, `collections`

#### For predict_oligomeric_state.py:
- `click` - Command line interface  
- `numpy` - Numerical computations
- Standard library: `json`, `pickle`, `glob`, `re`, `tarfile`, `os`, `tempfile`, `shutil`, `collections`

#### For the analysis notebooks:

See [Running the analysis notebooks](#running-the-analysis-notebooks) below
for the Python packages and Zenodo data download.

## Manuscript datasets and reproducibility

The seven executed analysis notebooks are in [`notebooks/`](notebooks/README.md).
Their input datasets and supporting results are available from Zenodo:
[10.5281/zenodo.24989044](https://doi.org/10.5281/zenodo.24989044).
Download and set up those inputs using the instructions below. File paths in
the following tables are relative to the downloaded `manuscript/data/` folder.

| Dataset | Reference | Validation | Labels and split membership | Amino-acid sequences |
|---|---:|---:|---|---|
| Curated multiclass benchmark | 313 | 30 | `cohorts/multiclass.csv` | `sequences/multiclass_reference.faa`, `sequences/multiclass_validation.faa` |
| Deposited-state binary interface benchmark | 343 (156 monomers, 187 dimers) | 20 (12 monomers, 8 dimers) | `cohorts/interface.csv` | `sequences/interface_reference.faa`, `sequences/interface_validation.faa` |
| Initial PDB-match candidate pools | 558 | 39 | `cohorts/initial_pools.csv` | `sequences/initial_597.faa` |

Use the multiclass benchmark for oligomeric-state comparisons and the binary
benchmark for monomer/dimer interface-score evaluation. Their eligibility rules
and labels differ. The `split` column records reference/validation membership;
the CSV labels and corresponding FASTA headers join on `phrog`.

The five-fold classifier assignments in `results/interface/cv_fold_membership.csv`
apply specifically to the binary monomer–dimer interface analysis (Figure S2D),
which uses 343 reference proteins: 156 monomers and 187 homodimers.
`heldout_fold` identifies each protein's evaluation fold, and the other four
folds provide its training partition. The 20 binary validation proteins are
evaluated separately. The separate curated reference set of 313 proteins is
used for multiclass benchmarking and threshold assessment.

| Files within the downloaded data folder | Contents |
|---|---|
| `cohorts/` | Initial and final reference/validation memberships, biological-state labels and curation decisions. |
| `sequences/` | PHROG representative FASTAs matching the membership tables. |
| `inputs/benchmark_models.csv.gz` | Individual model scores for the initial 597 benchmark candidates, identified by PHROG, subunit count and model rank; includes ipTM, pTM and mean pLDDT. |
| `inputs/interface_models.csv.gz` | Five ranked dimer models for each of the 363 binary benchmark proteins, with ipTM, ipSAE, pTM, pDockQ2, pLDDT, PAE and contact measurements. |
| `inputs/catalogue_models.csv.gz` | Rank-1–3 model scores used for the 22,554-PHROG prediction catalogue. |
| `inputs/queen_predictions.tsv`, `inputs/seq2symm_march2025_predictions.csv` | Saved comparator predictions used in the manuscript. |
| `construction/`, `evidence/` | Sequence/quality measurements, original PDB matches and metadata, manual curation and supporting annotations. |
| `results/` | Evaluation tables, classifier fold assignments, selected model states, counts and figure source tables. |
| `applications/` | Structural cluster memberships, Foldseek pairwise scores, functional annotations and reassignment inputs. |
| `homology/` | Saved validation sequence/structure comparisons and their summary tables. |

`phrog` identifies the representative, `rank` is the ColabFold model rank, and
`subunits` is the modelled chain count. ipTM, pTM, ipSAE and pDockQ2 are on a
0–1 scale; pLDDT is on a 0–100 scale. In the binary interface table, `PAE` is
the saved maximum PAE in Angstroms. `__max` columns describe alternative
within-model chain aggregation; the primary analysis uses mean aggregation.
Compressed CSV files can be opened directly with pandas or decompressed with gzip.
For the older `files/` paths, see the [file-location guide](files/README.md).

The main PHLEGM method does not retrain AlphaFold; classical metric-combination
classifiers are trained only within the reference folds. The reference/validation
split uses PDB deposition dates relative to the AlphaFold-Multimer v2.3 cutoff
of 30 September 2021. Each stoichiometry is scored using ColabFold ranks 1–3
of five generated models. PHLEGM selects the highest mean ipTM across 2–10
subunits and requires mean ipTM >=0.65 and mean pLDDT >=60 for that selected
stoichiometry, using the same three models for both means.

### Running the analysis notebooks

Run the following commands from the PHLEGM repository root.

1. Download the data archive from [Zenodo](https://doi.org/10.5281/zenodo.24989044)
   and save it as `phlegm_manuscript_data_v1.0.0.tar.gz`. Extract only the
   benchmark inputs into their expected local location:

   ```bash
   tar -xzf phlegm_manuscript_data_v1.0.0.tar.gz --strip-components=2 \
     phlegm-manuscript-data/benchmarks/manuscript/data
   ```

   This creates `manuscript/data/`. The downloaded data folder and generated
   analysis outputs are ignored by Git. The archive's `supporting_inputs/`
   folder provides additional source measurements; it is not required to run
   these notebooks. The prediction catalogue in `data/` is already included
   with the PHLEGM software.

2. Create an analysis environment and install the packages below. The
   numerical analyses were executed with Python 3.13.9 and these package versions:

   ```bash
   python3.13 -m venv .venv-analysis
   source .venv-analysis/bin/activate
   python -m pip install \
     numpy==2.5.3 pandas==2.3.3 scipy==1.18.1 scikit-learn==1.9.1 \
     matplotlib==3.10.7 seaborn==0.13.2 ipython==9.7.0 nbformat==5.10.4 \
     openpyxl==3.1.5 networkx==3.7 upsetplot==0.9.0 jupyterlab ipykernel
   ```

3. Launch [JupyterLab](https://jupyterlab.readthedocs.io/en/stable/getting_started/starting.html), open a notebook in `notebooks/`,
   and run its cells from top to bottom:

   ```bash
   jupyter lab
   ```

The [notebook overview](notebooks/README.md) maps each notebook to its figures
and tables. Inputs are read from `manuscript/data/`; figures and tables are
written to `manuscript/generated/` by default. Set `PHLEGM_ANALYSIS_OUTPUT`
before launching JupyterLab to choose another output directory.
Notebook 03 calls the included
[`notebooks/summarize_validation_homology.py`](notebooks/summarize_validation_homology.py)
helper for its saved sequence/structure comparisons.

These analyses run on CPU using the supplied model scores and comparison data.
Refitting the t-SNE layouts takes longer than the other analyses and requires
several hundred MB of RAM. GPU folding, upstream QUEEN/Seq2Symm inference and
experimental measurements are separate steps.

The precomputed catalogue is described in [`data/`](data/README.md).
Predicted monomer structures, selected oligomer structures, images and per-model
JSON quality metrics are archived separately at
[10.5281/zenodo.24912351](https://doi.org/10.5281/zenodo.24912351).
Those website JSON metrics are rounded to four decimal places; the benchmark
data supplies the precision used in the manuscript analyses. Raw PAE/MSA
prediction archives and model weights are not included in the dataset download.

## Citation

If you use PHLEGM in your research, please cite:

```
Grigson, S.R., Geliashvili, N., Schubert, T., Bouras, G., Mallawaarachchi, V., Bogacz, M.,
Hellmich, U.A., Edwards, R.A., Dutilh, B.E. (2026) Computational prediction resolves
thousands of homooligomeric phage protein structures. bioRxiv.
https://doi.org/10.64898/2026.05.24.727406
```

### Acknowledgments

Thankyou to Laura Inglis for designing the PHELGM logo! 

This project includes code adapted from [FoldDock](https://gitlab.com/ElofssonLab/FoldDock), originally licensed under the Apache License, Version 2.0.

Copyright 2021 Patrick Bryant, Gabriele Pozzati and Arne Elofsson

Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy of the License at:

   http://www.apache.org/licenses/LICENSE-2.0
