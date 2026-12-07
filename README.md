# promethyl

CpG methylation analysis pipeline for PacBio HiFi long-read sequencing data. Runs `methbat pileup` on haplotagged BAMs (hg38), aggregates methylation to CpG islands, annotates against gene promoters, and tests for differential methylation across a cohort (outlier detection) — plus allele-specific methylation (ASM) between each sample's two haplotypes. Results come as a TSV and a single self-contained, sortable HTML report.

## Quick start

Cohort outlier analysis on an HPC (Nextflow + Slurm), from BAMs to an HTML report:

```bash
# 1. one-time: environments (see Requirements / Nextflow sections for details)
export PROMETHYL_HOME=/path/to/promethyl
conda env create -f $PROMETHYL_HOME/promethyl_environment.yml        -p $PROMETHYL_HOME/envs/promethyl
conda env create -f $PROMETHYL_HOME/promethyl_report_environment.yml -p $PROMETHYL_HOME/envs/report

# 2. one-time: annotation (+ optional PanelApp cache) -- see "One-time setup" below
python src/annotate_promoter_cpgs.py --all-islands      # or without the flag for promoter-associated islands only
python src/panelapp.py --cache panelapp_cache.json

# 3. recommended: one shared home for MethBat pileups, so no sample is ever piled up twice
export PROMETHYL_PILEUP_DIR=/shared/promethyl/pileups

# 4. describe your cohort (see cohort.yaml below), then run
export PATH="$PROMETHYL_HOME/bin:$PATH"
promethyl --samples cohort.yaml --outdir results --report_dir /srv/www/promethyl   # --report_dir is optional
```

Outputs:

| File | Contents |
|---|---|
| `results/cohort_methylation.tsv` | Long-form island × sample table with z-scores, p-values, outlier and ASM calls ([column descriptions](#output-columns)) |
| `results/report.html` | Self-contained, sortable/filterable outliers-only report ([example](#html-report-example)) |
| `results/panelapp_cache.json` | PanelApp lookups used by the report |
| `<pileup_dir>/<sample>.5mC.bed.gz` (+ `.tbi`) | Per-sample MethBat pileup, kept in the shared [pileup store](#the-pileup-store) |
| `<report_dir>/report.html` | Optional copy of the latest report at a fixed path ([sharing the report](#sharing-the-report)) |

A small synthetic example of the cohort TSV is in [`docs/example_cohort_methylation.tsv`](docs/example_cohort_methylation.tsv) (6 samples, 5 islands, values are simulated — not patient data). It predates the MethBat-era column names (`n_mod`/`n_canonical`/`methylation` there are `mod_count`/`unmod_count`/`mod_score` now) — see [Output columns](#output-columns) for the current schema.

## Requirements

- Conda / mamba
- hg38 PacBio HiFi BAMs, **indexed** (`.bai`/`.csi`). They should also be **haplotagged** to get the ASM columns; without haplotype rows in the pileup the ASM columns are simply left empty.
- `bedtools` on your `PATH` (used when building the annotation reference)

Create the environment:

```bash
conda env create -f promethyl_environment.yml
conda activate promethyl
```

Key packages: `methbat`, `pandas`, `numpy`, `scipy`, `pyranges`, `pyyaml`, `bedtools` (versions are not pinned in the environment file).

`promethyl_environment.yml` also includes `jinja2` and `requests`, which the PanelApp/HTML report add-ons ([below](#known-dmr-panelapp-gene-and-html-report-annotation-optional)) need. Under Nextflow the report step runs in its own small environment instead (`promethyl_report_environment.yml`, pandas/jinja2/requests only) — see [Parallel cohort mode](#parallel-cohort-mode-nextflow).

## One-time setup: build the CpG island / promoter annotation

Both ways of running the pipeline need an annotation BED that maps CpG islands to gene promoters. Build it once:

```bash
(cd reference && bash download_reference.sh)             # fetches the GENCODE v49 GTF into reference/
python src/annotate_promoter_cpgs.py                     # promoter-associated islands only  -> CpGs_with_promoters.bed
python src/annotate_promoter_cpgs.py --all-islands       # every CpG island                  -> CpGs_all_islands.bed
```

Promoters are defined as −2000/+500 bp around each transcript TSS (`--upstream` / `--downstream`) and intersected with `reference/CPGIslands.bed` using `bedtools`. Which file you point `annotation:` at decides what gets analysed:

| Annotation file | Islands analysed |
|---|---|
| `CpGs_with_promoters.bed` | Only islands overlapping a promoter (`bedtools intersect`) |
| `CpGs_all_islands.bed` | Every CpG island. Islands with no promoter are kept (`bedtools -loj`) and simply have blank `gene` / `transcript` / `gene_id` |

MethBat's pileup is genome-wide, so nothing about the pileup itself is restricted to promoters — the choice above is the only place that happens. Both files are in `reference/` already; rebuild them only if you change the GTF or promoter window.

Island names in the `cpg_island` column come from the CpG islands BED (`CpG:_<n>`) and are **not unique**; identify an island by `chrom`/`start`/`end`.

## Usage

Nextflow cohort mode is the supported route. The per-sample scripts it wraps can also be run by hand.

### Parallel cohort mode (Nextflow)

```bash
nextflow run main.nf --samples cohort.yaml --outdir results
```

(or `promethyl --samples cohort.yaml --outdir results` via the [shared-install wrapper](#shared-install--running-batches-from-elsewhere)). Four processes:

| Process | Runs | What it does | Depends on |
|---|---|---|---|
| `PILEUP` | once per sample | `methbat pileup` → `<id>.5mC.bed.gz` | the BAM only |
| `ISLANDS` | once per sample | filters sites, aggregates to CpG islands, annotates | the pileup + annotation (+ `dmr_bed`, `min_coverage`) |
| `COHORT` | once | cross-sample outlier analysis and ASM tests | every sample's `ISLANDS` output |
| `REPORT` | once | renders `report.html` | the cohort TSV |

Because `PILEUP` depends only on the BAM, **changing the annotation, thresholds or DMR set never re-runs MethBat** — only `ISLANDS` onward.

Pipeline options (command line / `params`):

| Option | Meaning | Default |
|---|---|---|
| `--samples` | Cohort YAML (required, see below) | — |
| `--outdir` | Where `cohort_methylation.tsv`, `report.html`, `panelapp_cache.json` go | `results` |
| `--threads` | MethBat threads per sample | `4` |
| `--pileup_dir` | Shared [pileup store](#the-pileup-store) (env var `PROMETHYL_PILEUP_DIR`) | `<outdir>/methbat` |
| `--report_dir` | Fixed directory that always gets the latest `report.html` ([sharing](#sharing-the-report)) | unset |
| `--conda_env`, `--report_conda_env` | Locations of the pre-built conda environments | `$PROMETHYL_HOME/envs/promethyl`, `.../envs/report` |

Every other setting is read from top-level keys in the cohort YAML instead of `--flag`s:

```yaml
samples:
  - id: sample01
    bam: /data/bams/sample01.bam
  - id: sample02
    bam: /data/bams/sample02.bam

annotation:    reference/CpGs_all_islands.bed        # required (see One-time setup)
min_coverage:  10
min_delta:     0.3
z_threshold:   2.0
dmr_bed:       reference/PMID-39090763-Table1-knownDMRs.bed   # optional
min_cpg_sites: 3                                     # optional, default 1 (no-op)
panelapp_cache: /path/to/panelapp_cache.json         # optional; seeds the report's PanelApp tags
```

`annotation` is required; the others fall back to the defaults shown (`dmr_bed`, `min_cpg_sites` and `panelapp_cache` are off unless set). The ASM thresholds (`--min-hap-coverage`, `--min-asm-delta`, `--asm-fdr`) are not YAML keys; Nextflow uses the `run_cohort.py` defaults.

Add `tissue` and `sex` per sample to restrict each sample's comparison group to matching samples (on chrX the group is additionally matched on sex). A sample missing either value is left out of every comparison group, so it is neither tested nor used as a comparator:

```yaml
samples:
  - id: sample01
    bam: /data/bams/sample01.bam
    tissue: WB
    sex: female
```

When tissue/sex matching is used, the cohort-level `cohort_mean`/`cohort_std`/`cohort_median` columns are replaced by per-sample `group_mean`/`group_n` ([see below](#output-columns)).

BAMs must already be indexed (`.bai`/`.csi`) — the pipeline stops with the `samtools index` command to run if an index is missing.

Add `-resume` to a rerun to reuse completed tasks. `nextflow.config` defines a `standard` profile (local executor, the default) and a `slurm` profile (`-profile slurm`) for running on a Slurm cluster.

Nextflow always uses a pre-built conda environment for process execution — it does not solve `promethyl_environment.yml` on the fly. By default it looks for the env at `envs/promethyl` under `$PROMETHYL_HOME` (falling back to the repo root if `PROMETHYL_HOME` isn't set), so build it there once:

```bash
conda env create -f promethyl_environment.yml -p "${PROMETHYL_HOME:-.}/envs/promethyl"
```

Override the location with `--conda_env /some/other/env` if you'd rather keep it elsewhere.

#### The pileup store

MethBat is the slow step, so pileups are kept in **one directory shared by every run** rather than in each run's output folder:

- Before piling up a sample, the pipeline looks for `<pileup_dir>/<sample_id>.5mC.bed.gz`. If it exists, is non-empty and is **not older than the sample's BAM**, it is reused and `PILEUP` is skipped for that sample.
- Otherwise `PILEUP` runs and publishes `<sample_id>.5mC.bed.gz` and `.tbi` into the store (overwriting an outdated copy).
- Set the location once with `export PROMETHYL_PILEUP_DIR=/shared/promethyl/pileups` (a good place is the same module file or shell profile that sets `PROMETHYL_HOME`), or pass `--pileup_dir` per run. With neither, the store is `<outdir>/methbat`, i.e. one store per run directory.
- To force a sample to be redone, delete its files from the store. The age check only catches a BAM that was modified after its pileup was written, so don't reuse a sample ID for different data without clearing its pileup.
- To bring in pileups from earlier runs, copy their `*.5mC.bed.gz` (and `.tbi`) files into the store. If an old run's `results/` is gone but its `work/` directory is not, you can collect them from there (run from that run's launch directory; use the process name your run had — `METHBAT` for runs made before `PILEUP`/`ISLANDS` were split):

  ```bash
  nextflow log                     # find the run name
  nextflow log <run_name> -f 'tag,workdir' -F 'process == "METHBAT" && status =~ /COMPLETED|CACHED/' |
    while read id wd; do cp "$wd/$id.5mC.bed.gz"* /shared/promethyl/pileups/; done
  ```

#### Resources

Set per process in `nextflow.config` (`withName:` blocks). The queue names (`prod_short`, `prod_med`) are site-specific — change them for your cluster.

| Process | CPUs | Memory | Time | Notes |
|---|---|---|---|---|
| `PILEUP` | `--threads` (4) | 24 GB × attempt | 2 h × attempt | MethBat is multi-threaded |
| `ISLANDS` | 1 | 24 GB × attempt | 1 h × attempt | Single-threaded; measured at ~95% of its 1 CPU and ~80% of its RAM (median), i.e. well sized |
| `COHORT` | 1 | 32 GB | 2 h | Single-threaded (per-island Python loop, no multiprocessing) — extra CPUs would sit idle |
| `REPORT` | 4 | 4 GB | 1 h | Runs in its own small conda environment |

`PILEUP` and `ISLANDS` retry up to twice on exit codes 137–140 (out of memory / time limit), multiplying memory and time by the attempt number. To size things for your own data, look at the Nextflow execution report (below) or run `nextflow log <run_name> -f 'process,tag,realtime,peak_rss,%cpu,%mem'`.

Nextflow also writes its own execution report (task timings and CPU/memory use per process) to `report.html` **in the directory you launch from**. That is a different file from the cohort report in `--outdir`; don't launch with `--outdir .` or the two will collide.

#### Sharing the report

`report.html` is a single self-contained file — jQuery and DataTables are inlined from `src/vendor/`, so it works offline and on networks that block public CDNs. To give people a link that never changes, pass `--report_dir` (or set `params.report_dir`): after every run the latest report is copied there, overwriting the previous one. Point it at a folder served by your intranet/web server, or at a shared drive.

The report covers the samples in that run's cohort YAML and the outlier statistics use the whole cohort as the reference, so keep **one growing cohort YAML** with every sample rather than a YAML per batch. With the shared pileup store only the new samples then run `PILEUP`. The report lists sample IDs, genes and per-sample methylation calls, so check who it is shared with.

### Shared install / running batches from elsewhere

To install promethyl once in a shared location and run batches from other directories (e.g. per-cohort working directories on an HPC), rather than checking out the repo per batch:

1. **Check out the repo once** at a shared, read-only-by-convention path, e.g. `/shared/tools/promethyl`.

2. **Set `PROMETHYL_HOME` and pre-build the conda environment there** (recommended on clusters where compute nodes lack channel/internet access):

   ```bash
   export PROMETHYL_HOME=/shared/tools/promethyl
   conda env create -f "$PROMETHYL_HOME/promethyl_environment.yml" -p "$PROMETHYL_HOME/envs/promethyl"
   ```

   `nextflow.config` reads `$PROMETHYL_HOME` at run time (via `System.getenv`), so as long as it's exported before `nextflow run`, the env at `$PROMETHYL_HOME/envs/promethyl` is picked up automatically — no `--conda_env` flag needed.

3. **Use the `bin/promethyl` wrapper** so batch directories don't need to know the full path to `main.nf`:

   ```bash
   export PATH="$PROMETHYL_HOME/bin:$PATH"
   export PROMETHYL_PILEUP_DIR=/shared/promethyl/pileups

   cd /data/cohorts/my-batch
   promethyl --samples cohort.yaml -profile slurm
   ```

   `promethyl` just runs `nextflow run "$PROMETHYL_HOME/main.nf" "$@"` (adding `-profile slurm` automatically on Linux unless you pass `-profile` yourself); Nextflow's `work/` directory and outputs still land in the current directory (the batch dir), only the pipeline code, the conda env and (with `PROMETHYL_PILEUP_DIR`) the pileups are shared. Put the `export` lines in a module file or shared shell profile so users don't set them by hand each time.

4. **Updating.** The wrapper always runs `$PROMETHYL_HOME/main.nf`, so changes committed in some other clone or branch have no effect until they are pulled into the install (`git -C "$PROMETHYL_HOME" pull`). To see which `main.nf` a run actually used, run `nextflow log` in its launch directory and read the `COMMAND` column.

### Per-sample scripts directly (`run_sample.py` + `run_cohort.py`)

These are the two scripts `main.nf` wraps under the hood (`ISLANDS` calls `run_sample.py`, `COHORT` calls `run_cohort.py`; `PILEUP` calls `ensure_methbat_output()` from `run_pbcpg.py`). Useful to run by hand for a single sample, for debugging outside Nextflow, or on a scheduler without a Nextflow setup (e.g. plain SLURM `sbatch` per sample).

```bash
# Phase 1 — once per sample
python src/run_sample.py \
    --id sample01 --bam /data/bams/sample01.bam \
    --methbat-dir /shared/promethyl/pileups \
    --annotation reference/CpGs_all_islands.bed \
    --output sample01.islands.tsv \
    --threads 10

# Phase 2 — once, across all samples' phase-1 output
python src/run_cohort.py \
    --samples sample01=sample01.islands.tsv sample02=sample02.islands.tsv \
    --annotation reference/CpGs_all_islands.bed \
    --dmr-bed reference/PMID-39090763-Table1-knownDMRs.bed \
    --min-cpg-sites 3 \
    --output cohort_methylation.tsv

# Report
python src/generate_report.py --input cohort_methylation.tsv --output report.html \
    --config cohort.yaml --panelapp-cache panelapp_cache.json --outliers-only
```

`methbat pileup` is skipped automatically for any sample whose `<id>.5mC.bed.gz` already exists in `--methbat-dir`, so reruns only reprocess new samples (the BAM path must still exist). `run_cohort.py` also takes `--sample-meta sample01=WB=female ...` for tissue/sex matching, and `--dmr-bed` / `--min-cpg-sites` (see [below](#known-dmr-panelapp-gene-and-html-report-annotation-optional)).

### Trio mode and `main.py` (not yet ported)

`src/main.py` (trio mode with `--proband/--father/--mother`, and a single-process cohort mode with `--config`) and the wrappers that call it (`run_pipeline.sh`, `promethyl.sh`) have **not been ported to the MethBat workflow on this branch**: they still pass the modkit-era `--modkit-dir` / `--include-bed` / `--ref` arguments, and `main.py` currently fails with a syntax error. Use Nextflow or the per-sample scripts above for cohorts. The trio statistics code (`merge_trio.py`, `statistics.py`) is still in the repo.

## Pipeline overview

1. **`run_pbcpg.py`** — runs `methbat pileup` per sample (skipped if the pileup exists), then loads it and extracts the per-site Total and haplotype (Hap1/Hap2) counts
2. **`read_pbcpg.py`** — parses the MethBat pileup BED; coverage and `Total`-row filters
3. **`CpG_meth.py`** — aggregates site-level calls to CpG islands (and, with `--dmr-bed`, to known DMRs) and annotates with overlapping genes/promoters
4. **`run_sample.py`** — phase 1 driver for one sample (what `ISLANDS` runs)
5. **`cohort.py`** — builds the cross-sample matrix, detects per-sample outliers by z-score, and tests haplotype-vs-haplotype methylation (ASM)
6. **`run_cohort.py`** — phase 2 driver across all samples (what `COHORT` runs)
7. **`annotate.py`** — attaches gene/promoter annotation to results, and (optional) known-DMR annotation via `--dmr-bed`
8. **`merge_trio.py`** / **`statistics.py`** — trio-mode merging and significance testing (Fisher's exact / chi-squared) with Benjamini–Hochberg FDR correction; see [Trio mode](#trio-mode-and-mainpy-not-yet-ported)
9. **`panelapp.py`** — (optional) annotates genes against PanelApp panel membership/confidence, locally cached
10. **`generate_report.py`** — renders a cohort TSV as a sortable/searchable HTML report with jQuery/DataTables inlined from `src/vendor/` (run automatically as the `REPORT` step under Nextflow)

## Key CLI options

| Flag | Description | Default | Script |
|---|---|---|---|
| `--min-coverage` | Minimum read coverage per CpG site | `10` | `run_sample.py` |
| `--min-hap-coverage` | Minimum reads on **each** haplotype at a CpG (sample step), and summed over an island (ASM test) | `5` | `run_sample.py`, `run_cohort.py` |
| `--min-delta` | Minimum absolute methylation difference from the group/cohort mean | `0.3` | `run_cohort.py` |
| `--z-threshold` | Z-score threshold for outlier calling | `2.0` | `run_cohort.py` |
| `--min-cpg-sites` | Minimum CG positions backing a sample's own island call for it to be outlier-eligible (see [below](#known-dmr-panelapp-gene-and-html-report-annotation-optional)) | `1` (no-op) | `run_cohort.py` |
| `--min-asm-delta` | Minimum \|hap2 − hap1\| methylation difference for the ASM flag | `0.3` | `run_cohort.py` |
| `--asm-fdr` | BH-adjusted p-value threshold for the ASM flag (per sample) | `0.05` | `run_cohort.py` |
| `--dmr-bed` | Known-DMR reference BED; tags overlapping islands with `dmr_name`/`disorder` | — | `run_sample.py`, `run_cohort.py` |
| `--sample-meta` | `id=tissue=sex` triples for tissue/sex-matched comparison groups | — | `run_cohort.py` |
| `--threads` | Threads for `methbat pileup` | `10` (`4` under Nextflow) | `run_sample.py` |

## Output

Cohort mode (`main.nf`, or `run_sample.py` + `run_cohort.py`) writes long-form output: one row per (CpG island, sample), sorted by `chrom`, `start`, `end`, `sample`. Locus and island-level columns repeat across each island's sample rows; per-sample metrics are plain columns.

### Output columns

Cohort TSV (`cohort_methylation.tsv`):

| Column | Description |
|---|---|
| `chrom`, `start`, `end` | CpG island coordinates (hg38). For known-DMR rows, the DMR's own boundaries |
| `cpg_island` | CpG island name from the annotation BED (the DMR name on known-DMR rows). Not unique across islands — use the coordinates |
| `is_dmr_region` | `True` for rows aggregated on a known DMR's exact boundaries (only with `--dmr-bed`); `False` for ordinary CpG islands |
| `n_samples_covered` | Number of samples with data at this island after the coverage filter |
| `n_outliers` | Number of samples flagged as outliers at this island |
| `any_outlier` | `True` if `n_outliers` > 0 |
| `gene` | Gene symbol(s) whose promoter overlaps the island (`;`-joined). Blank for islands with no promoter (`CpGs_all_islands.bed`) |
| `transcript` | Transcript ID(s) for the overlapping promoter(s) (`;`-joined) |
| `gene_id` | Ensembl gene ID(s) (`;`-joined) |
| `dmr_name`, `disorder` | Known DMR(s) overlapping the island and the associated disorder(s) (`;`-joined, positionally paired). Only with `--dmr-bed` |
| `cohort_mean`, `cohort_std`, `cohort_median` | Mean / SD / median of `mod_score` across all samples at this island. Only when no tissue/sex metadata is supplied |
| `sample` | Sample ID for this row |
| `mod_score` | Island methylation fraction (0–1) for this sample: `mod_count / (mod_count + unmod_count)` |
| `mod_count`, `unmod_count` | Methylated and unmethylated read counts summed over the island's CpG sites that passed `--min-coverage` |
| `coverage` | Mean per-site read coverage across the island's surviving CpG sites |
| `n_cpg_sites` | Number of individual CG positions summed into this island call. Low values mean a call rests on very few sites — see `--min-cpg-sites` |
| `group_mean` | Mean `mod_score` of this sample's comparison group at this island (the other samples, matched on tissue and, on chrX, sex). Only with tissue/sex metadata |
| `group_n` | Number of comparison-group samples with data at this island. Check before trusting a call from a small group. Only with tissue/sex metadata |
| `delta` | `mod_score` minus the group (or cohort) mean |
| `zscore` | `delta` divided by the group (or cohort) standard deviation |
| `outlier` | `True` if `abs(zscore)` ≥ `--z-threshold` **and** `abs(delta)` ≥ `--min-delta` **and** `n_cpg_sites` ≥ `--min-cpg-sites` |
| `pval` | Chi-squared test (no continuity correction) of this sample's `mod_count`/`unmod_count` against the pooled counts of its comparison group. `NaN` when no eligible comparison group exists (not tested, rather than not significant) |
| `padj` | Benjamini–Hochberg adjusted `pval`, corrected across all tested islands for that sample |
| `n_hap_sites` | CpG sites in the island with ≥ `--min-hap-coverage` reads on **both** haplotypes. Absent or empty when the BAM is not haplotagged |
| `hap1_mod_count`, `hap1_unmod_count`, `hap2_mod_count`, `hap2_unmod_count` | Methylated / unmethylated read counts per haplotype, summed over those paired sites. `NaN` when there are none |
| `hap1_mod_score`, `hap2_mod_score` | Methylated fraction on each haplotype. `NaN` unless both haplotypes have ≥ `--min-hap-coverage` reads summed over the island |
| `asm_delta` | `hap2_mod_score` − `hap1_mod_score`. The sign is arbitrary: hap1/hap2 are labelled per phase block, not by parent |
| `asm_pval` | Chi-squared test (no continuity correction) of hap1 vs hap2 counts, falling back to Fisher's exact when any expected cell count is < 5 |
| `asm_padj` | Benjamini–Hochberg adjusted `asm_pval`, corrected across the islands tested in that sample |
| `asm_flag` | `True` if `asm_padj` < `--asm-fdr` **and** `abs(asm_delta)` ≥ `--min-asm-delta`. Untested islands are `False` |

`outlier` is called from `zscore`, `delta` and `n_cpg_sites` only — `pval`/`padj` are reported alongside but are not part of the call. ASM is a separate within-sample test and does not affect `outlier`.

### HTML report example

`generate_report.py` (run automatically as the last Nextflow step) turns the cohort TSV into a single sortable/searchable HTML file with three tabs — **Results**, **Run configuration** (run details; shows the cohort YAML when `--config` is passed to `generate_report.py`) and **Column descriptions**:

![Example promethyl HTML report](docs/example_report.png)

*Rendered from simulated data (see [`docs/example_cohort_methylation.tsv`](docs/example_cohort_methylation.tsv)); the screenshot predates the MethBat-era columns.*

Report columns are the cohort TSV columns above, with these differences:

- `sample`, `chrom`, `start`, `end`, `gene`, `cpg_island`, `dmr_name`, `gene_id` are shown first, followed by the remaining columns in TSV order.
- `transcript` is dropped (`gene_id` covers it) and `disorder` is folded into the `dmr_name` cell rather than shown as its own column.
- `gene` cells are tagged with each gene's PanelApp panels, coloured by confidence: **Green** (established), **Amber** (moderate evidence), **Red** (limited evidence). No tag means the gene isn't in PanelApp.
- `dmr_name` cells show the known DMR (purple) and its associated disorder (pink).
- Outlier rows are shaded. `coverage`, `mod_score`, `group_mean`, `delta` and `zscore` are shown to 2 decimal places and `pval`/`padj` to 2 significant figures; hover a cell for the full value.
- Every column has a filter box; numeric columns accept comparisons such as `>=0.3`, `abs>=0.3` (either sign) or `<0.01`. A panel dropdown and clickable panel summary filter rows by PanelApp panel, and **Clear filters** resets everything.

The report is fully self-contained: jQuery 3.7.1 and DataTables 1.13.8 are inlined from `src/vendor/` (see [`src/vendor/NOTICE.md`](src/vendor/NOTICE.md) for versions and licences), so it opens without internet access.

## Known DMR, PanelApp gene, and HTML report annotation (optional)

Three optional add-ons, independent of each other and of the core pipeline — skip whichever you don't need.

**Known DMR tagging.** `reference/PMID-39090763-Table1-knownDMRs.bed` (chrom, start, end, dmr_name, disorder; ships with a header row) is a curated list of imprinted/disease-associated DMRs. Set `dmr_bed:` in the cohort YAML, or pass `--dmr-bed` to `run_sample.py` / `run_cohort.py`, to tag any island overlapping one — an island can overlap more than one DMR, in which case `dmr_name` and `disorder` are `;`-joined and stay positionally paired (i.e. `dmr_name.split(';')[i]` always corresponds to `disorder.split(';')[i]`, empty string where a DMR has no listed disorder). Because the MethBat pileup is genome-wide, the DMRs' full extent is always covered.

**PanelApp gene annotation.** `src/panelapp.py` annotates gene symbols against [PanelApp Australia](https://panelapp-aus.org)'s panel membership and confidence level (Green/Amber/Red), for the HTML report's gene tags. Populate the local cache once with a full bulk download, rather than one live request per gene:

```bash
python src/panelapp.py --cache panelapp_cache.json
```

Re-run occasionally (e.g. monthly) to pick up PanelApp updates — not needed on every pipeline run once populated. Reference it as `panelapp_cache:` in the cohort YAML so the report seeds from it.

**HTML report.** `src/generate_report.py` renders a cohort TSV as a single sortable/searchable/filterable HTML file, with gene cells tagged by PanelApp confidence and DMR/disorder where applicable:

```bash
python src/generate_report.py \
    --input cohort_methylation.tsv \
    --output report.html \
    --config cohort.yaml \
    --panelapp-cache panelapp_cache.json \
    --outliers-only
```

`--outliers-only` restricts the report to rows where `outlier`/`any_outlier` is `TRUE`; omit it to include every row. `--config` embeds the cohort YAML in the **Run configuration** tab, and `--shade-all` shades hyper/hypomethylated state on every row rather than only outlier rows.

## Notes

- Outputs, BAMs, and TSV files are git-ignored — regenerate them locally rather than committing.
- `*.bed` is also git-ignored by default (it's meant to catch pipeline-output BEDs), but the curated reference files under `reference/` (`CPGIslands.bed`, `CpGs_with_promoters.bed`, `CpGs_all_islands.bed`, `PMID-39090763-Table1-knownDMRs.bed`, etc.) are deliberately force-added past that rule and are tracked. If you add a new reference `.bed` file, it needs `git add -f` explicitly or it will silently stay untracked. The `CPGIslandsBED3*.bed` files are only used by the old modkit-era wrappers (`--include-bed`); the Nextflow workflow doesn't use them.
- BAMs, the shared pileup store and the GENCODE GTF are expected to live outside the repo.
