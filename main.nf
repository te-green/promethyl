#!/usr/bin/env nextflow
/*
 * promethyl cohort pipeline
 *
 * Phase 1a (PILEUP,  parallel per sample): MethBat pileup. Depends only on the BAM, so changing the
 *                                          annotation / DMR set / thresholds never invalidates it.
 *                                          Pileups are kept in ONE directory (--pileup_dir) shared by
 *                                          every run: samples already there (and not older than their
 *                                          BAM) are skipped, new ones are computed and published there.
 * Phase 1b (ISLANDS, parallel per sample): aggregate the pileup to CpG islands (cheap; reruns when the
 *                                          annotation changes).
 * Phase 2  (COHORT, single process):       cross-sample outlier analysis.
 * Phase 3  (REPORT, single process):       render cohort TSV as a self-contained HTML report
 *                                          (jQuery/DataTables inlined from src/vendor/). Optionally also
 *                                          copied to a fixed --report_dir so its link never changes.
 */

nextflow.enable.dsl = 2

params.samples = null
// YAML: samples, annotation, min_coverage, min_delta,
// z_threshold, dmr_bed, min_cpg_sites, panelapp_cache
params.outdir  = "results"
params.threads = 4

// Central store for MethBat pileups (<sample_id>.5mC.bed.gz + .tbi), shared by all runs. PILEUP
// publishes new pileups here and any sample already present is reused instead of recomputed (unless
// its BAM is newer than the pileup -- then it is redone and overwritten). Point every run at the same
// place with --pileup_dir, or set PROMETHYL_PILEUP_DIR once (e.g. next to PROMETHYL_HOME).
// Default (neither set): <outdir>/methbat, i.e. one store per run directory.
params.pileup_dir = System.getenv('PROMETHYL_PILEUP_DIR') ?: "${params.outdir}/methbat"

// Optional: a fixed directory that always holds the latest report.html (overwritten every run), so one
// static link / path can be shared. Unset = report.html only goes to <outdir>.
params.report_dir = null

if (!params.samples) { error "Provide --samples cohort.yaml" }

// methbat pileup requires the BAM to already be indexed. Nextflow only stages files
// declared as process inputs into the task work dir, so the .bai/.csi sitting next
// to the BAM on the shared filesystem must be located and passed through explicitly.
def findBamIndex(bamPath) {
    def candidates = [bamPath + '.bai', bamPath + '.csi',
                       bamPath.replaceAll(/\.bam$/, '.bai'), bamPath.replaceAll(/\.bam$/, '.csi')]
    def found = candidates.collect { c -> file(c) }.find { f -> f.exists() }
    found ?: error("No BAM index (.bai/.csi) found for ${bamPath} -- run `samtools index ${bamPath}`")
}

// The stored pileup for a sample, or null if it has to be (re)computed: missing, empty, or older
// than the BAM (e.g. the sample was re-sequenced / re-aligned under the same ID).
def existingPileup(sampleId, bamPath) {
    def p = file("${params.pileup_dir}/${sampleId}.5mC.bed.gz")
    (p.exists() && p.size() > 0 && p.lastModified() >= bamPath.lastModified()) ? p : null
}

process PILEUP {
    tag "$sample_id"

    publishDir params.pileup_dir,
        mode: 'copy',
        pattern: "*.5mC.bed.gz*"

    cpus params.threads

    input:
    tuple val(sample_id), path(bam), path(bam_index)
    val pileup_min_cov

    output:
    tuple val(sample_id), path("${sample_id}.5mC.bed.gz"), emit: pileup
    path "*.5mC.bed.gz.tbi"
    path "*.summary.json"

    // Reuses run_pbcpg.ensure_methbat_output() so the methbat command line stays defined in one place.
    script:
    """
    python3 -c "from pathlib import Path; from run_pbcpg import ensure_methbat_output as ensure; r = ensure('${sample_id}', Path('${bam}'), Path('.'), threads=${task.cpus}, min_coverage=${pileup_min_cov}, min_hap_coverage=5); raise SystemExit(0 if r else 1)"
    """
}


process ISLANDS {
    tag "$sample_id"

    input:
    tuple val(sample_id), path(bam), path(bam_index), path(pileup)
    path annotation
    path dmr_bed
    val min_coverage

    output:
    tuple val(sample_id), path("${sample_id}.islands.tsv"), emit: islands

    // run_sample.py skips methbat when <id>.5mC.bed.gz already exists in --methbat-dir (here the
    // task dir, where the staged pileup sits), so this only does the island aggregation.
    script:
    """
    run_sample.py \
        --id ${sample_id} \
        --bam ${bam} \
        --methbat-dir . \
        --annotation ${annotation} \
        --output ${sample_id}.islands.tsv \
        --min-coverage ${min_coverage} \
        ${dmr_bed.name != 'NO_DMR' ? "--dmr-bed ${dmr_bed}" : ""}
    """
}


process COHORT {
    publishDir params.outdir, mode: 'copy'

    input:
    val sample_args
    val sample_meta_args
    path annotation
    val min_delta
    val z_threshold
    path dmr_bed
    val min_cpg_sites

    output:
    path "cohort_methylation.tsv"

    script:
    def sample_meta_opt = sample_meta_args ? "--sample-meta ${sample_meta_args.join(' ')}" : ""
    def dmr_bed_opt      = dmr_bed.name != 'NO_DMR' ? "--dmr-bed ${dmr_bed}" : ""
    """
    run_cohort.py \
        --samples ${sample_args.join(' ')} \
        ${sample_meta_opt} \
        --annotation ${annotation} \
        --output cohort_methylation.tsv \
        --min-delta ${min_delta} \
        --z-threshold ${z_threshold} \
        --min-cpg-sites ${min_cpg_sites} \
        ${dmr_bed_opt}
    """
}

process REPORT {
    publishDir params.outdir, mode: 'copy'
    // Stable location for the latest report: overwritten each run; only when --report_dir is set.
    publishDir params.report_dir ?: params.outdir, mode: 'copy', pattern: 'report.html',
        enabled: params.report_dir as boolean

    input:
    path cohort_tsv
    path panelapp_cache, stageAs: 'seed_cache.json'
    val has_panelapp_cache
    path report_script
    path panelapp_script
    path vendor_dir   // src/vendor: jQuery + DataTables inlined into report.html (staged as ./vendor)

    output:
    path "report.html"
    path "panelapp_cache.json"

    script:
    // has_panelapp_cache is computed in the workflow block, against the *original* file
    // object -- not checked here via panelapp_cache.name, because inside `script:` that
    // variable refers to the staged/renamed local copy (always 'seed_cache.json' thanks to
    // stageAs below), which would make this check always true regardless of what was
    // actually passed in.
    //
    // report_script/panelapp_script are declared as real path inputs (not just referenced
    // via ${projectDir}) so their *contents* are part of this task's cache hash -- Nextflow
    // only hashes the literal script: block text plus its declared inputs, so a path merely
    // interpolated into a shell command (as this used to be) is invisible to -resume: editing
    // generate_report.py previously never invalidated the cache at all. Staged under their
    // own basenames (default stageAs) so `from panelapp import ...` inside generate_report.py
    // still resolves via same-directory sys.path, same as when it ran from the repo directly.
    """
    ${has_panelapp_cache ? "cp seed_cache.json panelapp_cache.json" : "echo '{}' > panelapp_cache.json"}
    python3 ${report_script} \
        --input ${cohort_tsv} \
        --output report.html \
        --panelapp-cache panelapp_cache.json \
        --outliers-only
    """
}


workflow {
    cfg = new org.yaml.snakeyaml.Yaml().load(file(params.samples).text)

    if (!cfg.annotation) {
        error "Provide 'annotation' in ${params.samples}"
    }

    annotation = file(cfg.annotation)

    min_coverage = cfg.min_coverage ?: 10
    min_delta = cfg.min_delta ?: 0.3
    z_threshold = cfg.z_threshold ?: 2.0

    dmr_bed = cfg.dmr_bed ? file(cfg.dmr_bed) : file('NO_DMR')
    min_cpg_sites = cfg.min_cpg_sites ?: 1

    panelapp_cache = (
        cfg.panelapp_cache &&
        file(cfg.panelapp_cache).exists()
    ) ? file(cfg.panelapp_cache) : file('NO_CACHE')

    has_panelapp_cache = panelapp_cache.name != 'NO_CACHE'

    samples_ch = Channel
        .fromList(cfg.samples)
        .map { s ->
            tuple(s.id, file(s.bam), findBamIndex(s.bam))
        }

    // methbat's own --min-coverage is min(min_coverage, 5), so raising min_coverage above 5 doesn't
    // change the pileup (and, passed this way, doesn't invalidate its -resume cache either).
    pileup_min_cov = Math.min(min_coverage as int, 5)

    have_pileup = samples_ch
        .filter { id, bam, idx -> existingPileup(id, bam) != null }
        .map    { id, bam, idx -> tuple(id, existingPileup(id, bam)) }
    need_pileup = samples_ch
        .filter { id, bam, idx -> existingPileup(id, bam) == null }

    PILEUP(need_pileup, pileup_min_cov)

    ISLANDS(
        samples_ch.join(have_pileup.mix(PILEUP.out.pileup)),
        annotation,
        dmr_bed,
        min_coverage
    )

    sample_args = ISLANDS.out.islands
        .map { id, tsv -> "${id}=${tsv}" }
        .collect()

    def hasSampleMeta = cfg.samples.any {
        s -> s.tissue || s.sex
    }

    sample_meta_args = hasSampleMeta
        ? cfg.samples.collect {
            s -> "${s.id}=${s.tissue ?: 'NA'}=${s.sex ?: 'NA'}"
        }
        : []

    COHORT(
        sample_args,
        sample_meta_args,
        annotation,
        min_delta,
        z_threshold,
        dmr_bed,
        min_cpg_sites
    )

    REPORT(
        COHORT.out,
        panelapp_cache,
        has_panelapp_cache,
        file("${projectDir}/src/generate_report.py"),
        file("${projectDir}/src/panelapp.py"),
        file("${projectDir}/src/vendor")
    )
}

