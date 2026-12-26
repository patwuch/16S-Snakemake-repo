# PacBio full-length 16S (PLATFORM: 'PacBio'): CCS reads to table-dada2.qza.
# Everything from table-dada2.qza onward is in rules/feature_table.smk.

rule PacBio_import:
    input:
        manifest = STUDY_DIR / "manifest.tsv",
        make_dirs_marker = STUDY_DIR / ".dirs_created"
    output:
        demux_qza = QIIME_DIR / "demux.qza"
    container:
        QIIME_CONTAINER
    resources:
        mem_mb = 2000
    message:
        "[QIIME] Demultiplexed TGS sequences found. Importing as QIIME Artifact..."
    log:
        STUDY_DIR / "logs/PacBio_import.log"
    shell:
        """
        exec > {log} 2>&1
        qiime tools import \
            --type 'SampleData[SequencesWithQuality]' \
            --input-format SingleEndFastqManifestPhred33V2 \
            --input-path {input.manifest} \
            --output-path {output.demux_qza}
        echo "[QIIME] TGS Circular consensus sequences leaves no adapter. Skipping cutadapt..."
        echo "[INFO] TGS Circular consensus sequences do not need to be truncated, setting trim length to 0."
        """

rule PacBio_summarize_demux:
    input:
        demux_qza = QIIME_DIR / "demux.qza"
    output:
        demux_quality_qzv = QIIME_DIR / "demux-quality.qzv"
    container:
        QIIME_CONTAINER
    resources:
        mem_mb = 4000
    message:
        "[QIIME] Generating summary of demultiplexed PacBio sequences..."
    log:
        STUDY_DIR / "logs/PacBio_summarize_demux.log"
    shell:
        """
        exec > {log} 2>&1
        qiime demux summarize \
            --i-data {input.demux_qza} \
            --o-visualization {output.demux_quality_qzv}
        """


# Circular consensus does not need to be truncated so set length to 0
rule PacBio_dada2:
    input:
        demux_qza = QIIME_DIR / "demux.qza"
    output:
        table = QIIME_DIR / BASE_TABLE,
        repseqs = QIIME_DIR / BASE_REP,
        stats = QIIME_DIR / DADA2_STATS,
        base_transition = QIIME_DIR / "base-transition-stats-dada2.qza"
    threads: n_threads
    container:
        QIIME_CONTAINER
    # runtime: observed 44min (tisha260707) to >60min (hu260708, timed out
    # under the old shared 60min profile default) for CCS denoising -- real
    # per-project variance, so scale with retry attempt rather than picking
    # one fixed number that has to cover every future project's dataset size.
    resources:
        mem_mb = 16000,
        runtime = lambda wildcards, attempt: 240 * attempt
    message:
        "[QIIME] Running DADA2 denoising for PacBio CCS data..."
    log:
        STUDY_DIR / "logs/PacBio_dada2.log"
    shell:
        """
        exec > {log} 2>&1
        qiime dada2 denoise-ccs \
            --i-demultiplexed-seqs {input.demux_qza} \
            --p-front AGAGTTTGATCMTGGCTCAG \
            --o-table {output.table} \
            --o-representative-sequences {output.repseqs} \
            --o-denoising-stats {output.stats} \
            --o-base-transition-stats {output.base_transition} \
            --p-n-threads {threads} \
            --p-trunc-len 0
        """
