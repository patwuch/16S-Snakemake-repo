
rule NGS_import:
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
        "[QIIME] Demultiplexed NGS sequences found. Importing as QIIME Artifact..."
    log:
        STUDY_DIR / "logs/NGS_import.log"
    shell:
        """
        exec > {log} 2>&1
        qiime tools import \
            --type 'SampleData[PairedEndSequencesWithQuality]' \
            --input-format PairedEndFastqManifestPhred33V2 \
            --input-path {input.manifest} \
            --output-path {output.demux_qza}
        """

rule NGS_cutadapt:
    input:
        demux_qza = QIIME_DIR / "demux.qza"
    output:
        trimmed_qza = QIIME_DIR / "trimmed-demux.qza"
    container:
        QIIME_CONTAINER
    threads: n_threads
    resources:
        mem_mb = 8000
    params:
        error_rate = cutadapt_error_rate
    message:
        "[QIIME] Trimming primers using cutadapt..."
    log:
        STUDY_DIR / "logs/NGS_cutadapt.log"
    shell:
        """
        exec > {log} 2>&1
        qiime cutadapt trim-paired \
            --i-demultiplexed-sequences {input.demux_qza} \
            --p-cores {threads} \
            --p-error-rate {params.error_rate} \
            --p-front-f TCGTCGGCAGCGTCAGATGTGTATAAGAGACAGCCTACGGGNGGCWGCAG \
            --p-front-r GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAGGACTACHVGGGTATCTAATCC \
            --o-trimmed-sequences {output.trimmed_qza}
        """

rule NGS_summarize_trimmed_demux:
    input:
        trimmed_qza = QIIME_DIR / "trimmed-demux.qza"
    output:
        trimmed_quality_qzv = QIIME_DIR / "trimmed-quality.qzv"
    container:
        QIIME_CONTAINER
    resources:
        mem_mb = 4000
    message:
        "[QIIME] Generating summary of trimmed demultiplexed NGS sequences..."
    log:
        STUDY_DIR / "logs/NGS_summarize_trimmed_demux.log"
    shell:
        """
        exec > {log} 2>&1
        qiime demux summarize \
            --i-data {input.trimmed_qza} \
            --o-visualization {output.trimmed_quality_qzv}
        """

rule NGS_export_trimmed_quality:
    input:
        trimmed_quality_qzv = QIIME_DIR / "trimmed-quality.qzv"
    output:
        sentinel = QIIME_DIR / "trimmed-quality-tsv/.export_complete"  # Add this!
    container:
        QIIME_CONTAINER
    resources:
        mem_mb = 2000
    params:
        quality_tsv_dir = QIIME_DIR / "trimmed-quality-tsv"
    message:
        "[QIIME] Exporting NGS quality summary TSV to determine truncation length..."
    log:
        STUDY_DIR / "logs/NGS_export_trimmed_quality.log"
    shell:
        """
        exec > {log} 2>&1
        mkdir -p {params.quality_tsv_dir}
        qiime tools export \
            --input-path {input.trimmed_quality_qzv} \
            --output-path {params.quality_tsv_dir}
        touch {output.sentinel}
        """

rule NGS_generate_trunc_len:
    input:
        sentinel = QIIME_DIR / "trimmed-quality-tsv/.export_complete"
    output:
        trunc_len_csv = TABLES_DIR / "trunc_len.csv"
    container:
        QIIME_CONTAINER
    resources:
        mem_mb = 2000
    params:
        quality_tsv_dir = QIIME_DIR / "trimmed-quality-tsv",
        q_threshold = trunc_len_q_threshold
    message:
        "[QIIME] Generating NGS truncation length based on quality summary..."
    log:
        STUDY_DIR / "logs/NGS_generate_trunc_len.log"
    shell:
        """
        exec > {log} 2>&1
        python scripts/generate_trunc_length.py \
            {params.quality_tsv_dir}/data.jsonp \
            {output.trunc_len_csv} {params.q_threshold}
        """



rule NGS_dada2:
    input:
        trimmed_qza = QIIME_DIR / "trimmed-demux.qza",
        trunc_len_csv = TABLES_DIR / "trunc_len.csv"
    output:
        table = QIIME_DIR / BASE_TABLE,
        rep_seqs = QIIME_DIR / BASE_REP,
        stats = QIIME_DIR / DADA2_STATS,
        base_transition = QIIME_DIR / "base-transition-stats-dada2.qza"
    # trunc lengths are read from trunc_len.csv in the shell, not via params:
    # params are evaluated when Snakemake plans the run, before the CSV
    # exists, so they were recorded as 0 and every resumed run saw "params
    # changed" and redid DADA2 and everything downstream.
    params:
        trim_left_f = dada2_trim_left_f,
        trim_left_r = dada2_trim_left_r
    threads: n_threads
    container:
        QIIME_CONTAINER
    # runtime: mirrors PacBio_dada2's reasoning -- scale with retry attempt
    # rather than a fixed guess, since actual denoising time varies by
    # project dataset size (see PacBio_dada2 for the observed range).
    resources:
        mem_mb = 16000,
        runtime = lambda wildcards, attempt: 240 * attempt
    message:
        "[QIIME] Running DADA2 denoising for NGS data..."
    log:
        STUDY_DIR / "logs/NGS_dada2.log"
    shell:
        """
        exec > {log} 2>&1
        IFS=, read -r trunc_f trunc_r <<< "$(tail -n 1 {input.trunc_len_csv})"
        [[ "$trunc_f" =~ ^[0-9]+$ && "$trunc_r" =~ ^[0-9]+$ ]] || {{ echo "No numeric trunc lengths in {input.trunc_len_csv}" >&2; exit 1; }}
        qiime dada2 denoise-paired \
            --i-demultiplexed-seqs {input.trimmed_qza} \
            --p-trim-left-f {params.trim_left_f} \
            --p-trim-left-r {params.trim_left_r} \
            --p-trunc-len-f "$trunc_f" \
            --p-trunc-len-r "$trunc_r" \
            --o-table {output.table} \
            --o-representative-sequences {output.rep_seqs} \
            --o-denoising-stats {output.stats} \
            --o-base-transition-stats {output.base_transition} \
            --p-n-threads {threads}
        """

