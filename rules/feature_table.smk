# Platform-neutral steps, run for every PLATFORM. Each platform's rules file
# (NGS.smk, PacBio.smk, ONT.smk) ends by writing table-dada2.qza,
# rep-seqs-dada2.qza and dada2-stats.qza; filter_table_to_metadata (Snakefile)
# turns those into table-analysis.qza / rep-seqs-analysis.qza; the rules here
# summarise, rarefy and export them.

rule visualise_dada2_outputs:
    input:
        table = QIIME_DIR / BASE_TABLE,
        repseqs = QIIME_DIR / BASE_REP,
        stats = QIIME_DIR / DADA2_STATS
    output:
        table_qzv = QIIME_DIR / BASE_TABLE_QZV,
        repseqs_qzv = QIIME_DIR / BASE_REP_QZV,
        stats_qzv = QIIME_DIR / DADA2_STATS_QZV
    container:
        QIIME_CONTAINER
    resources:
        mem_mb = 4000
    message:
        "[QIIME] Generating visualizations of DADA2 outputs..."
    log:
        STUDY_DIR / "logs/visualise_dada2_outputs.log"
    shell:
        """
        exec > {log} 2>&1
        qiime feature-table summarize \
            --i-table {input.table} \
            --o-visualization {output.table_qzv}

        qiime feature-table tabulate-seqs \
            --i-data {input.repseqs} \
            --o-visualization {output.repseqs_qzv}

        qiime metadata tabulate \
            --m-input-file {input.stats} \
            --o-visualization {output.stats_qzv}
        """

rule export_table_summary:
    input:
        table_qza = QIIME_DIR / "table-analysis.qza"
    output:
        summary_tsv = QIIME_DIR / "table-summary/feature-table.tsv",
        sentinel = QIIME_DIR / "table-summary/.export_complete"
    params:
        outdir = QIIME_DIR / "table-summary"
    container:
        QIIME_CONTAINER
    resources:
        mem_mb = 2000
    message:
        "[QIIME] Exporting table summary..."
    log:
        STUDY_DIR / "logs/export_table_summary.log"
    shell:
        """
        exec > {log} 2>&1
        mkdir -p {params.outdir}
        qiime tools export \
            --input-path {input.table_qza} \
            --output-path {params.outdir}
        biom convert \
            -i {params.outdir}/feature-table.biom \
            -o {output.summary_tsv} \
            --to-tsv
        touch {output.sentinel}
        """

rule generate_rarefy_depth:
    input:
        sentinel = QIIME_DIR / "table-summary/.export_complete",
        summary_tsv = QIIME_DIR / "table-summary/feature-table.tsv"
    output:
        rarefy_csv = TABLES_DIR / "rarefy_depth.csv"
    params:
        percentile = rarefy_depth_percentile
    container:
        QIIME_CONTAINER
    resources:
        mem_mb = 2000
    message:
        "[PYTHON] Reading non-phylogenetic rarefaction depth from QIIME summary..."
    log:
        STUDY_DIR / "logs/generate_rarefy_depth.log"
    shell:
        """
        exec > {log} 2>&1
        python - << EOF
import pandas as pd
import numpy as np
summary_file = "{input.summary_tsv}"
out_file = "{output.rarefy_csv}"
percentile = {params.percentile}

df = pd.read_csv(summary_file, skiprows=1, sep='\t', index_col=0)
sample_sums = df.sum(axis=0)  # sum across features for each sample
if percentile == 0:
    depth = int(sample_sums.min())
else:
    depth = int(np.percentile(sample_sums, percentile))
pd.DataFrame([{{"rarefaction_depth": depth}}]).to_csv(out_file, index=False)
EOF
        """

rule make_rarefied_version:
    input:
        table = QIIME_DIR / "table-analysis.qza",
        rarefy_csv = TABLES_DIR / "rarefy_depth.csv"
    output:
        rarefied_table = QIIME_DIR / "table-analysis-rarefied.qza"
    # depth is read from the CSV in the shell, not via params: params are
    # evaluated when Snakemake plans the run, before the CSV exists, so a
    # resumed run would see "params changed" and redo this and everything
    # downstream.
    container:
        QIIME_CONTAINER
    resources:
        mem_mb = 4000
    message:
        "[QIIME] Generating rarefied feature table for non-phylogenetic diversity metrics..."
    log:
        STUDY_DIR / "logs/make_rarefied_version.log"
    shell:
        """
        exec > {log} 2>&1
        depth=$(tail -n 1 {input.rarefy_csv})
        [[ "$depth" =~ ^[0-9]+$ ]] || {{ echo "No numeric rarefaction depth in {input.rarefy_csv}" >&2; exit 1; }}
        qiime feature-table rarefy \
            --i-table {input.table} \
            --p-sampling-depth "$depth" \
            --o-rarefied-table {output.rarefied_table}
        """


rule export_table_to_biom:
    input:
        table_qza = QIIME_DIR / "table-analysis.qza"
    output:
        table_biom = TABLES_DIR / "study-seqs.biom"
    container:
        QIIME_CONTAINER
    resources:
        mem_mb = 2000
    message:
        "[QIIME] Exporting feature table to BIOM format..."
    log:
        STUDY_DIR / "logs/export_table_to_biom.log"
    shell:
        """
        exec > {log} 2>&1
        qiime tools export \
            --input-path {input.table_qza} \
            --output-path exported_table_temp
        mv exported_table_temp/feature-table.biom {output.table_biom}
        rm -r exported_table_temp
        """

rule export_rep_seqs_to_fna:
    input:
        rep_seqs_qza = QIIME_DIR / "rep-seqs-analysis.qza"
    output:
        rep_seqs_fna = TABLES_DIR / "study-seqs.fna"
    container:
        QIIME_CONTAINER
    resources:
        mem_mb = 2000
    message:
        "[QIIME] Exporting representative sequences to FASTA..."
    log:
        STUDY_DIR / "logs/export_rep_seqs_to_fna.log"
    shell:
        """
        exec > {log} 2>&1
        qiime tools export \
            --input-path {input.rep_seqs_qza} \
            --output-path exported_seqs_temp
        mv exported_seqs_temp/dna-sequences.fasta {output.rep_seqs_fna}
        rm -r exported_seqs_temp
        """
