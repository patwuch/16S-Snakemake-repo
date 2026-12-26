# ONT full-length 16S (PLATFORM: 'ONT').
#
# Shape:
#   raw_data/<sample>/*.fastq[.gz]   (MinKNOW "pass" chunks, already basecalled
#                                     and demultiplexed; one folder per sample)
#     ont_inventory      provenance + integrity per file; fails on corrupt files,
#                        malformed headers, duplicate read IDs        [WORKING]
#     ont_merge_chunks   per sample: zcat -f all chunks into one file [WORKING]
#     ont_filter         length window + minimum mean read quality    [WORKING]
#       Branch A (abundance): ont_emu_abundance -> ont_emu_combine    [WORKING]
#                             tables/emu/*.tsv, read-level species/genus profile
#                             Target: `ont_taxa` runs only this branch.
#       Branch B (sequences): ont_orient_trim -> ont_pool_reads -> ont_cluster
#                             -> ont_consensus -> ont_chimera_filter
#                             -> ont_map_reads -> ont_otu_table
#                             -> ont_import_otus                       [DRAFT]
#                             = table-dada2.qza / rep-seqs-dada2.qza, the same
#                             contract the NGS and PacBio branches meet, so
#                             taxonomy, phylogeny, diversity, LEfSe and PICRUSt2
#                             run unchanged on the OTUs.
#
# Targets: `ont_taxa` runs Branch A only; `ont_otus` runs Branch B up to the
# QIIME artifacts. Example:
#   scripts/run_snakemake.sh --cores all ont_taxa --sdm apptainer \
#       --configfile config/config_<study>.yaml
# (the target goes right after --cores N: --resources, added by the wrapper,
# and --sdm/--configfile all take several values and would swallow it)
#
# Branch B, step by step:
#   ont_orient_trim     per sample: cutadapt finds 27F...1492R on either
#                       strand, writes the read in forward orientation with
#                       both primers removed; reads without both are dropped
#   ont_pool_reads      up to ONT_CLUSTER_SUBSAMPLE reads per sample, pooled,
#                       sorted best-quality first
#   ont_cluster         vsearch --cluster_smallmem --usersort at
#                       ONT_CLUSTER_ID: coarse, because two raw ONT reads of
#                       the same template differ by ~5-10%
#   ont_consensus       per cluster >= ONT_MIN_CLUSTER_SIZE reads: spoa draft
#                       from its best ONT_CONSENSUS_READS reads, then
#                       ONT_RACON_ROUNDS of racon polishing
#   ont_chimera_filter  vsearch uchime_denovo on the consensuses, then
#                       recluster at ONT_OTU_ID; OTU IDs are MD5 hashes of the
#                       sequence, as DADA2 names its features
#   ont_map_reads       per sample: ALL trimmed reads (not the subsample)
#                       mapped to the OTUs with minimap2; a read counts for its
#                       best hit if identity >= ONT_MAP_MIN_ID and the hit
#                       covers >= ONT_MAP_MIN_COV of the read
#   ont_otu_table       combine counts + read tracking per sample
#   ont_import_otus     QIIME import -> table-dada2.qza, rep-seqs-dada2.qza,
#                       dada2-stats.qza (merged/filtered/trimmed/aligned/mapped)
#
# The Snakefile also includes rules/TGS.smk for ONT, for its platform-neutral
# export/rarefaction rules. The ruleorder below makes ont_import_otus, not
# TGS_dada2, the producer of table-dada2.qza. TGS_import and generate_manifest
# are never requested on this path.
#
# Config keys (defaults in brackets):
#   ONT_MIN_LENGTH [1300], ONT_MAX_LENGTH [1700]  read length window, bp
#   ONT_MIN_QUALITY [10]   minimum mean read quality (chopper -q; computed from
#                          the mean error probability, not the mean Phred score)
#   EMU_DB [reference/Emu/emu_default/emu]  Emu database: species_taxid.fasta
#                          + taxonomy.tsv (Emu's default rrnDB v5.6 + NCBI 16S
#                          RefSeq build, OSF 56uf7, emu.tar.gz)
#
# Branch B (all placeholders to decide):
#   ONT_PRIMER_FWD [AGAGTTTGATCMTGGCTCAG]  27F, 5'->3'
#   ONT_PRIMER_REV [CGGTTACCTTGTTACGACTT]  1492R, 5'->3' as ordered
#   ONT_PRIMER_MAX_ERROR [0.15]  cutadapt -e for the primers. 0.2 lets the
#                                1492R site match spuriously ~30 bp after 27F
#                                (3 errors in 17 nt), cutting the read to a
#                                stub: CE11 kept 106/491 full reads at 0.2,
#                                419/491 at 0.15
#   ONT_TRIMMED_MIN_LENGTH [1200]  shortest trimmed read kept (cutadapt -m);
#                                also stops vsearch silently dropping stubs
#   ONT_CLUSTER_SUBSAMPLE [10000]  reads per sample in the clustering pool
#   ONT_CLUSTER_SEED [11]
#   ONT_CLUSTER_ID [0.90]        first-pass clustering identity (raw reads)
#   ONT_MIN_CLUSTER_SIZE [20]    reads in the pool needed to build a consensus
#   ONT_CONSENSUS_READS [200]    reads per cluster used for spoa + racon
#   ONT_RACON_ROUNDS [2]
#   ONT_OTU_ID [0.97]            identity for reclustering consensuses
#   ONT_MAP_MIN_ID [0.90]        read-to-OTU identity to count a read
#   ONT_MAP_MIN_COV [0.80]       fraction of the read the hit must cover

ONT_DIR       = TMP_DIR / "ont"
ONT_CONTAINER = str(WORKFLOW_DIR / "containers/ont-16s-env.sif")

ont_min_length  = int(config.get("ONT_MIN_LENGTH", 1300))
ont_max_length  = int(config.get("ONT_MAX_LENGTH", 1700))
ont_min_quality = float(config.get("ONT_MIN_QUALITY", 10))
emu_db          = Path(config.get("EMU_DB", REF_DIR / "Emu" / "emu_default" / "emu"))

FASTQ_SUFFIXES = (".fastq", ".fq", ".fastq.gz", ".fq.gz")


def ont_read_files(sample):
    d = RAW_DIR / sample
    return sorted(str(f) for f in d.iterdir() if f.name.endswith(FASTQ_SUFFIXES))


# Sample IDs are the raw_data/ folder names, as for the other platforms.
# Folders without read files are skipped here (ont_inventory still flags them).
_ont_folders = sorted(p.name for p in RAW_DIR.iterdir() if p.is_dir()) if RAW_DIR.exists() else []
ONT_SAMPLES = [s for s in _ont_folders if ont_read_files(s)]
for _s in sorted(set(_ont_folders) - set(ONT_SAMPLES)):
    log(f"[ONT][WARNING] raw_data/{_s}/ has no read files; skipping it.")

wildcard_constraints:
    ont_sample = "|".join(re.escape(s) for s in ONT_SAMPLES) or "NO_SAMPLES"

ruleorder: ont_import_otus > TGS_dada2


###############################################
# Shared preprocessing
###############################################

# Fails the run on unusable files; study-design flags (multi-run samples, empty
# folders, samples missing from metadata) are only reported in the tables.
rule ont_inventory:
    input:
        make_dirs_marker = STUDY_DIR / ".dirs_created"
    output:
        files   = TABLES_DIR / "ont_inventory_files.tsv",
        samples = TABLES_DIR / "ont_inventory_samples.tsv"
    threads: 4
    resources:
        mem_mb = 2000
    container:
        ONT_CONTAINER
    message:
        "[ONT] Inventorying raw reads (run, flow cell, basecall model, integrity)..."
    log:
        STUDY_DIR / "logs/ont_inventory.log"
    shell:
        """
        exec > {log} 2>&1
        python3 scripts/ont_inventory.py --study-dir {STUDY_DIR} --threads {threads}
        """

# zcat -f, not cat: chunks may be plain .fastq or .fastq.gz.
rule ont_merge_chunks:
    input:
        inventory = TABLES_DIR / "ont_inventory_samples.tsv",
        reads     = lambda w: ont_read_files(w.ont_sample)
    output:
        merged = ONT_DIR / "merged/{ont_sample}.fastq.gz"
    threads: 2
    resources:
        mem_mb = 1000
    container:
        ONT_CONTAINER
    log:
        STUDY_DIR / "logs/ont_merge_chunks/{ont_sample}.log"
    shell:
        """
        exec > {log} 2>&1
        zcat -f {input.reads:q} | seqkit seq -j {threads} -o {output.merged}
        seqkit stats -T {output.merged}
        """

rule ont_filter:
    input:
        merged = ONT_DIR / "merged/{ont_sample}.fastq.gz"
    output:
        filtered = ONT_DIR / "filtered/{ont_sample}.fastq.gz"
    params:
        min_length  = ont_min_length,
        max_length  = ont_max_length,
        min_quality = ont_min_quality
    threads: 2
    resources:
        mem_mb = 1000
    container:
        ONT_CONTAINER
    log:
        STUDY_DIR / "logs/ont_filter/{ont_sample}.log"
    shell:
        """
        exec > {log} 2>&1
        zcat {input.merged} \
            | chopper --minlength {params.min_length} --maxlength {params.max_length} \
                      -q {params.min_quality} -t {threads} \
            | gzip -c > {output.filtered}
        seqkit stats -T {input.merged} {output.filtered}
        """


###############################################
# Branch A: read-level abundance (Emu)
###############################################

# --keep-counts adds Emu's estimated read counts (fractional: expected reads per
# species from the EM step) next to relative abundance.
rule ont_emu_abundance:
    input:
        filtered = ONT_DIR / "filtered/{ont_sample}.fastq.gz",
        db_fasta = emu_db / "species_taxid.fasta",
        db_tax   = emu_db / "taxonomy.tsv"
    output:
        abundance = ONT_DIR / "emu/{ont_sample}_rel-abundance.tsv"
    params:
        db     = emu_db,
        outdir = ONT_DIR / "emu"
    threads: 4
    resources:
        mem_mb = 6000
    container:
        ONT_CONTAINER
    message:
        "[ONT] Emu abundance for {wildcards.ont_sample}..."
    log:
        STUDY_DIR / "logs/ont_emu_abundance/{ont_sample}.log"
    shell:
        """
        exec > {log} 2>&1
        emu abundance {input.filtered} \
            --type map-ont \
            --db {params.db} \
            --keep-counts \
            --threads {threads} \
            --output-dir {params.outdir} \
            --output-basename {wildcards.ont_sample}
        """

# combine-outputs reads every *rel-abundance* file in the Emu folder; it writes
# emu-combined-<rank>[-counts].tsv there, copied into tables/emu/.
rule ont_emu_combine:
    input:
        abundances = expand(ONT_DIR / "emu/{ont_sample}_rel-abundance.tsv", ont_sample=ONT_SAMPLES)
    output:
        species_counts = TABLES_DIR / "emu/emu_species_counts.tsv",
        genus_counts   = TABLES_DIR / "emu/emu_genus_counts.tsv",
        species_rel    = TABLES_DIR / "emu/emu_species_relative.tsv",
        genus_rel      = TABLES_DIR / "emu/emu_genus_relative.tsv"
    params:
        emu_dir = ONT_DIR / "emu"
    threads: 1
    resources:
        mem_mb = 2000
    container:
        ONT_CONTAINER
    message:
        "[ONT] Combining Emu tables across samples (species, genus)..."
    log:
        STUDY_DIR / "logs/ont_emu_combine.log"
    shell:
        """
        exec > {log} 2>&1
        for rank in species genus; do
            emu combine-outputs {params.emu_dir} "$rank" --counts
            emu combine-outputs {params.emu_dir} "$rank"
        done
        cp {params.emu_dir}/emu-combined-species-counts.tsv {output.species_counts}
        cp {params.emu_dir}/emu-combined-genus-counts.tsv   {output.genus_counts}
        cp {params.emu_dir}/emu-combined-species.tsv        {output.species_rel}
        cp {params.emu_dir}/emu-combined-genus.tsv          {output.genus_rel}
        """

# Branch A only: inventory + Emu tables, without the OTU branch and the
# QIIME-based steps that depend on it.
rule ont_taxa:
    input:
        TABLES_DIR / "ont_inventory_samples.tsv",
        TABLES_DIR / "emu/emu_species_counts.tsv",
        TABLES_DIR / "emu/emu_genus_counts.tsv",
        TABLES_DIR / "emu/emu_species_relative.tsv",
        TABLES_DIR / "emu/emu_genus_relative.tsv"

localrules: ont_taxa


_IUPAC_COMP = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")


def revcomp(seq):
    return seq.upper().translate(_IUPAC_COMP)[::-1]


ont_primer_fwd     = config.get("ONT_PRIMER_FWD", "AGAGTTTGATCMTGGCTCAG")
ont_primer_rev     = config.get("ONT_PRIMER_REV", "CGGTTACCTTGTTACGACTT")
ont_primer_err     = float(config.get("ONT_PRIMER_MAX_ERROR", 0.15))
ont_trim_min_len   = int(config.get("ONT_TRIMMED_MIN_LENGTH", 1200))
ont_subsample      = int(config.get("ONT_CLUSTER_SUBSAMPLE", 10000))
ont_seed           = int(config.get("ONT_CLUSTER_SEED", 11))
ont_cluster_id     = float(config.get("ONT_CLUSTER_ID", 0.90))
ont_min_cluster    = int(config.get("ONT_MIN_CLUSTER_SIZE", 20))
ont_consensus_n    = int(config.get("ONT_CONSENSUS_READS", 200))
ont_racon_rounds   = int(config.get("ONT_RACON_ROUNDS", 2))
ont_otu_id         = float(config.get("ONT_OTU_ID", 0.97))
ont_map_min_id     = float(config.get("ONT_MAP_MIN_ID", 0.90))
ont_map_min_cov    = float(config.get("ONT_MAP_MIN_COV", 0.80))

OTU_DIR = ONT_DIR / "otu"


###############################################
# Branch B: OTUs with consensus sequences
###############################################

# Primers are only trimmed for clustering; Emu aligns full reads.
# --revcomp writes reverse-strand reads in forward orientation.
rule ont_orient_trim:
    input:
        filtered = ONT_DIR / "filtered/{ont_sample}.fastq.gz"
    output:
        trimmed = ONT_DIR / "trimmed/{ont_sample}.fastq.gz"
    params:
        linked  = f"{ont_primer_fwd};required...{revcomp(ont_primer_rev)};required",
        max_err = ont_primer_err,
        overlap = min(len(ont_primer_fwd), len(ont_primer_rev)),
        min_len = ont_trim_min_len
    threads: 2
    resources:
        mem_mb = 1000
    container:
        ONT_CONTAINER
    log:
        STUDY_DIR / "logs/ont_orient_trim/{ont_sample}.log"
    shell:
        """
        exec > {log} 2>&1
        cutadapt -g "{params.linked}" --revcomp -e {params.max_err} -O {params.overlap} \
            --discard-untrimmed -m {params.min_len} -j {threads} \
            -o {output.trimmed} {input.filtered}
        """

rule ont_pool_reads:
    input:
        trimmed = expand(ONT_DIR / "trimmed/{ont_sample}.fastq.gz", ont_sample=ONT_SAMPLES)
    output:
        fastq = OTU_DIR / "pooled.fastq.gz",
        fasta = OTU_DIR / "pooled.fasta"
    params:
        pairs      = " ".join(f"{s}={ONT_DIR / 'trimmed' / f'{s}.fastq.gz'}" for s in ONT_SAMPLES),
        per_sample = ont_subsample,
        seed       = ont_seed
    threads: 1
    resources:
        mem_mb = 4000
    container:
        ONT_CONTAINER
    message:
        "[ONT] Pooling up to {params.per_sample} reads per sample for clustering..."
    log:
        STUDY_DIR / "logs/ont_pool_reads.log"
    shell:
        """
        exec > {log} 2>&1
        python3 scripts/ont_pool_reads.py \
            --per-sample {params.per_sample} --seed {params.seed} \
            --out-fastq {output.fastq} --out-fasta {output.fasta} \
            {params.pairs}
        """

# --usersort keeps the input order (best reads first) instead of sorting by
# length, so centroids are the cleanest reads. membership: read <TAB> centroid.
rule ont_cluster:
    input:
        fasta = OTU_DIR / "pooled.fasta"
    output:
        uc         = OTU_DIR / "clusters.uc",
        membership = OTU_DIR / "cluster_membership.tsv"
    params:
        identity = ont_cluster_id
    threads: 8
    resources:
        mem_mb = 4000
    container:
        ONT_CONTAINER
    message:
        "[ONT] Clustering pooled reads at {params.identity} identity..."
    log:
        STUDY_DIR / "logs/ont_cluster.log"
    shell:
        """
        exec > {log} 2>&1
        vsearch --cluster_smallmem {input.fasta} --usersort \
            --id {params.identity} --strand plus \
            --threads {threads} --uc {output.uc}
        awk -F'\\t' '$1=="S" {{print $9"\\t"$9}} $1=="H" {{print $9"\\t"$10}}' \
            {output.uc} > {output.membership}
        """

rule ont_consensus:
    input:
        fastq      = OTU_DIR / "pooled.fastq.gz",
        membership = OTU_DIR / "cluster_membership.tsv"
    output:
        consensus = OTU_DIR / "consensus.fasta"
    params:
        min_size  = ont_min_cluster,
        max_reads = ont_consensus_n,
        rounds    = ont_racon_rounds,
        workdir   = OTU_DIR / "consensus_work"
    threads: 4
    resources:
        mem_mb = 6000
    container:
        ONT_CONTAINER
    message:
        "[ONT] Building polished consensus sequences per cluster..."
    log:
        STUDY_DIR / "logs/ont_consensus.log"
    shell:
        """
        exec > {log} 2>&1
        rm -rf {params.workdir}
        python3 scripts/ont_consensus.py \
            --reads {input.fastq} --membership {input.membership} \
            --min-size {params.min_size} --max-reads {params.max_reads} \
            --rounds {params.rounds} --threads {threads} \
            --workdir {params.workdir} --out {output.consensus}
        """

# Chimera check first, on the per-cluster sizes; then collapse consensuses
# that are the same OTU at ONT_OTU_ID.
rule ont_chimera_filter:
    input:
        consensus = OTU_DIR / "consensus.fasta"
    output:
        nonchim = OTU_DIR / "consensus_nonchimeric.fasta",
        chim    = OTU_DIR / "consensus_chimeric.fasta",
        otus    = OTU_DIR / "otus.fasta"
    params:
        otu_id = ont_otu_id,
        tmp    = OTU_DIR / "otus_sized.fasta"
    threads: 4
    resources:
        mem_mb = 2000
    container:
        ONT_CONTAINER
    message:
        "[ONT] Removing chimeric consensuses and reclustering at {params.otu_id}..."
    log:
        STUDY_DIR / "logs/ont_chimera_filter.log"
    shell:
        """
        exec > {log} 2>&1
        vsearch --uchime_denovo {input.consensus} --sizein \
            --nonchimeras {output.nonchim} --chimeras {output.chim}
        vsearch --cluster_size {output.nonchim} --sizein --sizeout \
            --id {params.otu_id} --strand plus --threads {threads} \
            --centroids {params.tmp}
        vsearch --fastx_filter {params.tmp} --relabel_md5 --fasta_width 0 \
            --fastaout {output.otus}
        rm -f {params.tmp}
        grep -c '>' {input.consensus} {output.nonchim} {output.chim} {output.otus}
        """

rule ont_map_reads:
    input:
        otus     = OTU_DIR / "otus.fasta",
        merged   = ONT_DIR / "merged/{ont_sample}.fastq.gz",
        filtered = ONT_DIR / "filtered/{ont_sample}.fastq.gz",
        trimmed  = ONT_DIR / "trimmed/{ont_sample}.fastq.gz"
    output:
        counts = OTU_DIR / "counts/{ont_sample}.tsv",
        hits   = OTU_DIR / "stats/{ont_sample}.hits.tsv",
        seqkit = OTU_DIR / "stats/{ont_sample}.seqkit.tsv"
    params:
        min_id  = ont_map_min_id,
        min_cov = ont_map_min_cov
    threads: 4
    resources:
        mem_mb = 2000
    container:
        ONT_CONTAINER
    log:
        STUDY_DIR / "logs/ont_map_reads/{ont_sample}.log"
    shell:
        """
        exec 2> {log}
        set -o pipefail
        minimap2 -c -x map-ont --secondary=no -t {threads} {input.otus} {input.trimmed} \
            | python3 scripts/ont_count_hits.py \
                --min-id {params.min_id} --min-cov {params.min_cov} \
                --counts {output.counts} --summary {output.hits}
        seqkit stats -T {input.merged} {input.filtered} {input.trimmed} > {output.seqkit}
        cat {output.hits} >&2
        """

rule ont_otu_table:
    input:
        otus   = OTU_DIR / "otus.fasta",
        counts = expand(OTU_DIR / "counts/{ont_sample}.tsv", ont_sample=ONT_SAMPLES),
        hits   = expand(OTU_DIR / "stats/{ont_sample}.hits.tsv", ont_sample=ONT_SAMPLES),
        seqkit = expand(OTU_DIR / "stats/{ont_sample}.seqkit.tsv", ont_sample=ONT_SAMPLES)
    output:
        table = OTU_DIR / "otu_table.tsv",
        biom  = OTU_DIR / "otu_table.biom",
        seqs  = OTU_DIR / "otus_in_table.fasta",
        stats = OTU_DIR / "read_tracking.tsv"
    params:
        samples = " ".join(ONT_SAMPLES)
    threads: 1
    resources:
        mem_mb = 2000
    container:
        ONT_CONTAINER
    log:
        STUDY_DIR / "logs/ont_otu_table.log"
    shell:
        """
        exec > {log} 2>&1
        python3 scripts/ont_otu_table.py \
            --otus {input.otus} \
            --counts-dir {OTU_DIR}/counts --stats-dir {OTU_DIR}/stats \
            --samples {params.samples} \
            --out-table {output.table} --out-seqs {output.seqs} --out-stats {output.stats}
        biom convert -i {output.table} -o {output.biom} \
            --table-type="OTU table" --to-hdf5
        """

rule ont_import_otus:
    input:
        biom  = OTU_DIR / "otu_table.biom",
        seqs  = OTU_DIR / "otus_in_table.fasta",
        stats = OTU_DIR / "read_tracking.tsv"
    output:
        table   = QIIME_DIR / "table-dada2.qza",
        repseqs = QIIME_DIR / "rep-seqs-dada2.qza",
        stats   = QIIME_DIR / "dada2-stats.qza"
    container:
        QIIME_CONTAINER
    resources:
        mem_mb = 2000
    message:
        "[QIIME] Importing ONT OTU table and consensus sequences..."
    log:
        STUDY_DIR / "logs/ont_import_otus.log"
    shell:
        """
        exec > {log} 2>&1
        qiime tools import --type 'FeatureTable[Frequency]' \
            --input-format BIOMV210Format \
            --input-path {input.biom} --output-path {output.table}
        qiime tools import --type 'FeatureData[Sequence]' \
            --input-path {input.seqs} --output-path {output.repseqs}
        qiime tools import --type 'SampleData[DADA2Stats]' \
            --input-path {input.stats} --output-path {output.stats}
        """

# Branch B up to the QIIME artifacts, without taxonomy/diversity/reports.
rule ont_otus:
    input:
        QIIME_DIR / "table-dada2.qza",
        QIIME_DIR / "rep-seqs-dada2.qza",
        QIIME_DIR / "dada2-stats.qza"

localrules: ont_otus
