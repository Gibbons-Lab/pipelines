#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

params.data_dir = "/proj/gibbons/2023_gut_puzzle/metagenomics/data/20230614_div"
params.raw_data = "fastq"
params.refs = "/proj/gibbons/refs"
params.eggnog_refs = "/proj/gibbons/refs/eggnog"
params.kraken2_db = "/proj/gibbons/refs/kraken2_pluspf"

params.single_end = false
params.trim_front = 5
params.min_length = 50
params.quality_threshold = 20
params.read_length = 150
params.threshold = 10
params.contig_length = 500
params.overlap = 0.8
params.identity = 0.99
params.threads = 12
params.confidence = 0.3
params.ranks = "D,P,G,S"

// Speed options that do not change the results (see the help message)
params.eggnog_extra = "--dbmem"     // load the eggNOG database into RAM (much faster lookups)
params.annotate_chunk = 0           // >0: annotate the proteins in parallel chunks of this many sequences
params.megahit_scratch = false      // true: run MEGAHIT on node-local disk instead of the shared filesystem
params.megahit_extra = ""           // extra MEGAHIT arguments (anything here can change the assembly)

def helpMessage() {
    log.info"""
    ~~~ Gibbons Lab Metagenomics Workflow ~~~

    Usage:
    A run using all default parameters can be started with:
    > nextflow run main.nf -resume

    On slurm, launch Nextflow itself as a job with the launcher script, which uses the
    'slurm' profile defined in nextflow.config:
    > sbatch -p moneta run_nextflow_slurm.sh -s main.nf -e /path/to/conda_env -q moneta \\
             -- --data_dir=/path/to/data --max_jobs=4

    A run with all parameters set would look like:
    > nextflow run main.nf --data_dir=./data --single_end=false --refs=/my/references \\
                           --trim_front=5 --min_length=50 --quality_threshold=20 --read_length=150 --threshold=10

    General options:
      --data_dir [str]              The main data directory for the analysis (must contain `fastq`).
      --read_length [str]           The length of the reads.
      --single_end [bool]           Specifies that the input is single-end reads.
      --threads [int]               The maximum number of threads a single process can use.
                                    This is not the same as the maximum number of total threads used.
    Reference DBs:
      --refs [str]                  Folder in which to find references DBs.
      --eggnog_refs [str]           Where to find EGGNOG references. Defaults to <refs>/eggnog.
      --kraken2_db [str]            Where to find the Kraken2 reference. Defaults to <refs>/kraken2_default.
    Quality filter:
      --trim_front [str]            How many bases to trim from the 5' end of each read.
      --min_length [str]            Minimum accepted length for a read.
      --quality_threshold [str]     Smallest acceptable average quality.
      --threshold [str]             Smallest abundance threshold used by Kraken.
    Assembly:
      --contig_length [int]         Minimum length of a contig.
      --identity [double]           Minimum average nucleotide identity.
      --overlap [double]            Minimum required overlap between contigs.
    Speed options (these do not change the results):
      --eggnog_extra [str]          Extra arguments for emapper.py. Default "--dbmem" loads the eggNOG
                                    database into memory. Use --eggnog_extra="" to turn it off.
      --annotate_chunk [int]        Split the clustered proteins into chunks of this many sequences and
                                    annotate the chunks in parallel jobs. 0 (default) = one annotation job.
      --megahit_scratch [bool]      Run MEGAHIT on node-local disk (Nextflow's `scratch`) instead of the
                                    shared filesystem. Needs enough free space in the node's $TMPDIR.
      --megahit_extra [str]         Extra arguments for MEGAHIT. Empty by default; anything you add
                                    here can change the assembly.
    """.stripIndent()
}

params.help = false
// Show help message
if (params.help) {
    helpMessage()
    exit 0
}

Channel
    .of(params.ranks.split(","))
    .set{levels}

process preprocess {
    tag "$id"
    cpus { Math.min(4, params.threads as int) }
    memory { 8.GB * task.attempt }
    time   { 4.h  * task.attempt }
    publishDir "${params.data_dir}/preprocessed"

    input:
    tuple val(id), path(reads)

    output:
    tuple val(id), path("${id}_filtered_R*.fastq.gz"), path("${id}_fastp.json"), path("${id}.html")

    script:
    if (params.single_end)
        """
        fastp -i ${reads[0]} -o ${id}_filtered_R1.fastq.gz \
            --json ${id}_fastp.json --html ${id}.html \
            --trim_front1 ${params.trim_front} -l ${params.min_length} \
            -3 -M ${params.quality_threshold} -r -w ${task.cpus} \
            --max_len1 ${params.read_length}
        """

    else
        """
        fastp -i ${reads[0]} -I ${reads[1]} \
            -o ${id}_filtered_R1.fastq.gz -O ${id}_filtered_R2.fastq.gz \
            --json ${id}_fastp.json --html ${id}.html \
            --trim_front1 ${params.trim_front} -l ${params.min_length} \
            -3 -M ${params.quality_threshold} -r -w ${task.cpus} \
            --max_len1 ${params.read_length} --max_len2 ${params.read_length}
        """
}

process kraken {
    tag "$id"
    cpus { Math.min(8, params.threads as int) }
    // Starting guess: should be a bit above the size of the Kraken2 database (hash.k2d).
    // Check with: du -sh <kraken2_db>/hash.k2d
    memory { 100.GB * task.attempt }
    time   { 6.h    * task.attempt }
    publishDir "${params.data_dir}/kraken2"

    input:
    tuple val(id), path(reads), path(json), path(html)

    output:
    tuple val(id), path("${id}.k2"), path("${id}.tsv")

    script:
    if (params.single_end)
        """
        kraken2 --db ${params.kraken2_db} \
            --confidence ${params.confidence} \
            --threads ${task.cpus} --gzip-compressed --output ${id}.k2 \
            --memory-mapping --report ${id}.tsv ${reads}
        """

    else
        """
        kraken2 --db ${params.kraken2_db} --paired \
            --confidence ${params.confidence} \
            --threads ${task.cpus} --gzip-compressed --output ${id}.k2 \
            --memory-mapping --report ${id}.tsv  ${reads[0]} ${reads[1]}
        """
}

process count_taxa {
    tag "${id}_${lev}"
    // Bracken and kreport2mpa.py are single-threaded, so only 1 cpu is requested
    cpus 1
    memory { 4.GB * task.attempt }
    time   { 1.h  * task.attempt }

    input:
    tuple val(id), path(kraken), path(report), val(lev)

    output:
    tuple val(id), val(lev), path("${lev}/${id}.b2"), path("${lev}/${id}_bracken_mpa.tsv")

    """
    mkdir -p ${lev} && \
        sed 's/\\tR1\\t/\\tD\\t/g' ${report} > ${lev}/${report} && \
        bracken -d ${params.kraken2_db} -i ${lev}/${report} \
        -l ${lev} -o ${lev}/${id}.b2 -r ${params.read_length} \
        -t ${params.threshold} -w ${lev}/${id}_bracken.tsv && \
        kreport2mpa.py -r ${lev}/${id}_bracken.tsv -o ${lev}/${id}_bracken_mpa.tsv \
        --no-intermediate-ranks
    """
}

process merge_taxonomy {
    tag "$lev"
    cpus 1
    memory { 8.GB * task.attempt }
    time   { 1.h  * task.attempt }
    publishDir "${params.data_dir}", mode: "copy", overwrite: true

    input:
    tuple val(lev), path(reports)

    output:
    path("${lev}_counts.csv")

    """
    #!/usr/bin/env python

    from sys import stdin
    from os import path
    import pandas as pd
    import re

    ranks = pd.Series({
        "d": "domain",
        "k": "kingdom",
        "p": "phylum",
        "c": "class",
        "o": "order",
        "f": "family",
        "g": "genus",
        "s": "species"
    })

    def str_to_taxa(taxon):
        taxon = taxon.split("|")
        taxa = pd.Series({ranks[t.split("_", 1)[0]]: t.split("_", 1)[1] for t in taxon})
        return taxa

    read = []
    lev = "${lev}"
    input = "${reports.join(",")}"
    paths = input.split(",")

    for p in paths:
        print(f"processing {p}...")
        id = re.findall("(.+)_bracken_mpa.tsv", p)[0]
        try:
            counts = pd.read_csv(p, sep="\t", header=None)
        except pd.errors.EmptyDataError:
            continue
        counts = counts[counts.iloc[:, 0].str.contains(
            str("d" if lev == "D" else lev).lower() + "_")]
        taxa = counts.iloc[:, 0].apply(str_to_taxa)
        taxa["reads"] = counts.iloc[:, 1]
        taxa["sample"] = id
        read.append(taxa.dropna())
    pd.concat(read, sort=False).to_csv("%s_counts.csv" % lev, index=False)
    """
}

process multiqc {
    cpus 1
    memory { 4.GB * task.attempt }
    time   { 1.h  * task.attempt }
    publishDir "${params.data_dir}", mode: "copy", overwrite: true

    input:
    // the fastp JSON files and Kraken2 reports are passed in as real inputs instead of
    // scanning the publish directories, so MultiQC only sees files from this run
    path(fastp_jsons)
    path(kraken_reports)

    output:
    path("multiqc_report.html")

    """
    multiqc .
    """
}


process megahit {
    tag "$id"
    // MEGAHIT scales reasonably well with threads, so it gets more than the others
    cpus { Math.min(12, params.threads as int) }
    memory { 64.GB * task.attempt }
    time   { 24.h  * task.attempt }
    // optional: run on node-local disk (MEGAHIT writes a lot of temporary files)
    scratch params.megahit_scratch
    publishDir "${params.data_dir}/assembled"

    input:
    tuple val(id), path(reads), path(json), path(report)

    output:
    tuple val(id), path("contigs/${id}.contigs.fa")

    script:
    // MEGAHIT's -m takes bytes when > 1. A fraction (like the old 0.4) is relative to the
    // total RAM of the *node*, not the memory Slurm gave this job, so use 80% of the
    // allocation instead. It grows automatically when a retry asks for more memory.
    def mem = (task.memory.toBytes() * 0.8) as long
    if (params.single_end)
        """
        rm -rf contigs
        megahit -r ${reads} -o contigs -t ${task.cpus} -m ${mem} \
                --min-contig-len ${params.contig_length} --out-prefix ${id} ${params.megahit_extra}
        sed -i -e "s/^>/>${id}_/" contigs/${id}.contigs.fa
        """
    else
        """
        rm -rf contigs
        megahit -1 ${reads[0]} -2 ${reads[1]} -o contigs -t ${task.cpus} -m ${mem} \
                --min-contig-len ${params.contig_length} --out-prefix ${id} ${params.megahit_extra}
        sed -i -e "s/^>/>${id}_/" contigs/${id}.contigs.fa
        """
}

process find_genes {
    tag "$id"
    cpus 1
    memory { 4.GB * task.attempt }
    time   { 4.h  * task.attempt }
    publishDir "${params.data_dir}/genes"

    input:
    tuple val(id), path(assembly)

    output:
    tuple val(id), path("${id}.ffn"), path("${id}.faa")

    """
    if grep -q ">" ${assembly}; then
        prodigal -p meta -i ${assembly} -o ${id}.gff -d ${id}.ffn -a ${id}.faa
    else
        touch ${id}.faa
        touch ${id}.ffn
    fi
    """
}

process cluster_proteins {
    cpus { Math.max(1, (params.threads as int).intdiv(2)) }
    memory { 64.GB * task.attempt }
    time   { 12.h  * task.attempt }
    publishDir "${params.data_dir}", mode: "copy", overwrite: true

    input:
    path(proteins)

    output:
    tuple path("proteins.faa"), path("proteins_cluster.tsv")

    script:
    // keep MMseqs2 within the memory Slurm gave this job (80% of the request, in GB)
    def mem_gb = Math.max(1, (task.memory.toGiga() * 0.8) as int)
    """
    mmseqs easy-linclust ${proteins} proteins tmp \
        --cov-mode 0 -c ${params.overlap} \
        --min-seq-id ${params.identity} \
        --split-memory-limit ${mem_gb}G --threads ${task.cpus}
    rm -rf proteins_all_seqs.fna tmp
    mv proteins_rep_seq.fasta proteins.faa
    """
}

process filter_transcripts {
    cpus 1
    memory { 16.GB * task.attempt }
    time   { 4.h   * task.attempt }
    publishDir "${params.data_dir}", mode: "copy", overwrite: true

    input:
    path(transcripts)
    path(proteins)

    output:
    path("transcripts.fna.gz")

    """
    #!/usr/bin/env python

    from Bio import SeqIO
    import os
    import gzip

    os.system("cat ${transcripts} > merged.fna")
    print("Reading transcript indices...")
    transcripts = SeqIO.index("merged.fna", "fasta")
    print("Reading protein indices...")
    proteins_idx = set(SeqIO.index("${proteins}", "fasta"))
    print("Writing filtered transcripts...")

    with gzip.open("transcripts.fna.gz", "wb") as out:
        for i, id in enumerate(proteins_idx, start=1):
            out.write(transcripts.get_raw(id))
            if (i % 100000) == 0:
                print(f"Processed {i} proteins.")
    os.system("rm merged.fna")
    """
}

process map_and_count {
    tag "$id"
    cpus 2
    memory { 8.GB * task.attempt }
    time   { 4.h  * task.attempt }

    input:
    tuple val(id), path(reads), path(json), path(html), path(genes), path(proteins)

    output:
    path("${id}.sf")

    script:
    if (params.single_end)
        """
        salmon index -p ${task.cpus} -t ${genes} -i ${id}_index || touch ${id}_index
        salmon quant --meta -p ${task.cpus} -l A -i ${id}_index -r ${reads} -o ${id} &&
            mv ${id}/quant.sf ${id}.sf || touch ${id}.sf
        rm -rf ${id}_index
        """
    else
        """
        salmon index -p ${task.cpus} -t ${genes} -i ${id}_index || touch ${id}_index
        salmon quant --meta -p ${task.cpus} -l A -i ${id}_index -1 ${reads[0]} -2 ${reads[1]} -o ${id} &&
            mv ${id}/quant.sf ${id}.sf || touch ${id}.sf
        rm -rf ${id}_index
        """
}

process merge_counts {
    cpus 1
    memory { 8.GB * task.attempt }
    time   { 2.h  * task.attempt }
    publishDir "${params.data_dir}", mode: "copy", overwrite: true

    input:
    path(salmon_quants)

    output:
    path("gene_counts.csv.gz")

    """
    #!/usr/bin/env python

    from sys import stdin
    from os import path
    import pandas as pd
    import gzip

    paths = "${salmon_quants}"
    paths = paths.split(" ")
    nread = 0
    with gzip.open("gene_counts.csv.gz", "ab") as gzf:
        for p in paths:
            sample = path.splitext(path.basename(p))[0]
            print("Processing sample {sample}...")
            try:
                counts = pd.read_csv(p, sep="\t").query("NumReads > 0.1")
            except Exception:
                continue
            nread += 1

            counts.columns = [
                "locus_tag", "length", "effective_length", "tpm", "reads"]
            counts["sample_id"] = sample
            print(f"writing compressed output for sample {sample}...")
            counts.to_csv(gzf, header=(nread==1),
                          index=False)
    """
}

process cluster_counts {
    cpus 1
    memory { 16.GB * task.attempt }
    time   { 2.h   * task.attempt }
    publishDir "${params.data_dir}", mode: "copy", overwrite: true

    input:
    path(gene_counts)
    tuple path(proteins), path(clusters)

    output:
    path("cluster_counts.csv.gz")

    """
    #!/usr/bin/env python

    import pandas as pd

    counts = pd.read_csv("${gene_counts}")
    clusters = pd.read_csv("${clusters}", sep="\t")
    clusters.columns = ["representative", "contig"]
    clusters.set_index("contig", inplace=True)
    found = counts.locus_tag.isin(clusters.index)
    if (~found).any():
        not_clustered = counts.locus_tag[~found].unique()
        print(
            f"The following {len(not_clustered)} genes were omitted"
            f" because they were only observed once: {', '.join(not_clustered)}"
        )
        counts = counts[found]
    counts["cluster"] = clusters.representative[counts.locus_tag].values
    collapsed = counts.groupby(["sample_id", "cluster"]).agg({"tpm": "sum", "reads": "sum"}).reset_index()
    collapsed.to_csv("cluster_counts.csv.gz", index=False)
    """
}

process annotate {
    tag "${proteins.name}"
    cpus { params.threads as int }
    // --dbmem (the default) loads eggnog.db into RAM: check its size with
    // `ls -lh <eggnog_refs>/eggnog.db` and keep this request comfortably above it.
    // If you run with --eggnog_extra="" you can lower this to ~48 GB.
    memory { 100.GB * task.attempt }
    time   { 48.h  * task.attempt }
    // with --annotate_chunk the merged table is published by merge_annotations instead
    publishDir "${params.data_dir}", mode: "copy", overwrite: true, enabled: ((params.annotate_chunk as int) == 0)

    input:
    path(proteins)

    output:
    path("${proteins.baseName}.emapper.annotations")

    """
    TMP=\$(mktemp -d -t eggnog_results_XXXXXXXXXX)
    emapper.py -i ${proteins} --output ${proteins.baseName} -m diamond \
        --data_dir ${params.eggnog_refs} --scratch_dir \$TMP --temp_dir /tmp \
        --cpu ${task.cpus} ${params.eggnog_extra}
    rm -rf \$TMP
    """
}

process merge_annotations {
    cpus 1
    memory { 4.GB * task.attempt }
    time   { 1.h  * task.attempt }
    publishDir "${params.data_dir}", mode: "copy", overwrite: true

    input:
    path(annotation_chunks)

    output:
    path("proteins.emapper.annotations")

    // Keep the leading comment block and the #query column header from the first chunk,
    // then append only the data rows from every chunk (dropping the per-chunk ## footers).
    """
    files=(\$(ls -1 *.emapper.annotations | sort -V))
    awk '/^#query/ {print; exit} {print}' "\${files[0]}" > merged.tmp
    for f in "\${files[@]}"; do
        grep -v '^#' "\$f" >> merged.tmp || true
    done
    mv merged.tmp proteins.emapper.annotations
    """
}

workflow {
    // find files
    if (params.single_end) {
        Channel
            .fromPath("${params.data_dir}/${params.raw_data}/*.fastq.gz")
            .map{row -> tuple(row.baseName.split("\\.fastq")[0], tuple(row))}
            .set{raw}
    } else {
        Channel
            .fromFilePairs([
                "${params.data_dir}/${params.raw_data}/*_R{1,2}_001.fastq.gz",
                "${params.data_dir}/${params.raw_data}/*_{1,2}.fastq.gz",
                "${params.data_dir}/${params.raw_data}/*_R{1,2}.fastq.gz"
            ])
            .ifEmpty { error "Cannot find any read files in ${params.data_dir}/${params.raw_data}!" }
            .set{raw}
    }

    // quality filtering
    preprocess(raw)

    // a single output file arrives as a plain Path rather than a list, so wrap it to
    // guarantee that 'reads' is always a list downstream (single-end runs)
    filtered = preprocess.out.map { id, reads, json, html ->
        tuple(id, reads instanceof List ? reads : [reads], json, html)
    }

    // quantify taxa abundances
    kraken(filtered)
    count_taxa(kraken.out.combine(levels))
    count_taxa.out.map{s -> tuple(s[1], s[3])}
        .groupTuple()
        .set{merge_groups}
    merge_taxonomy(merge_groups)

    // quality overview (fastp JSON files and Kraken2 reports passed in as files)
    multiqc(
        filtered.map { id, reads, json, html -> json }.collect(),
        kraken.out.map { id, k2, report -> report }.collect()
    )
    // assemble de novo
    megahit(filtered)

    // find ORFs and count them
    find_genes(megahit.out)
    filtered.combine(find_genes.out, by: 0) | map_and_count
    merge_counts(map_and_count.out.collect())

    // cluster proteins, collapse mapping counts, and annotate clusters
    find_genes.out.map{sample -> sample[2]}.collect() | cluster_proteins
    filter_transcripts(
        find_genes.out.map{sample -> sample[1]}.collect(),
        cluster_proteins.out.map{sample -> sample[0]})
    cluster_counts(merge_counts.out, cluster_proteins.out)

    proteins_faa = cluster_proteins.out.map{ faa, clusters -> faa }
    if ((params.annotate_chunk as int) > 0) {
        // annotate chunks of the protein file in parallel jobs, then stitch the tables together
        annotate(proteins_faa.splitFasta(by: (params.annotate_chunk as int), file: true))
        merge_annotations(annotate.out.collect())
    } else {
        annotate(proteins_faa)
    }
}
