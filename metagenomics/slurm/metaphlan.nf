#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

params.data_dir = "/proj/gibbons/data"
params.fastq_dir="${params.data_dir}/fastq"

params.mpa_db ="/proj/gibbons/refs/metaphlan4_db_202403"
params.mpa_index="mpa_vJun23_CHOCOPhlAnSGB_202403"

params.single_end = false
params.trim_front = 5
params.min_length = 50l
params.quality_threshold = 20
params.read_length = 150
params.threads = 12

def helpMessage() {
    log.info"""
    ~~~ Reference Based Metagenomics Workflow with Metaphlan4 ~~~

    Usage (local):
    > nextflow run metaphlan.nf -resume

    Usage (Slurm): submit the launcher script, which starts Nextflow as a Slurm job
    and uses the 'slurm' profile defined in nextflow.config:
    > sbatch run_nextflow_slurm.sh -s metaphlan.nf -e /path/to/conda_env -- --data_dir=/proj/gibbons/data

    A run with all parameters set would look like:
    > nextflow run metaphlan.nf --data_dir=./data/analysis --fastq_dir=./data/fastq --single_end=false \\
                           --trim_front=5 --min_length=50 --quality_threshold=20 --read_length=150 --threads=12

    General options:
      --data_dir [str]              The main data directory for the analysis.
      --fastq_dir [str]             Directory containing raw data.
      --read_length [str]           The length of the reads.
      --single_end [bool]           Specifies that the input is single-end reads.
      --threads [int]               The maximum number of threads a single process can use.
                                    This is not the same as the maximum number of total threads used.
                                    MetaPhlAN uses this many CPUs; fastp uses at most 4.
    Reference DBs:
      --mpa_db [str]                Folder containing the MetaPhlAN bowtie2 database.
      --mpa_index [str]             MetaPhlAN index name.

    Quality filter:
      --trim_front [str]            How many bases to trim from the 5' end of each read.
      --min_length [str]            Minimum accepted length for a read.
      --quality_threshold [str]     Smallest acceptable average quality.

    Environments / Slurm (handled in nextflow.config, normally set by run_nextflow_slurm.sh):
      --conda_env [str]             Path to a conda env containing all tools.
      --queue [str]                 Slurm partition for pipeline tasks.
      --account [str]               Slurm account for pipeline tasks.
    """.stripIndent()
}

params.help = false
// Show help message
if (params.help) {
    helpMessage()
    exit 0
}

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
            -3 -M ${params.quality_threshold} -r -w ${task.cpus}
        """

    else
        """
        fastp -i ${reads[0]} -I ${reads[1]} \
            -o ${id}_filtered_R1.fastq.gz -O ${id}_filtered_R2.fastq.gz \
            --json ${id}_fastp.json --html ${id}.html \
            --trim_front1 ${params.trim_front} -l ${params.min_length} \
            -3 -M ${params.quality_threshold} -r -w ${task.cpus}
        """
}

process metaphlan {
    tag "$id"
    cpus { params.threads as int }
    memory { 32.GB * task.attempt }   // starting guess: check trace/sacct and tune
    time   { 12.h  * task.attempt }
    publishDir "${params.data_dir}/metaphlan", mode:'copy', overwrite: true

    input:
    // 'reads' is always a list here (see the workflow block); the filtered reads are
    // staged into the task directory by Nextflow, so we no longer read from publishDir.
    tuple val(id), path(reads), path(json), path(html)

    output:
    tuple val(id), path("${id}_metaphlan.txt")

    script:
    // single-end: one file; paired-end: "R1,R2" (same behaviour as before)
    def fq = reads.join(',')
    """
    metaphlan ${fq} \
        --input_type fastq \
        --nproc ${task.cpus} \
        --index ${params.mpa_index} \
        --bowtie2db ${params.mpa_db} \
        --bowtie2out ${id}_metagenome.bowtie2.bz2 \
        --unclassified_estimation \
        --add_viruses \
        -o ${id}_metaphlan.txt
    """
}

process merge_metaphlan {
    cpus 1
    memory { 4.GB * task.attempt }
    time 1.h
    publishDir "${params.data_dir}/metaphlan", mode:'copy', overwrite: true

    input:
    // the per-sample profiles are real inputs now, instead of globbing publishDir
    path(profiles)

    output:
    path("metaphlan_abundance_table.txt")

    script:
    "merge_metaphlan_tables.py ${profiles} > metaphlan_abundance_table.txt"

}

process reformat_output {
    cpus 1
    memory { 16.GB * task.attempt }
    time 2.h
    publishDir "${params.data_dir}/metaphlan", mode:'copy', overwrite: true

    input:
    path("metaphlan_abundance_table.txt")

    output:
    tuple path("P_counts.csv"), path("F_counts.csv"), path("G_counts.csv"), path("S_counts.csv")

    """
    #!/usr/bin/env python

    import pandas as pd
    import numpy as np
    
    def get_tax(df,level='g',taxcol='clade_name'):
        tax='kpcofgst'
        pos = tax.index(level)
        if pos < len(tax):
            df=df[(df[taxcol].str.contains('%s__'%(level)))&(~df.clade_name.str.contains('%s__'%(tax[pos+1])))]
        else:
            df=df[df[taxcol].str.contains('%s__'%(level))]
        for i in range(pos+1):
            tx=tax[i]
            df.loc[:,tx]=np.nan
        for i in df.index:
            for tx in df.loc[i,taxcol].split('|'):
                df.loc[i,tx[0]]=tx.split('__')[1]
        df=df.drop(taxcol,axis=1)
        return df

    def reformat(df):
        samples=df.columns[df.dtypes!=object]
        tax=df.columns[df.dtypes==object]
        tax_dict=df[tax].to_dict()
        df=df[samples].stack().reset_index()
        df.columns=['keys','sample','reads']
        for col in tax_dict.keys():
            d=tax_dict[col]
            df[col]=df['keys'].map(d)
        df=df.drop('keys',axis=1)
        return df.sort_values(by=['reads'],ascending=False)

    metaphlan=pd.read_csv('metaphlan_abundance_table.txt',sep='\t',skiprows=1)
    metaphlan.rename(columns={'Unnamed: 0':'clade_name'})
    metaphlan.columns = [x if 'metaphlan' not in x else x[:-10] for x in metaphlan.columns]
    for tax in 'PFGS':
        tx = tax.lower()
        df=get_tax(metaphlan,level=tx)
        df=reformat(df)
        df.to_csv('%s_counts.csv'%tax)

    """

}

process multiqc {
    cpus 1
    memory { 4.GB * task.attempt }
    time 1.h
    publishDir "${params.data_dir}", mode: "copy", overwrite: true

    input:
    // fastp JSON reports are staged as inputs instead of scanning publishDir
    path(fastp_jsons)
    path(abundance_table)

    output:
    path("multiqc_report.html")

    """
    multiqc .
    """
}

workflow {
    // find files
    if (params.single_end) {
        Channel
            .fromPath("${params.fastq_dir}/*.fastq.gz")
            .map{row -> tuple(row.baseName.split("\\.fastq")[0], tuple(row))}
            .set{raw}
    } else {
        Channel
            .fromFilePairs([
                "${params.fastq_dir}/*_R{1,2}_001.fastq.gz",
                "${params.fastq_dir}/*_{1,2}.fastq.gz",
                "${params.fastq_dir}/*_R{1,2}.fastq.gz"
            ])
            .ifEmpty { error "Cannot find any read files in ${params.fastq_dir}!" }
            .set{raw}
    }

    // quality filtering
    preprocess(raw)

    // a single output file arrives as a plain Path rather than a list, so wrap it
    // to guarantee that 'reads' is always a list downstream (single-end runs)
    filtered = preprocess.out.map { id, reads, json, html ->
        tuple(id, reads instanceof List ? reads : [reads], json, html)
    }

    // quantify taxa abundances
    metaphlan(filtered)
    // merge results (all per-sample profiles passed in as files)
    merge_metaphlan(metaphlan.out.map { id, profile -> profile }.collect())
    // reformat and extract data for specific taxonomic levels
    reformat_output(merge_metaphlan.out)
    // generate html report from the fastp JSON files
    multiqc(preprocess.out.map { id, reads, json, html -> json }.collect(), merge_metaphlan.out)
}
