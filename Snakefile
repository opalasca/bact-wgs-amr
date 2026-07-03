import glob, os

configfile: 'config.yaml'

sample_dir      = config['sample_dir'].rstrip('/')
output_dir      = config['output_dir']
exclude_samples = config.get('exclude_samples', [])

# Discover samples from R1 files
READS = {}
for fq in glob.glob(sample_dir + "/*R1*"):
    base   = fq.rsplit('_R1', 1)[0]
    sample = os.path.basename(base)
    if any(sample == e or sample.startswith(e + '_') for e in exclude_samples):
        continue
    r2 = glob.glob(base + '_R2*.fq.gz') + glob.glob(base + '_R2*.fastq.gz')
    if r2:
        READS[sample] = {'R1': fq, 'R2': r2[0]}

IDS = list(READS.keys())


def get_reads(wildcards):
    return READS[wildcards.sample]


outdirs = ['bbtools', 'shovill', 'assemblies', 'quast', 'kraken',
           'mlst', 'resistance', 'amrfinderplus', 'plasmids', 'logs']
dirs = {s: os.path.join(output_dir, s) for s in outdirs}
for d in dirs.values():
    os.makedirs(d, exist_ok=True)
os.makedirs(os.path.join(output_dir, 'flags'), exist_ok=True)


localrules: make_assembly_links


rule all:
    input:
        expand(os.path.join(dirs['assemblies'], "{sample}.fna"), sample=IDS),
        os.path.join(dirs['quast'], "report.tsv"),
        expand(os.path.join(dirs['kraken'], "{sample}.kraken.report"), sample=IDS),
        expand(os.path.join(dirs['mlst'], "{sample}.tsv"), sample=IDS),
        expand(os.path.join(dirs['resistance'], "{sample}/abricate_resfinder.txt"), sample=IDS),
        expand(os.path.join(dirs['amrfinderplus'], "{sample}.tsv"), sample=IDS),
        expand(os.path.join(dirs['resistance'], "{sample}/abricate_vfdb.txt"), sample=IDS),
        expand(os.path.join(dirs['plasmids'], "{sample}/abricate_plasmidfinder.txt"), sample=IDS),
        expand(os.path.join(dirs['plasmids'], "{sample}/mob_recon/contig_report.txt"), sample=IDS),
    output:
        temp(touch(os.path.join(output_dir, 'flags', 'pipeline_complete.flag')))
    message: "Pipeline complete"


##############
# BBDuk: adapter trimming and quality filtering
##############

rule bbduk:
    input:
        unpack(get_reads)
    output:
        r1 = os.path.join(dirs['bbtools'], "{sample}/bb_filtered_R1.fastq"),
        r2 = os.path.join(dirs['bbtools'], "{sample}/bb_filtered_R2.fastq"),
    params:
        adapters = config['bbduk_adapters']
    log:
        os.path.join(dirs['bbtools'], "{sample}/bbduk.log")
    threads: 8
    resources:
        mem_gb = 20
    message: "Running {rule} on {wildcards.sample}"
    shell:
        "module load tools jre/11-openjdk bbmap/38.90; "
        "bbduk.sh -Xmx20g threads={threads} "
        "in1={input.R1} in2={input.R2} out1={output.r1} out2={output.r2} "
        "ref={params.adapters} ktrim=r k=23 mink=11 hdist=1 tbo minavgquality=14 2> {log}"


##############
# Kraken2: taxonomic classification for contamination check
##############

rule kraken2:
    input:
        r1 = os.path.join(dirs['bbtools'], "{sample}/bb_filtered_R1.fastq"),
        r2 = os.path.join(dirs['bbtools'], "{sample}/bb_filtered_R2.fastq"),
    output:
        out    = os.path.join(dirs['kraken'], "{sample}.kraken.out"),
        report = os.path.join(dirs['kraken'], "{sample}.kraken.report"),
    params:
        db = config['kraken_db']
    log:
        os.path.join(dirs['logs'], "kraken2_{sample}.log")
    threads: 20
    resources:
        mem_gb = 20
    message: "Running {rule} on {wildcards.sample}"
    shell:
        "module load ngs tools kraken2/2.1.3; "
        "kraken2 --threads {threads} --db {params.db} --paired "
        "--confidence 0.1 --report-zero-counts "
        "--report {output.report} --output {output.out} "
        "{input.r1} {input.r2} > {log} 2>&1"


##############
# Shovill: de novo assembly
##############

rule shovill:
    input:
        r1 = os.path.join(dirs['bbtools'], "{sample}/bb_filtered_R1.fastq"),
        r2 = os.path.join(dirs['bbtools'], "{sample}/bb_filtered_R2.fastq"),
    output:
        os.path.join(dirs['shovill'], "{sample}/contigs.fa")
    params:
        outdir = os.path.join(dirs['shovill'], "{sample}")
    log:
        os.path.join(dirs['logs'], "shovill_{sample}.log")
    threads: 8
    resources:
        mem_gb = 20
    message: "Running {rule} on {wildcards.sample}"
    shell:
        "module load ngs tools gcc/15.1.0 perl/5.36.1 megahit/1.2.9 velvet/1.2.10 "
        "lighter/1.1.2 flash/1.2.11 samtools/1.22.1 bwa/0.7.17 mash/2.3 seqtk/1.3 "
        "pigz/2.8 samclip/0.2 spades/4.2.0 skesa/2.4.0 shovill/1.1.0; "
        "shovill --cpus {threads} --force --outdir {params.outdir} "
        "--R1 {input.r1} --R2 {input.r2} > {log} 2>&1"


rule make_assembly_links:
    input:
        os.path.join(dirs['shovill'], "{sample}/contigs.fa")
    output:
        os.path.join(dirs['assemblies'], "{sample}.fna")
    shell:
        "ln -rs {input} {output}"


##############
# QUAST: assembly quality assessment (all samples in one run)
##############

rule quast:
    input:
        expand(os.path.join(dirs['assemblies'], "{sample}.fna"), sample=IDS)
    output:
        os.path.join(dirs['quast'], "report.tsv")
    params:
        outdir = dirs['quast']
    log:
        os.path.join(dirs['logs'], "quast.log")
    shell:
        "module load ngs tools gcc/15.1.0 perl/5.36.1 quast/5.2.0; "
        "quast.py --min-contig 500 -o {params.outdir} {input} > {log} 2>&1"


##############
# MLST: multi-locus sequence typing
##############

rule mlst:
    input:
        os.path.join(dirs['shovill'], "{sample}/contigs.fa")
    output:
        os.path.join(dirs['mlst'], "{sample}.tsv")
    log:
        os.path.join(dirs['logs'], "mlst_{sample}.log")
    message: "Running {rule} on {wildcards.sample}"
    shell:
        "module load tools perl/5.36.1 ncbi-blast/2.17.0+ mlst/2.22.0 any2fasta/0.4.2; "
        "mlst --nopath {input} > {output} 2> {log}"


##############
# ResFinder via abricate
##############

rule resfinder:
    input:
        os.path.join(dirs['assemblies'], "{sample}.fna")
    output:
        os.path.join(dirs['resistance'], "{sample}/abricate_resfinder.txt")
    params:
        mincov = config.get('resfinder_mincov', 60),
        minid  = config.get('resfinder_minid', 90),
    log:
        os.path.join(dirs['logs'], "resfinder_{sample}.log")
    threads: 4
    message: "Running {rule} on {wildcards.sample}"
    shell:
        "module load ngs tools gcc/15.1.0 perl/5.36.1 ncbi-blast/2.17.0+ "
        "emboss/6.6.0 any2fasta/0.4.2 abricate/1.0.1; "
        "abricate --db resfinder --mincov {params.mincov} --minid {params.minid} "
        "--threads {threads} {input} > {output} 2> {log}"


##############
# AMRFinderPlus
# Set 'species' in config.yaml to enable organism-specific detection (e.g. Enterococcus_faecalis).
# Leave unset or blank to run without -O (species-agnostic).
##############

rule amrfinderplus:
    input:
        os.path.join(dirs['assemblies'], "{sample}.fna")
    output:
        os.path.join(dirs['amrfinderplus'], "{sample}.tsv")
    params:
        org_flag = ("-O " + config['species']) if config.get('species') else ""
    log:
        os.path.join(dirs['logs'], "amrfinderplus_{sample}.log")
    threads: 4
    message: "Running {rule} on {wildcards.sample}"
    shell:
        "module load amrfinder/3.11.20; "
        "amrfinder --threads {threads} -n {input} --plus {params.org_flag} -o {output} 2> {log}"


##############
# VFDB via abricate
##############

rule abricate_vfdb:
    input:
        os.path.join(dirs['assemblies'], "{sample}.fna")
    output:
        os.path.join(dirs['resistance'], "{sample}/abricate_vfdb.txt")
    params:
        mincov = config.get('vfdb_mincov', 60),
        minid  = config.get('vfdb_minid', 80),
    log:
        os.path.join(dirs['logs'], "abricate_vfdb_{sample}.log")
    threads: 4
    message: "Running {rule} on {wildcards.sample}"
    shell:
        "module load ngs tools gcc/15.1.0 perl/5.36.1 ncbi-blast/2.17.0+ "
        "emboss/6.6.0 any2fasta/0.4.2 abricate/1.0.1; "
        "abricate --db vfdb --mincov {params.mincov} --minid {params.minid} "
        "--threads {threads} {input} > {output} 2> {log}"


##############
# PlasmidFinder via abricate
##############

rule plasmidfinder:
    input:
        os.path.join(dirs['assemblies'], "{sample}.fna")
    output:
        os.path.join(dirs['plasmids'], "{sample}/abricate_plasmidfinder.txt")
    params:
        mincov = config.get('plasmidfinder_mincov', 60),
        minid  = config.get('plasmidfinder_minid', 80),
    log:
        os.path.join(dirs['logs'], "plasmidfinder_{sample}.log")
    threads: 4
    message: "Running {rule} on {wildcards.sample}"
    shell:
        "module load ngs tools gcc/15.1.0 perl/5.36.1 ncbi-blast/2.17.0+ "
        "emboss/6.6.0 any2fasta/0.4.2 abricate/1.0.1; "
        "abricate --db plasmidfinder --mincov {params.mincov} --minid {params.minid} "
        "--threads {threads} {input} > {output} 2> {log}"


##############
# MOB-suite mob_recon: plasmid reconstruction and typing
##############

rule mob_recon:
    input:
        os.path.join(dirs['assemblies'], "{sample}.fna")
    output:
        contig_report = os.path.join(dirs['plasmids'], "{sample}/mob_recon/contig_report.txt"),
        chromosome    = os.path.join(dirs['plasmids'], "{sample}/mob_recon/chromosome.fasta"),
    params:
        outdir = os.path.join(dirs['plasmids'], "{sample}/mob_recon")
    log:
        os.path.join(dirs['logs'], "mob_recon_{sample}.log")
    threads: 4
    message: "Running {rule} on {wildcards.sample}"
    shell:
        "module load ngs tools mob-suite/3.1.8; "
        "mob_recon --infile {input} --outdir {params.outdir} "
        "--num_threads {threads} --force 2> {log}"
