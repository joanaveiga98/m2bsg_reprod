import pandas
import os
import requests

def download_if_missing(url, folder):
    """
    Download file from URL into folder if it does not already exist.
    """
    os.makedirs(folder, exist_ok=True)
    filename = os.path.basename(url)
    filepath = os.path.join(folder, filename)

    if os.path.exists(filepath):
        print(f"File already exists: {filepath}")
        return filepath

    print(f"Downloading {filename}...")
    response = requests.get(url, stream=True)
    response.raise_for_status()

    with open(filepath, "wb") as f:
        for chunk in response.iter_content(chunk_size=8192):
            f.write(chunk)

    print(f"Download complete: {filepath}")
    return filepath

configfile: "config/config.yaml"

NB_SAMPLES = int(config['NB_SAMPLES'])

study_sdrf_txt = download_if_missing(config["study_sdrf_txt"], 'results')

df = pandas.read_csv(study_sdrf_txt, sep="\t")
SAMPLE = [(x.split('/')[-1]).replace('_1.fastq.gz', '') for x in df['Comment[FASTQ_URI]'][4:(NB_SAMPLES*2):2].tolist()]
URL1 = df['Comment[FASTQ_URI]'][4:(NB_SAMPLES*2):2].tolist()
URL2 = df['Comment[FASTQ_URI]'][5:(NB_SAMPLES*2):2].tolist()
URLS = [[URL1[i], URL2[i]] for i, x in enumerate(URL1)]
sample2url_dic = dict(zip(SAMPLE, URLS))

fasta = config['fasta']
gtf = config['gtf']

basename_fasta_gz = os.path.basename(config['fasta'])
basename_fasta = basename_fasta_gz.replace('.gz', '')
basename_gtf_gz = os.path.basename(config['gtf'])
basename_gtf = basename_gtf_gz.replace('.gz', '')

rule all:
    input:
        "results/multiqc/multiqc_report.html",

rule multiqc:
    input:
        expand("results/fastqc/{smp}_1_fastqc.html", smp=SAMPLE),
        expand("results/fastqc/{smp}_2_fastqc.html", smp=SAMPLE),
        expand("results/fastqc_trim/{smp}_1_fastqc.html", smp=SAMPLE),
        expand("results/fastqc_trim/{smp}_2_fastqc.html", smp=SAMPLE),
        expand("results/counts/{smp}_counts.txt", smp=SAMPLE),
    output:
        "results/multiqc/multiqc_report.html",
    conda: "workflow/envs/multiqc.yaml"
    container: "docker://quay.io/biocontainers/multiqc:1.21--pyhdfd78af_0"
    shell:
        """
        rm -rf $(dirname {output[0]})
        multiqc $(dirname $(dirname {output[0]})) --outdir $(dirname {output[0]})
        """

rule featureCounts:
    input:
        bam="results/star/{smp}Aligned.sortedByCoord.out.bam",
        gtf=f"results/gtf/{basename_gtf}",
    output:
        counts="results/counts/{smp}_counts.txt",
        summary="results/counts/{smp}_counts.txt.summary"
    conda: "workflow/envs/subread.yaml"
    container: "docker://quay.io/biocontainers/subread:2.0.3--h7132678_1"
    shell:
        """
        mkdir -p $(dirname {output.counts})
        featureCounts -p -O -T 4 -a {input.gtf} -o {output.counts} {input.bam}
        """

rule star:
    input:
        r1="results/trimmomatic/{smp}_1.fq.gz",
        r2="results/trimmomatic/{smp}_2.fq.gz",
        index_done=f"results/star_index/{basename_fasta}/.done"
    output:
        "results/star/{smp}Aligned.sortedByCoord.out.bam",
    conda: "workflow/envs/star.yaml"
    container: "docker://quay.io/biocontainers/star:2.7.10b--h9ee0642_0"
    shell:
        """
        STAR --genomeDir $(dirname {input.index_done}) \
            --runThreadN 4 \
            --readFilesIn {input.r1} {input.r2} \
            --outFileNamePrefix $(dirname {output[0]})/{wildcards.smp} \
            --outSAMtype BAM SortedByCoordinate \
            --readFilesCommand zcat \
            --outFilterMultimapNmax 1
        """

rule fastqc_trim:
    input:
        r1="results/trimmomatic/{smp}_1.fq.gz",
        r2="results/trimmomatic/{smp}_2.fq.gz",
    output:
        r1="results/fastqc_trim/{smp}_1_fastqc.html",
        r2="results/fastqc_trim/{smp}_2_fastqc.html",
    conda: "workflow/envs/fastqc.yaml"
    container: "docker://quay.io/biocontainers/fastqc:0.12.1--hdfd78af_0"
    shell:
        """
        mkdir -p $(dirname {output.r1})
        fastqc --outdir $(dirname {output.r1}) {input.r1} {input.r2}
        """

rule trimmomatic:
    input:
        r1="results/fastq/{smp}_1.fastq.gz",
        r2="results/fastq/{smp}_2.fastq.gz",
    output:
        r1="results/trimmomatic/{smp}_1.fq.gz",
        r2="results/trimmomatic/{smp}_2.fq.gz",
        r1u="results/trimmomatic/{smp}_1u.fq.gz",
        r2u="results/trimmomatic/{smp}_2u.fq.gz",
    conda: "workflow/envs/trimmomatic.yaml"
    container: "docker://quay.io/biocontainers/trimmomatic:0.39--hdfd78af_2"
    shell:
        """
        mkdir -p $(dirname {output.r1})
        trimmomatic PE -threads 4 -phred33 {input.r1} {input.r2} \
            {output.r1} {output.r1u} {output.r2} {output.r2u} \
            SLIDINGWINDOW:4:20 MINLEN:20
        """

rule fastqc:
    input:
        r1="results/fastq/{smp}_1.fastq.gz",
        r2="results/fastq/{smp}_2.fastq.gz",
    output:
        r1="results/fastqc/{smp}_1_fastqc.html",
        r2="results/fastqc/{smp}_2_fastqc.html",
    conda: "workflow/envs/fastqc.yaml"
    container: "docker://quay.io/biocontainers/fastqc:0.12.1--hdfd78af_0"
    shell:
        """
        mkdir -p $(dirname {output.r1})
        fastqc --outdir $(dirname {output.r1}) {input.r1} {input.r2}
        """

rule download_fastq:
    output:
        r1="results/fastq/{smp}_1.fastq.gz",
        r2="results/fastq/{smp}_2.fastq.gz",
    params:
        url1=lambda w: sample2url_dic[w.smp][0],
        url2=lambda w: sample2url_dic[w.smp][1],
    shell:
        """
        mkdir -p $(dirname {output.r1})
        wget -cO {output.r1} {params.url1}
        wget -cO {output.r2} {params.url2}
        """

rule star_index:
    input:
        fasta=f"results/fasta/{basename_fasta}",
        gtf=f"results/gtf/{basename_gtf}"
    output:
        index_done=f"results/star_index/{basename_fasta}/.done"
    params:
        index_dir=f"results/star_index/{basename_fasta}"
    conda: "workflow/envs/star.yaml"
    container: "docker://quay.io/biocontainers/star:2.7.10b--h9ee0642_0"
    shell:
        """
        mkdir -p {params.index_dir}
        STAR --runThreadN 4 \
            --runMode genomeGenerate \
            --genomeDir {params.index_dir} \
            --genomeFastaFiles {input.fasta} \
            --sjdbGTFfile {input.gtf} \
            --sjdbOverhang 99 \
            --genomeSAindexNbases 11
        touch {output.index_done}
        """

rule gunzip_gtf:
    input: f"results/gtf/{basename_gtf_gz}",
    output: f"results/gtf/{basename_gtf}",
    shell: "gunzip -c {input} > {output}"

rule download_gtf:
    output: f"results/gtf/{basename_gtf_gz}",
    params: url=gtf
    shell:
        """
        mkdir -p $(dirname {output})
        wget -cO {output} {params.url}
        """

rule gunzip_fasta:
    input: f"results/fasta/{basename_fasta_gz}",
    output: f"results/fasta/{basename_fasta}",
    shell: "gunzip -c {input} > {output}"

rule download_fasta:
    output: f"results/fasta/{basename_fasta_gz}",
    params: url=fasta
    shell:
        """
        mkdir -p $(dirname {output})
        wget -cO {output} {params.url}
        """