
rule fastqc:
    input:
        lambda wc: READS[wc.read_id]
    output:
        html="results/01_qc/raw/{read_id}_fastqc.html",
        zip="results/01_qc/raw/{read_id}_fastqc.zip"
    threads: 2
    resources:
        mem_mb=4000,
        runtime=120
    log:
        "logs/fastqc/{read_id}.log"
    shell:
        r"""
        module load fastqc/0.12.1

        mkdir -p results/01_qc/raw
        mkdir -p logs/fastqc
        mkdir -p results/01_qc/tmp

        tmp=$(mktemp -d "$PWD/results/01_qc/tmp/fastqc.XXXXXX")
        trap 'rm -rf "$tmp"' EXIT

        fastqc \
            --threads {threads} \
            --outdir "$tmp" \
            {input:q} > {log:q} 2>&1

        mv "$tmp"/*_fastqc.html {output.html:q}
        mv "$tmp"/*_fastqc.zip {output.zip:q}
        """


rule multiqc:
    input:
        expand(
            "results/01_qc/raw/{read_id}_fastqc.zip",
            read_id=READS
        )
    output:
        "results/01_qc/multiqc/multiqc_report.html"
    threads: 1
    resources:
        mem_mb=4000,
        runtime=60
    log:
        "logs/multiqc.log"
    shell:
        r"""
        module load multiqc/1.34

        mkdir -p results/01_qc/multiqc
        mkdir -p logs

        multiqc \
            --force \
            --outdir results/01_qc/multiqc \
            {input:q} > {log:q} 2>&1
        """
