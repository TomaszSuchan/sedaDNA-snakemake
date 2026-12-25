rule download_ncbitaxo:
    output:
        "data/ncbitaxo.tgz"
    shell:
        """
        obitaxonomy --download-ncbi --out data/ncbitaxo.tgz
        """

rule merge_all_libraries:
    input:
        lambda wildcards: expand("results/{project}/sequences/{library}.demux.uniq.filtered.denoised.fasta.gz",
                                project=wildcards.project,
                                library=PROJECT_LIBRARIES[wildcards.project])
    output:
        "results/{project}/sequences/{project}-merged.fasta.gz"
    shell:
        """
        cat {input} > {output}
        """

rule classify:
    input:
        fasta = "results/{project}/sequences/{project}-merged.fasta.gz",
        taxonomy = "data/ncbitaxo.tgz",
        # an input, so that a changed database repeats the classification
        db = lambda wildcards: config["projects"][wildcards.project]["parameters"]["reference_dbs"][wildcards.db]
    output:
        temp("results/{project}/classified/{project}-{db}.classified.fasta")
    log:
        "logs/{project}/{project}-{db}.classified.log"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"].get("max-cpu", 1)
    resources:
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["obitag"].get("time", 60),
        mem_mb = config["parameters"]["max-cpu"] * config["parameters"]["mem-per-cpu"]
    shell:
        """
        obitag --max-cpu {threads} \
        -t {input.taxonomy} \
        -R {input.db} \
        {input.fasta} \
        > {output} 2> {log}
        """

rule remove_annotations:
    input:
        "results/{project}/classified/{project}-{db}.classified.fasta"
    output:
        "results/{project}/classified/{project}-{db}.classified.no_annot.fasta"
    log:
        "logs/{project}/{project}-{db}.classified.no_annot.log"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"].get("max-cpu", 1)
    resources:
        mem_mb = config["parameters"]["max-cpu"] * config["parameters"]["mem-per-cpu"]
    shell:
        """
        obiannotate  --max-cpu {threads} \
             --delete-tag=obiclean_head \
             --delete-tag=obiclean_headcount \
             --delete-tag=obiclean_internalcount \
             --delete-tag=obiclean_samplecount \
             --delete-tag=obiclean_singletoncount \
             {input} | \
             obiannotate --number | \
             obiannotate --set-id 'sprintf("seq%04d",annotations.seq_number)' \
             > {output} 2> {log}
        """

rule export_motu_tables:
    input:
        "results/{project}/classified/{project}-{db}.classified.no_annot.fasta"
    output:
        "results/{project}/classified/{project}-{db}.motu_table.csv"
    log:
        "logs/{project}/{project}-{db}.motu_table.log"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"].get("max-cpu", 1)
    resources:
        mem_mb = config["parameters"]["max-cpu"] * config["parameters"]["mem-per-cpu"]
    shell:
        """
        obimatrix --max-cpu {threads} \
        --map obiclean_weight \
          {input} \
          > {output} 2> {log}
        """

rule export_classification_tables:
    input:
        "results/{project}/classified/{project}-{db}.classified.no_annot.fasta"
    output:
        "results/{project}/classified/{project}-{db}.classification_table.csv"
    log:
        "logs/{project}/{project}-{db}.classification_table.log"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"].get("max-cpu", 1)
    resources:
        mem_mb = config["parameters"]["max-cpu"] * config["parameters"]["mem-per-cpu"]
    shell:
        """
        obicsv --max-cpu {threads} \
        --auto -i -s \
        {input} \
        > {output} 2> {log}
        """