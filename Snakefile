# Snakemake workflow for OBI-tools metabarcoding pipeline

# Load the default configuration, unless --configfile already gave one with projects
# (it is then used alone, not merged with the default)
if "projects" not in config:
    configfile: "config/config.yaml"

# Extract configuration variables
PROJECTS = list(config["projects"].keys())
PROJECT_LIBRARIES = {
    project: list(config["projects"][project]["libraries"].keys())
    for project in PROJECTS
}
PROJECT_DBS = {
    project: list(config["projects"][project]["parameters"]["reference_dbs"].keys())
    for project in PROJECTS
}

# Final outputs. Keep this the first rule: Snakemake runs the first rule by default
rule all:
    input:
        # Validation reports - all projects
        [expand("results/{project}/validation/{library}.barcode_validation.txt",
                project=project,
                library=PROJECT_LIBRARIES[project])
         for project in PROJECTS],
        # Barcode sanity reports - all projects
        [expand([
                "results/{project}/validation/{project}.all_replicates.tsv",
                "results/{project}/validation/{project}.sample_replicates.tsv",
                "results/{project}/validation/{project}.LB_PB_replicates.tsv",
                "results/{project}/validation/{project}.SB_replicates.tsv",
                "results/{project}/validation/{project}.IB_replicates.tsv",
                "results/{project}/validation/{project}.duplicate_sample_identity.tsv",
                "results/{project}/validation/{project}.sample_name_errors.tsv",
                "results/{project}/validation/{project}.tag_conflicts.tsv",
                "results/{project}/validation/{project}.validation_passed.txt",
                "results/{project}/validation/{project}.validation_asserted.txt"
            ],
            project=project)
         for project in PROJECTS],
        # Demultiplexed files - all projects
        [expand("results/{project}/sequences/{library}.demux.fastq.gz",
                project=project,
                library=PROJECT_LIBRARIES[project])
         for project in PROJECTS],
        # Pairing, dereplication stats - all projects
        [expand("results/{project}/stats/{library}.merged_stats.tsv",
                project=project,
                library=PROJECT_LIBRARIES[project])
         for project in PROJECTS],
        # Classified fasta files for each database
        [expand("results/{project}/classified/{project}-{db}.classified.no_annot.fasta",
                project=project,
                db=PROJECT_DBS[project])
         for project in PROJECTS],
        # MOTU tables - all projects
        [expand("results/{project}/classified/{project}-{db}.motu_table.csv",
                project=project,
                db=PROJECT_DBS[project])
         for project in PROJECTS],
        # Classification tables - all projects
        [expand("results/{project}/classified/{project}-{db}.classification_table.csv",
                project=project,
                db=PROJECT_DBS[project])
         for project in PROJECTS],
        # Merged and filtered tables (MergeAndFilter design) - one set per project
        [expand([
                "results/{project}/tables/{project}-sample_summary.tsv",
                "results/{project}/tables/{project}-bio_sample_summary.tsv",
                "results/{project}/tables/{project}-sequences.tsv",
                "results/{project}/tables/{project}-pcrs.tsv",
                "results/{project}/tables/{project}-samples.tsv",
                "results/{project}/tables/{project}-blank_report.tsv",
                "results/{project}/tables/{project}-replicates.tsv.gz",
                "results/{project}/tables/{project}-filter_params.json"
            ],
            project=project)
         for project in PROJECTS],
        # Final clustered taxa table - all projects, all databases
        [expand("results/{project}/tables/{project}-{db}-clustered_taxa_table.csv",
                project=project,
                db=PROJECT_DBS[project])
         for project in PROJECTS]

# Include rules
include: "workflow/rules/demultiplex.smk"
include: "workflow/rules/filter.smk"
include: "workflow/rules/stats.smk"
include: "workflow/rules/classify.smk"
include: "workflow/rules/analyze.smk"

# Stops the run before any processing if validation failed: pair_reads, raw_stats and
# split_barcodes need its output
rule assert_validation:
    input:
        status="results/{project}/validation/{project}.validation_passed.txt",
        errors="results/{project}/validation/{project}.sample_name_errors.tsv",
        tag_conflicts="results/{project}/validation/{project}.tag_conflicts.tsv"
    output:
        "results/{project}/validation/{project}.validation_asserted.txt"
    run:
        status_line = open(input.status).readline().strip()
        if status_line.startswith("FAIL"):
            errors = pd.read_csv(input.errors, sep="\t", dtype=str)
            conflicts = pd.read_csv(input.tag_conflicts, sep="\t", dtype=str)
            shown = "\n".join(
                [f"  {r['sample']}: {r['sample_name_error']}" for _, r in errors.head(10).iterrows()]
                + [f"  {r['library_config']}: {r['conflict']}: {r['sample']} ({r['sample_tag']}), "
                   f"{r['other_sample']} ({r['other_tag']})" for _, r in conflicts.head(10).iterrows()]
            )
            raise ValueError(f"Sample validation failed. {status_line}\n{shown}")
        with open(output[0], "w") as out:
            out.write("Validation asserted.\n")

# Validation-only target
rule validate:
    input:
        # Validation reports - all projects
        [expand("results/{project}/validation/{library}.barcode_validation.txt",
                project=project,
                library=PROJECT_LIBRARIES[project])
         for project in PROJECTS],
        # Sample validation reports - all projects
        [expand([
                "results/{project}/validation/{project}.all_replicates.tsv",
                "results/{project}/validation/{project}.sample_replicates.tsv",
                "results/{project}/validation/{project}.LB_PB_replicates.tsv",
                "results/{project}/validation/{project}.SB_replicates.tsv",
                "results/{project}/validation/{project}.IB_replicates.tsv",
                "results/{project}/validation/{project}.duplicate_sample_identity.tsv",
                "results/{project}/validation/{project}.sample_name_errors.tsv",
                "results/{project}/validation/{project}.tag_conflicts.tsv",
                "results/{project}/validation/{project}.validation_passed.txt",
                "results/{project}/validation/{project}.validation_asserted.txt"
            ],
            project=project)
         for project in PROJECTS]
