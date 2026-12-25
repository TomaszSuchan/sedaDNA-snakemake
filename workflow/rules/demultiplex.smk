import pandas as pd
from collections import defaultdict
import os

# Function to get barcode lengths for a specific library
def get_library_barcode_lengths(project, library):
    """Get barcode lengths present in a specific library"""
    barcode_file = config["projects"][project]["libraries"][library]["barcode_file"]
    if os.path.exists(barcode_file):
        df = pd.read_csv(barcode_file)
        return sorted(df['sample_tag'].str.len().unique().tolist())
    return []

# Create a dictionary mapping libraries to their barcode lengths
LIBRARY_BARCODE_LENGTHS = {
    project: {
        lib: get_library_barcode_lengths(project, lib) 
        for lib in PROJECT_LIBRARIES[project]
    }
    for project in PROJECTS
}

# Validate barcode files before processing
rule validate_barcodes:
    input:
        lambda wildcards: config["projects"][wildcards.project]["libraries"][wildcards.library]["barcode_file"]
    output:
        "results/{project}/validation/{library}.barcode_validation.txt"
    run:
        try:
            df = pd.read_csv(input[0])
        except Exception as e:
            raise ValueError(f"Failed to read barcode file '{input[0]}': {e}")
        
        # Validation checks
        required_columns = ['experiment', 'sample', 'sample_tag', 'forward_primer', 'reverse_primer']
        missing_columns = [col for col in required_columns if col not in df.columns]
        
        if missing_columns:
            raise ValueError(f"Missing required columns in {input[0]}: {missing_columns}")
        
        # Check for duplicate barcodes
        duplicates = df[df.duplicated('sample_tag', keep=False)]
        if not duplicates.empty:
            print(f"Warning: Duplicate barcodes found in {input[0]}:")
            print(duplicates[['sample', 'sample_tag']])
        
        # Check barcode lengths
        barcode_lengths = df['sample_tag'].str.len().value_counts().sort_index()
        print(f"Barcode length distribution for {wildcards.library}:")
        for length, count in barcode_lengths.items():
            print(f"  {int(length)}bp: {int(count)} barcodes")
        
        # Check for primer consistency
        unique_forward = df['forward_primer'].nunique()
        unique_reverse = df['reverse_primer'].nunique()
        
        # Write validation results
        with open(output[0], 'w') as f:
            f.write(f"Validation completed for {wildcards.library}\n")
            f.write(f"Total barcodes: {len(df)}\n")
            # Convert dict keys and values to regular Python ints
            f.write(f"Barcode lengths: {dict((int(k), int(v)) for k, v in barcode_lengths.items())}\n")
            f.write(f"Unique forward primers: {unique_forward}\n")
            f.write(f"Unique reverse primers: {unique_reverse}\n")
            if duplicates.empty:
                f.write("No duplicate barcodes found\n")
            else:
                f.write(f"Warning: {len(duplicates)} duplicate barcodes found\n")

# Project-level sanity checks after all barcode files are validated
rule validate_samples:
    input:
        barcode_files=lambda wildcards: [
            config["projects"][wildcards.project]["libraries"][lib]["barcode_file"]
            for lib in PROJECT_LIBRARIES[wildcards.project]
        ],
        validations=lambda wildcards: expand(
            "results/{project}/validation/{library}.barcode_validation.txt",
            project=wildcards.project,
            library=PROJECT_LIBRARIES[wildcards.project]
        )
    output:
        all_replicates_table="results/{project}/validation/{project}.all_replicates.tsv",
        sample_replicates_table="results/{project}/validation/{project}.sample_replicates.tsv",
        lb_pb_library_table="results/{project}/validation/{project}.LB_PB_replicates.tsv",
        sb_sampling_table="results/{project}/validation/{project}.SB_replicates.tsv",
        ib_isolation_table="results/{project}/validation/{project}.IB_replicates.tsv",
        duplicate_identity_table="results/{project}/validation/{project}.duplicate_sample_identity.tsv",
        sample_name_errors_table="results/{project}/validation/{project}.sample_name_errors.tsv",
        missing_blanks_table="results/{project}/validation/{project}.missing_blanks.tsv",
        tag_conflicts_table="results/{project}/validation/{project}.tag_conflicts.tsv"
    run:
        import re
        from itertools import combinations

        def detect_blank_type(sample_name):
            if sample_name.startswith("LB_"):
                return "LB"
            if sample_name.startswith("PB_"):
                return "PB"
            if sample_name.startswith("IB_"):
                return "IB"
            if sample_name.startswith("SB_") or "_SB_" in sample_name:
                return "SB"
            return "SAMPLE"

        def extract_replicate(sample_name):
            match = re.search(r"_(\d+)$", sample_name)
            return int(match.group(1)) if match else None

        def sample_no_replicate(sample_name):
            return re.sub(r"_\d+$", "", sample_name)

        def parse_sample_name(sample_name, library_config):
            parts = str(sample_name).split("_")
            blank_type = detect_blank_type(sample_name)
            errors = []
            core = None
            depth = None
            sampling_batch = None
            isolation_batch = None
            library = None
            replicate = None
            sampling_id = None

            if blank_type in ("LB", "PB"):
                if len(parts) != 3:
                    errors.append("expected_format_LB_or_PB")
                else:
                    _, library, rep = parts
                    if rep.isdigit():
                        replicate = int(rep)
                    else:
                        errors.append("non_numeric_replicate")
            elif blank_type == "IB":
                if len(parts) != 4:
                    errors.append("expected_format_IB")
                else:
                    _, isolation_batch, library, rep = parts
                    if rep.isdigit():
                        replicate = int(rep)
                    else:
                        errors.append("non_numeric_replicate")
            elif blank_type == "SB":
                if len(parts) != 5 or parts[0] != "SB":
                    errors.append("expected_format_SB")
                else:
                    _, sampling_batch, isolation_batch, library, rep = parts
                    sampling_id = f"SB_{sampling_batch}_{isolation_batch}"
                    if rep.isdigit():
                        replicate = int(rep)
                    else:
                        errors.append("non_numeric_replicate")
            else:
                if len(parts) != 6:
                    errors.append("expected_format_SAMPLE")
                else:
                    core, depth, sampling_batch, isolation_batch, library, rep = parts
                    if rep.isdigit():
                        replicate = int(rep)
                    else:
                        errors.append("non_numeric_replicate")

            # field formats: a wrong field order (e.g. isolation before session) has the
            # right number of fields, but then no blank matches the sample
            if not errors:
                if blank_type in ("SAMPLE", "SB") and not re.fullmatch(r"s\d+", sampling_batch):
                    errors.append("session_not_like_s1")
                if blank_type not in ("LB", "PB") and not re.fullmatch(r"\d{6}|i\d+", isolation_batch):
                    errors.append("isolation_not_YYMMDD_or_i1")

            return pd.Series({
                "blank_type": blank_type,
                "core": core,
                "depth": depth,
                "sampling_batch": sampling_batch,
                "isolation_batch": isolation_batch,
                "library_from_sample": library,
                "replicate": replicate,
                "sampling_id": sampling_id,
                "sample_name_error": ";".join(errors)
            })

        rows = []
        for lib in PROJECT_LIBRARIES[wildcards.project]:
            barcode_file = config["projects"][wildcards.project]["libraries"][lib]["barcode_file"]
            df = pd.read_csv(barcode_file)
            df["library_config"] = lib
            df["barcode_file"] = barcode_file
            rows.append(df)

        combined = pd.concat(rows, ignore_index=True)
        parsed = combined.apply(
            lambda row: parse_sample_name(row["sample"], row["library_config"]),
            axis=1
        )
        combined = pd.concat([combined, parsed], axis=1)
        combined["replicate"] = combined["replicate"].fillna(combined["sample"].map(extract_replicate))
        combined["sample_no_replicate"] = combined["sample"].map(sample_no_replicate)

        # one barcode file = one library: another library in a name would link the PCR
        # to the LB / PB of the wrong library
        for lib, group in combined[combined["sample_name_error"] == ""].groupby("library_config"):
            counts = group["library_from_sample"].value_counts()
            if len(counts) > 1:
                wrong = group.index[group["library_from_sample"] != counts.index[0]]
                combined.loc[wrong, "sample_name_error"] = f"library_differs_from_{counts.index[0]}_in_same_file"

        combined_valid = combined[combined["sample_name_error"] == ""].copy()

        # session codes (s1, s2...) are unique in the lab database, and one session can
        # cover several drives of a core, so the core is not part of the key
        combined_valid["sampling_unit"] = combined_valid["sampling_batch"]
        combined_valid["marker"] = (
            combined_valid["forward_primer"].str.upper() + "/" + combined_valid["reverse_primer"].str.upper()
        )

        all_replicates_table = (
            combined_valid
            .groupby(["sample_no_replicate"], dropna=False)
            .agg(
                n_replicates=("replicate", "nunique")
            )
            .reset_index()
            .sort_values(["sample_no_replicate"])
            .rename(columns={"sample_no_replicate": "sample"})
        )
        all_replicates_table.to_csv(output.all_replicates_table, sep="\t", index=False)

        sample_replicates = (
            combined_valid[combined_valid["blank_type"] == "SAMPLE"]
            .assign(
                sample_no_library_replicate=lambda df: df["sample"].map(
                    lambda s: "_".join(str(s).split("_")[:-2]) if len(str(s).split("_")) >= 2 else str(s)
                )
            )
            .groupby(["sample_no_library_replicate"], dropna=False)
            .agg(n_replicates=("sample", "size"))
            .reset_index()
            .sort_values(["sample_no_library_replicate"])
            .rename(columns={"sample_no_library_replicate": "sample"})
        )
        sample_replicates.to_csv(output.sample_replicates_table, sep="\t", index=False)

        libraries = (
            combined_valid[["library_from_sample"]]
            .dropna()
            .drop_duplicates()
            .rename(columns={"library_from_sample": "library"})
            .sort_values("library")
        )

        lb_counts = (
            combined_valid[combined_valid["blank_type"] == "LB"]
            .groupby("library_from_sample", dropna=False)
            .agg(n_LB_replicates=("replicate", "nunique"))
            .reset_index()
            .rename(columns={"library_from_sample": "library"})
        )
        pb_counts = (
            combined_valid[combined_valid["blank_type"] == "PB"]
            .groupby("library_from_sample", dropna=False)
            .agg(n_PB_replicates=("replicate", "nunique"))
            .reset_index()
            .rename(columns={"library_from_sample": "library"})
        )
        lb_pb_per_library = (
            libraries
            .merge(lb_counts, on="library", how="left")
            .merge(pb_counts, on="library", how="left")
            .fillna(0)
        )
        lb_pb_per_library["n_LB_replicates"] = lb_pb_per_library["n_LB_replicates"].astype(int)
        lb_pb_per_library["n_PB_replicates"] = lb_pb_per_library["n_PB_replicates"].astype(int)
        lb_pb_per_library.to_csv(output.lb_pb_library_table, sep="\t", index=False)

        sampling_base = (
            combined_valid[combined_valid["blank_type"].isin(["SAMPLE", "SB"])]
            .loc[:, ["sampling_unit"]]
            .dropna()
            .drop_duplicates()
            .rename(columns={"sampling_unit": "sampling"})
        )
        sb_counts = (
            combined_valid[combined_valid["blank_type"] == "SB"]
            .groupby(["sampling_unit"], dropna=False)
            .agg(n_SB_replicates=("sample", "size"))
            .reset_index()
            .rename(columns={"sampling_unit": "sampling"})
        )
        sb_per_sampling = sampling_base.merge(sb_counts, on=["sampling"], how="left").fillna(0).sort_values(["sampling"])
        sb_per_sampling["n_SB_replicates"] = sb_per_sampling["n_SB_replicates"].astype(int)
        sb_per_sampling = sb_per_sampling[["sampling", "n_SB_replicates"]]
        sb_per_sampling.to_csv(output.sb_sampling_table, sep="\t", index=False)

        isolation_base = (
            combined_valid[combined_valid["blank_type"].isin(["SAMPLE", "SB", "IB"])]
            .loc[:, ["isolation_batch"]]
            .dropna()
            .drop_duplicates()
            .rename(columns={"isolation_batch": "isolation"})
        )
        ib_counts = (
            combined_valid[combined_valid["blank_type"] == "IB"]
            .groupby(["isolation_batch"], dropna=False)
            .agg(n_IB_replicates=("sample", "size"))
            .reset_index()
            .rename(columns={"isolation_batch": "isolation"})
        )
        ib_per_isolation = (
            isolation_base
            .merge(ib_counts, on=["isolation"], how="left")
            .fillna(0)
            .sort_values(["isolation"])
        )
        ib_per_isolation["n_IB_replicates"] = ib_per_isolation["n_IB_replicates"].astype(int)
        ib_per_isolation = ib_per_isolation[["isolation", "n_IB_replicates"]]
        ib_per_isolation.to_csv(output.ib_isolation_table, sep="\t", index=False)

        # samples not covered by a blank of a given type (same keys as process_motu.R).
        # As in the lab database, IB and SB are needed for every marker (primer pair) used
        # for the samples, in any library; here only the libraries of this project count.
        samples_valid = combined_valid[combined_valid["blank_type"] == "SAMPLE"]
        missing_blanks = []
        for blank, key in [("LB", "library_from_sample"), ("PB", "library_from_sample"),
                           ("IB", "isolation_batch"), ("SB", "sampling_unit")]:
            blanks = combined_valid[combined_valid["blank_type"] == blank]
            present = set(zip(blanks[key], blanks["marker"]))
            for (value, marker), group in samples_valid.groupby([key, "marker"]):
                if (value, marker) not in present:
                    names = sorted(set(group["sample_no_replicate"]))
                    missing_blanks.append([blank, value, marker, len(names), ";".join(names)])
        pd.DataFrame(missing_blanks, columns=["blank_type", "key", "marker", "n_samples", "samples"]).to_csv(
            output.missing_blanks_table, sep="\t", index=False)

        duplicate_identity = (
            combined_valid
            .groupby(
                ["sample"],
                dropna=False
            )
            .agg(
                n_rows=("sample", "size"),
                sample_tags=("sample_tag", lambda x: ";".join(sorted(set([str(v) for v in x])))),
                config_libraries=("library_config", lambda x: ";".join(sorted(set([str(v) for v in x])))),
                barcode_files=("barcode_file", lambda x: ";".join(sorted(set([str(v) for v in x])))),
                demux_files=("library_config", lambda x: ";".join(sorted(set(
                    [
                        f"results/{wildcards.project}/sequences/{str(v)}.demux.fastq.gz"
                        for v in x if pd.notna(v)
                    ]
                ))))
            )
            .reset_index()
        )
        duplicate_identity = (
            duplicate_identity[duplicate_identity["n_rows"] > 1]
            .loc[:, ["sample", "n_rows", "config_libraries", "barcode_files", "demux_files", "sample_tags"]]
            .sort_values(["sample"])
        )
        duplicate_identity.to_csv(output.duplicate_identity_table, sep="\t", index=False)

        sample_name_errors = combined[combined["sample_name_error"] != ""][
            ["library_config", "sample", "sample_tag", "sample_name_error"]
        ].copy()
        sample_name_errors = sample_name_errors.sort_values(["library_config", "sample"])
        sample_name_errors.to_csv(output.sample_name_errors_table, sep="\t", index=False)

        # tags that cannot be told apart within one library and primer pair. The tag is read
        # next to the primer and every tag length is demultiplexed separately, so if a longer
        # tag ends with a shorter one, its reads are assigned to both samples
        def split_tag(tag):
            # "aaa" = the same tag on both primers, "aaa:ccc" = forward:reverse
            forward, _, reverse = str(tag).strip().upper().partition(":")
            return forward, reverse or forward

        def tag_ends_with(tag, other):
            return all(t.endswith(o) for t, o in zip(split_tag(tag), split_tag(other)))

        tags = combined[["library_config", "sample", "sample_tag"]].assign(
            marker=combined["forward_primer"].str.strip().str.upper()
            + "/" + combined["reverse_primer"].str.strip().str.upper()
        )
        tag_conflicts = []
        for (lib, marker), group in tags.groupby(["library_config", "marker"]):
            for (s1, t1), (s2, t2) in combinations(zip(group["sample"], group["sample_tag"]), 2):
                if split_tag(t1) == split_tag(t2):
                    tag_conflicts.append([lib, marker, "duplicate_tag", s1, t1, s2, t2])
                elif tag_ends_with(t1, t2):
                    tag_conflicts.append([lib, marker, "tag_ends_with_other_tag", s1, t1, s2, t2])
                elif tag_ends_with(t2, t1):
                    tag_conflicts.append([lib, marker, "tag_ends_with_other_tag", s2, t2, s1, t1])
        pd.DataFrame(tag_conflicts, columns=[
            "library_config", "marker", "conflict", "sample", "sample_tag", "other_sample", "other_tag"
        ]).to_csv(output.tag_conflicts_table, sep="\t", index=False)

rule validate_samples_gate:
    input:
        duplicate_identity_table="results/{project}/validation/{project}.duplicate_sample_identity.tsv",
        sample_name_errors_table="results/{project}/validation/{project}.sample_name_errors.tsv",
        missing_blanks_table="results/{project}/validation/{project}.missing_blanks.tsv",
        tag_conflicts_table="results/{project}/validation/{project}.tag_conflicts.tsv"
    output:
        "results/{project}/validation/{project}.validation_passed.txt"
    run:
        duplicate_count = len(pd.read_csv(input.duplicate_identity_table, sep="\t"))
        name_error_count = len(pd.read_csv(input.sample_name_errors_table, sep="\t"))
        tag_conflict_count = len(pd.read_csv(input.tag_conflicts_table, sep="\t"))
        missing = pd.read_csv(input.missing_blanks_table, sep="\t", dtype=str)
        with open(output[0], "w") as f:
            if duplicate_count > 0 or name_error_count > 0 or tag_conflict_count > 0:
                f.write(
                    "FAIL\t"
                    f"duplicate_sample_identities={duplicate_count}\t"
                    f"sample_name_errors={name_error_count}\t"
                    f"tag_conflicts={tag_conflict_count}\t"
                    f"duplicate_file={input.duplicate_identity_table}\t"
                    f"errors_file={input.sample_name_errors_table}\t"
                    f"tag_conflicts_file={input.tag_conflicts_table}\n"
                )
            else:
                f.write("PASS\tduplicate_sample_identities=0\tsample_name_errors=0\ttag_conflicts=0\n")
            # missing blanks do not stop the run (a blank type may be left out by design)
            for _, row in missing.iterrows():
                f.write(f"WARNING\tno_{row['blank_type']}_in_this_project_for={row['key']}\t"
                        f"marker={row['marker']}\tn_samples={row['n_samples']}\n")

# Split barcode files by length (dynamic)
rule split_barcodes:
    input:
        barcodes=lambda wildcards: config["projects"][wildcards.project]["libraries"][wildcards.library]["barcode_file"],
        validation="results/{project}/validation/{library}.barcode_validation.txt",
        # ancient: re-running the validation alone does not repeat this step; a changed
        # barcode file does, as it is an input above
        sample_validation=ancient("results/{project}/validation/{project}.validation_asserted.txt")
    output:
        "results/{project}/sequences/barcodes-{library}_{length}bp_only.txt"
    params:
        matching=lambda wildcards: config["projects"][wildcards.project]["parameters"]["obimultiplex"]["matching"],
        primer_mismatches=lambda wildcards: config["projects"][wildcards.project]["parameters"]["obimultiplex"]["primer_mismatches"],
        indels=lambda wildcards: str(config["projects"][wildcards.project]["parameters"]["obimultiplex"]["indels"]).lower()
    run:
        # Read the barcode CSV file
        df = pd.read_csv(input.barcodes)
        
        # Extract the target length from wildcards
        target_length = int(wildcards.length)
        
        # Create header for OBITools barcode files
        header_lines = [
            f"@param,matching,{params.matching}",
            f"@param,primer_mismatches,{params.primer_mismatches}",
            f"@param,indels,{params.indels}",
            "experiment,sample,sample_tag,forward_primer,reverse_primer"
        ]
        
        # Filter by barcode length
        df_filtered = df[df['sample_tag'].str.len() == target_length].copy()
        
        # Write barcode file for this length
        with open(output[0], 'w') as f:
            f.write('\n'.join(header_lines) + '\n')
            for _, row in df_filtered.iterrows():
                f.write(f"{row['experiment']},{row['sample']},{row['sample_tag']},{row['forward_primer']},{row['reverse_primer']}\n")
        
        print(f"Created barcode file for {wildcards.library} with {len(df_filtered)} {target_length}bp barcodes")

# Pair reads and keep only merged
rule pair_reads:
    input:
        fvd=lambda wildcards: config["projects"][wildcards.project]["libraries"][wildcards.library]["forward"],
        rev=lambda wildcards: config["projects"][wildcards.project]["libraries"][wildcards.library]["reverse"],
        # ancient: a changed barcode file must pass validation, but does not repeat this step
        validation=ancient("results/{project}/validation/{project}.validation_asserted.txt")
    output:
        temp("results/{project}/sequences/{library}.paired.fastq.gz")
    params:
        gap_penalty = lambda wildcards: config["projects"][wildcards.project]["parameters"]["obipairing"].get("gap-penalty", 2.0),
        min_identity = lambda wildcards: config["projects"][wildcards.project]["parameters"]["obipairing"].get("min-identity", 0.9),
        min_overlap = lambda wildcards: config["projects"][wildcards.project]["parameters"]["obipairing"].get("min-overlap", 20),
        penalty_scale = lambda wildcards: config["projects"][wildcards.project]["parameters"]["obipairing"].get("penalty-scale", 1.0),
    log:
        "logs/{project}/{library}.paired.log"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"].get("max-cpu", 1)
    resources:
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["obipairing"].get("time", 60),
        mem_mb = config["parameters"]["max-cpu"] * config["parameters"]["mem-per-cpu"]
    shell:
        """
        obipairing \
        -F {input.fvd} -R {input.rev} \
        --gap-penalty {params.gap_penalty} \
        --min-identity {params.min_identity} \
        --min-overlap {params.min_overlap} \
        --penalty-scale {params.penalty_scale} \
        --max-cpu {threads} 2> {log} | \
        obigrep \
        -p 'annotations["mode"]=="alignment"' \
        --compress > {output} 2>> {log}
        """

# Demultiplex with different barcode lengths
rule demultiplex:
    input:
        fastq="results/{project}/sequences/{library}.paired.fastq.gz",
        barcodes="results/{project}/sequences/barcodes-{library}_{length}bp_only.txt"
    output:
        temp("results/{project}/sequences/{library}.demux_{length}bp.fastq.gz")
    log:
        "logs/{project}/{library}.demux_{length}bp.log"
    threads: lambda wildcards: config["projects"][wildcards.project]["parameters"].get("max-cpu", 1)
    resources:
        runtime = lambda wildcards: config["projects"][wildcards.project]["parameters"]["obimultiplex"].get("time", 60),
        mem_mb = config["parameters"]["max-cpu"] * config["parameters"]["mem-per-cpu"]
    shell:
        """
        obimultiplex --tag-list {input.barcodes} \
        --max-cpu {threads} \
        --compress \
        {input.fastq} > {output} 2> {log}
        """

# Concatenate all demultiplexed files per library
def get_demux_inputs(wildcards):
    """Get all demux files for a library based on its barcode lengths"""
    lengths = LIBRARY_BARCODE_LENGTHS[wildcards.project][wildcards.library]
    return [f"results/{wildcards.project}/sequences/{wildcards.library}.demux_{length}bp.fastq.gz" for length in lengths]

rule concat_barcodes:
    input:
        get_demux_inputs
    output:
        temp("results/{project}/sequences/{library}.demux.fastq.gz")
    shell:
        """
        cat {input} > {output}
        """