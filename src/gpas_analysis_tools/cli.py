import numpy
import pandas
import pathlib
import datetime
import shutil
import re
from tqdm import tqdm

from .species import build_species_table
from .genetics import build_genetics_table

tqdm.pandas()


def split_species(row):
    cols = row["name"].split(" (")
    species = cols[0]
    return species


def correct_tables(
    table_path: str = ".", output_name: str = "MUTATIONS_CORRECTED.parquet"
):
    input = pathlib.Path(table_path)

    print("reading the VARIANTS dataframe")
    variants = pandas.read_parquet(input / "VARIANTS.parquet")
    variants.reset_index(inplace=True)

    print("aggregating..")
    df = (
        variants[
            ["reference_species", "run_accession", "gene", "gene_position", "coverage"]
        ]
        .groupby(
            ["reference_species", "run_accession", "gene", "gene_position"],
            observed=True,
        )
        .max()
    )

    print("reading the MUTATIONS dataframe")
    mutations = pandas.read_parquet(input / "MUTATIONS.parquet")
    mutations.reset_index(inplace=True)
    mutations.set_index(
        ["reference_species", "run_accession", "gene", "gene_position"], inplace=True
    )

    print("joining..")
    mutations = mutations.join(df, how="left")

    mutations["frs"] = mutations["minor_reads"] / mutations["coverage"]

    print("correcting..")
    mask = (mutations.is_minor) & (mutations.frs >= 0.9)
    mutations["mutation"] = mutations["mutation"].astype(object)
    mutations.loc[mask, "mutation"] = mutations[mask]["minor_mutation"]
    mutations["mutation"] = mutations["mutation"].astype("category")
    mutations.loc[mask, "minor_mutation"] = None
    mutations.loc[mask, "minor_reads"] = numpy.nan
    mutations.loc[mask, "frs"] = numpy.nan
    mutations.loc[mask, "is_minor"] = False

    assert (
        len(mutations[mutations.is_minor & (mutations.frs >= 0.9)]) == 0
    ), "Some mutations were not corrected"

    print("writing the new MUTATIONS dataframe to disc")
    mutations.reset_index(inplace=True)
    mutations.set_index(
        ["reference_species", "gene", "mutation", "run_accession"], inplace=True
    )
    mutations["frs"] = mutations["frs"].astype("Float32")
    mutations.to_parquet(
        output_name,
        compression="zstd",
        compression_level=9,
        row_group_size=len(mutations),
        write_statistics=True,
    )


def build_tables(
    master_csv: str | None = None,
    source_files: str = "output/",
    max_samples: int | None = None,
    table_path: str | None = None,
    tablename: str | None = None,
    chunks: int = 1,
    backup_folder: str = "backups/",
):
    if master_csv is None:
        print("No master CSV provided, exiting.")
        return
    master_file = pathlib.Path(master_csv)
    master_table = pandas.read_csv(master_file)
    master_table.set_index("sample_name", inplace=True)

    if pathlib.Path(backup_folder).exists() is False:
        pathlib.Path(backup_folder).mkdir(parents=True, exist_ok=True)

    data_path = pathlib.Path(source_files)
    if table_path is None:
        print("No table path provided, exiting.")
        return
    tables_path = pathlib.Path(table_path)

    assert tablename in [
        "effects",
        "variants",
        "mutations",
        "predictions",
        "species",
    ], "can only specify one from this list"

    if tablename == "species":
        timestamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
        backup_file = (
            pathlib.Path(backup_folder)
            / f"{pathlib.Path(master_csv).stem}_{timestamp}.csv"
        )
        master_table.to_csv(backup_file, index=False)

        master_table = build_species_table(
            data_path, tables_path, master_table, max_samples
        )

        master_table.to_csv(master_csv)

    if tablename in ["effects", "mutations", "predictions", "variants"]:

        timestamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")

        backup_file = (
            pathlib.Path(backup_folder)
            / f"{pathlib.Path(master_csv).stem}_{timestamp}.csv"
        )
        master_table.to_csv(backup_file, index=False)

        species_table = pandas.read_parquet(tables_path / "SPECIES.parquet")

        backup_file = pathlib.Path(backup_folder) / (
            "SPECIES_" + timestamp + ".parquet"
        )
        species_table.to_parquet(backup_file)

        species_table = build_genetics_table(
            tablename,
            data_path,
            tables_path,
            master_table,
            species_table,
            max_samples,
            chunks,
            False,
        )

        species_table.to_parquet(tables_path / "SPECIES.parquet")


def combine_mapping_files(
    output_file: str | None = None,
    input_folder: str = "./",
):
    if output_file is None:
        print("No output file provided, exiting.")
        return
    output_file = pathlib.Path(output_file)
    input_folder = pathlib.Path(input_folder)

    mapping_files = list(input_folder.glob("*.mapping.csv"))
    if len(mapping_files) == 0:
        print("No mapping files found, exiting.")
        return

    combined_df = pandas.DataFrame()
    for mapping_file in mapping_files:
        df = pandas.read_csv(mapping_file, sep=",")
        combined_df = pandas.concat([combined_df, df], ignore_index=True)

    combined_df.to_csv(output_file, sep=",", index=False)
    print(
        f"Combined mapping files written to {output_file} with {len(combined_df)} rows."
    )


def append_batch(
    master_csv: str | None = None,
    batch_csv: str | None = None,
    backup_folder: str = "backups/",
):
    if master_csv is None:
        print("No master CSV provided, exiting.")
        return
    if batch_csv is None:
        print("No batch CSV provided, exiting.")
        return
    if pathlib.Path(backup_folder).exists() is False:
        pathlib.Path(backup_folder).mkdir(parents=True, exist_ok=True)
    master_table = pandas.read_csv(master_csv)
    batch_table = pandas.read_csv(batch_csv)

    expected_columns = [
        "sample_name",
        "batch_name",
        "pipeline_version",
        "remote_sample_name",
        "remote_batch_name",
        "remote_batch_id",
        "status",
        "client_version",
    ]
    assert all(
        col in batch_table.columns for col in expected_columns
    ), "Batch table is missing expected columns"
    assert (
        batch_table.sample_name.isin(master_table.sample_name).sum() == 0
    ), "Some samples in the batch are already in the master table"

    timestamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    backup_file = (
        pathlib.Path(backup_folder) / f"{pathlib.Path(master_csv).stem}_{timestamp}.csv"
    )
    master_table.to_csv(backup_file, index=False)

    master_table = pandas.concat([master_table, batch_table], ignore_index=True)
    master_table.to_csv(master_csv, index=False)


def add_status(
    input_csv: str | None = None,
    status_file: str | None = None,
    output_csv: str | None = None,
):
    if output_csv is None:
        print("No output CSV provided, exiting.")
        return

    if pathlib.Path(output_csv).exists():
        print(f"Output CSV {output_csv} already exists, exiting.")
        return

    if input_csv is None:
        print("No input CSV provided, exiting.")
        return
    master_file = pathlib.Path(input_csv)
    master_table = pandas.read_csv(master_file)
    master_table.set_index("sample_name", inplace=True)

    if status_file is None:
        print("No status file provided, exiting.")
        return
    status_file = pathlib.Path(status_file)
    rows = {"sample_name": [], "status": []}
    with open(status_file, "r") as f:
        for line in tqdm(f.readlines()):
            if "client version" in line:
                client_version = line.strip().split(" ")[-1]
            elif "Pipeline version" in line:
                continue
            else:
                sample, status = line.strip().split()
                if status not in ["Complete", "Failed"]:
                    print(f"Unexpected status: {status} for sample {sample}")
                rows["sample_name"].append(sample)
                rows["status"].append(status)
    status_df = pandas.DataFrame(rows, columns=["sample_name", "status"])
    status_df["client_version"] = client_version
    status_df.set_index("sample_name", inplace=True)

    assert status_df.index.is_unique, "Status dataframe index is not unique"
    assert status_df.index.isin(master_table.index).sum() == len(
        status_df
    ), "Some samples are missing!"

    master_table = master_table.join(status_df, how="left")
    master_table.to_csv(output_csv, index=True)


def report_status(
    input_csv: str | None = None,
):
    if input_csv is None:
        print("No input CSV provided, exiting.")
        return
    status_file = pathlib.Path(input_csv)
    samples = []
    statuses = []
    with open(status_file, "r") as f:
        for line in f.readlines():
            if "version" in line:
                continue
            else:
                samples.append(line.strip().split()[0])
                statuses.append(line.strip().split()[1])
    status_table = pandas.DataFrame({"sample_name": samples, "status": statuses})

    status_counts = status_table["status"].value_counts()
    print("Status counts:")
    print(status_counts)


def retain_failed(
    input_fastqs: str | None = None,
    input_csv: str | None = None,
    output_fastqs: str | None = None,
):
    if input_csv is None:
        print("No input CSV provided, exiting.")
        return
    df = pandas.read_csv(input_csv)
    df = df[df.status != "Complete"]
    if len(df) == 0:
        print("No failed samples found, exiting.")
        return
    if input_fastqs is None:
        print("No input FASTQ folder provided, exiting.")
        return
    if output_fastqs is None:
        print("No output FASTQ folder provided, exiting.")
        return
    for idx, row in df.iterrows():
        sample_name = row["sample_name"]
        fastq1 = pathlib.Path(input_fastqs) / f"{sample_name}_1.fastq.gz"
        fastq2 = pathlib.Path(input_fastqs) / f"{sample_name}_2.fastq.gz"
        if fastq1.exists() and fastq2.exists():
            shutil.copy2(fastq1, pathlib.Path(output_fastqs) / fastq1.name)
            shutil.copy2(fastq2, pathlib.Path(output_fastqs) / fastq2.name)
            print(f"Copied {fastq1} and {fastq2} to {output_fastqs}")
        else:
            print(f"FASTQ files for sample {sample_name} not found in {input_fastqs}")


def write_download_script(
    input_csv: str | None = None,
    output_script: str | None = None,
    batch_name: str | None = None,
):
    if input_csv is None:
        print("No input CSV provided, exiting.")
        return
    ena_runs_file = pathlib.Path(input_csv)
    ena_runs = pandas.read_csv(ena_runs_file)
    ena_runs.set_index("RUN_ACCESSION", inplace=True)

    if output_script is None:
        print("No output script provided, exiting.")
        return
    output_script = pathlib.Path(output_script)

    if batch_name is None:
        print("No batch name provided, exiting.")
        return
    n_samples = 0
    with open(output_script, "w") as f:
        for urls in ena_runs[ena_runs.batch_name == batch_name]["FASTQ_URLS"]:
            for path in re.findall(r"'([^']+)'", urls):
                if path.endswith("2.fastq.gz") or path.endswith("1.fastq.gz"):
                    command = f'aws s3 cp "'
                    command += path + '" . --profile "oci/phil"'
                    f.write(command + "\n")
                    n_samples += 1
    print(f"Download script written to {output_script} with {n_samples} FASTQ files.")


def main():
    import defopt

    defopt.run(
        [
            write_download_script,
            append_batch,
            combine_mapping_files,
            add_status,
            report_status,
            build_tables,
            correct_tables,
            retain_failed,
        ],
        no_negated_flags=True,
        cli_options="has_default",
        short={},
    )


if __name__ == "__main__":
    main()
