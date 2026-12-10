import json
import pandas
import re

from pathlib import Path

from tqdm import tqdm

tqdm.pandas()


def tidy_uid(row):
    if "main" in row.RUN_ACCESSION:
        return row.RUN_ACCESSION.split(".main")[0]
    else:
        return row.RUN_ACCESSION


def tidy_species(row):
    if "tuberculosis" in row.MAPPED_SPECIES:
        species = "Mycobacterium tuberculosis"
        subspecies = row.MAPPED_SPECIES.split(" (")[0].replace("M. ", "Mycobacterium ")
        lineage = row.LINEAGE
        sublineage = row.SUBLINEAGE
    elif isinstance(row.LINEAGE, str) and "subsp." in row.LINEAGE:
        species = row.MAPPED_SPECIES  # + ' complex'
        subspecies = row.LINEAGE
        lineage = None
        sublineage = None
    else:
        species = row.MAPPED_SPECIES
        subspecies = None
        lineage = row.LINEAGE
        sublineage = row.SUBLINEAGE
    return pandas.Series(
        {
            "SPECIES": species,
            "SUBSPECIES": subspecies,
            "LINEAGE": lineage,
            "SUBLINEAGE": sublineage,
        }
    )






def build_species_table(
    data_path,
    tables_path,
    master_table,
    max_samples,
):

    n_samples = 0
    species_rows = []

    # discover all the main_report.json files and loop through them
    for i in tqdm((data_path).rglob("*main_report*.json")):

        # build the unique identifier
        uid = i.stem.split("_")[0]
        if "main" in uid:
            uid = uid.split(".main")[0]

        # let's check the uid is at least in the master_table!
        assert uid in master_table.index, f"UID {uid} not found in master table"

        # record that it has a main_report.json file
        master_table.at[uid, "has_main_report"] = True

        f = open(i)
        data = json.load(f)
        n_samples += 1
        if max_samples is not None and n_samples > max_samples:
            print("stopping")
            break

        master_table.at[uid, "human_reads"] = data["Organism Identification"][
            "Human Reads"
        ]
        master_table.at[uid, "mycobacterial_reads"] = data["Organism Identification"][
            "Mycobacterium Reads"
        ]
        master_table.at[uid, "other_bacterial_reads"] = data["Organism Identification"][
            "Non-Mycobacterium Bacteria Reads"
        ]
        master_table.at[uid, "unclassified_reads"] = data["Organism Identification"][
            "Unclassified Reads"
        ]

        pipeline_build = data["Metadata"]["Pipeline build"].replace("\n", "")
        master_table.at[uid, "gpas_pipeline_build"] = pipeline_build

        number_species=0
        if data["Mycobacterium Results"] is None:
            print(f"No Mycobacterium Results found for {uid}")
            continue
        for i,j in zip(data["Mycobacterium Results"]["Summary"], data["Mycobacterium Results"]["Species"]):
            if j['Num Reads'] > 10000:
                row = [uid]
                row.append(i["Name"])
                row.append(j['Name'])
                row.append(j['Genome'])
                row.append(j['Num Reads'])
                row.append(j['Coverage'])
                row.append(j['Mean Depth'])
                row.append(j['Length'])
                number_species += 1
                species_rows.append(row)

        master_table.at[uid, "num_species"] = number_species

    SPECIES = pandas.DataFrame(
        species_rows, 
        columns=[ "run_accession",
                    "species_name",
                    "reference_species",
                    "reference_genome",
                    "num_reads",
                    "coverage",
                    "mean_depth",
                    "genome_length"] 
                )

    # make the reference_species column match the string used in the filenames
    SPECIES.reference_species = SPECIES.reference_species.str.replace("M.", "Mycobacterium_")   

    # pull out whatever is in brackets and put it in a new column called lineage
    SPECIES['lineage'] = SPECIES.species_name.str.findall(r"\((.*?)\)").transform("".join)

    for col in [
        "species_name",
        "reference_species",
        "reference_genome",
        "lineage",
    ]:
        SPECIES[col] = SPECIES[col].astype("category")
    for col in ["num_reads", "genome_length"]:
        SPECIES[col] = SPECIES[col].astype("Int64")
    for col in ["coverage", "mean_depth"]:
        SPECIES[col] = SPECIES[col].astype("float64")

    SPECIES.set_index(["run_accession", "reference_species"], inplace=True)
    SPECIES.to_csv(tables_path / "SPECIES.csv")
    SPECIES.to_parquet(tables_path / "SPECIES.parquet")

    with pandas.option_context("future.no_silent_downcasting", True):
        master_table = master_table.fillna(
            value={
                "num_species": 0,
                "has_main_report": False,
            }
        ).infer_objects(copy=False)

    return master_table
