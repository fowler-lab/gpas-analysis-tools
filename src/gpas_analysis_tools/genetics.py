from fileinput import filename
import glob
import json

import numpy
import pandas

from pandarallel import pandarallel
import pyarrow.parquet as pq
import pyarrow as pa

from tqdm import tqdm

tqdm.pandas()

pandarallel.initialize(
    progress_bar=False, verbose=1
)  # nb_workers not set so defaults to all cores available


def parse_variants(row):
    variant = row.variant
    is_null = False
    is_minor = False
    minor_variant = None
    minor_reads = 0
    coverage = 0

    a = json.loads(row["vcf_evidence"])

    # From Jeremy:
    #  "Just heard back from Martin, because of minos mapping
    #   against a graph rather than genome, COV_TOTAL is reads
    #   mapping to the site (so reads can map to multiple sites
    #   in an allele), whereas COV is unique reads mapping to
    #   the allele, which is why COV_TOTAL can be bigger. So
    #   I think sum(COV) is what we should be using here"

    # if "COV_TOTAL" in a.keys():
    #     coverage = a["COV_TOTAL"]
    if "COV" in a.keys():
        if isinstance(a["COV"], list):
            coverage = sum(a["COV"])
        elif isinstance(a["COV"], int):
            coverage = a["COV"]
        else:
            coverage = -1

    # FRS can be the wrong way round so ignore
    # if "FRS" in a.keys():
    #     frs = a["FRS"]
    #     if frs == ".":
    #         frs = None

    if variant[-1] == "x":
        is_null = True
    elif ":" in variant:
        is_minor = True
        cols = variant.split(":")
        minor_variant = cols[0]
        minor_reads = int(cols[1])
        if "ins" in variant or "del" in variant:
            variant = minor_variant.split("_")[0] + "_minorindel"
        else:
            variant = minor_variant[:-1] + "z"

    # if "." in row.uniqueid:
    #     uid = row.uniqueid.split(".")[0]
    # else:
    #     uid = row.uniqueid

    return pandas.Series(
        [variant, is_null, is_minor, minor_variant, minor_reads, coverage]
    )


def parse_mutations(row):
    mutation = row.mutation
    is_null = False
    is_minor = False
    minor_mutation = None
    minor_reads = None

    if ":" in mutation:
        is_minor = True
        cols = mutation.split(":")
        minor_mutation = cols[0]
        minor_reads = int(cols[1])
        if "ins" in mutation or "del" in mutation:
            mutation = mutation.split("_")[0] + "_minorindel"
        else:
            if minor_mutation[0] in ["a", "t", "c", "g"]:
                mutation = minor_mutation[:-1] + "z"
            else:
                mutation = minor_mutation[:-1] + "Z"
    elif mutation[-1] in ["X", "x"]:
        is_null = True

    return pandas.Series(
        [mutation, is_null, is_minor, minor_mutation, minor_reads]
    )


def build_genetics_table(
    filename,
    data_path,
    tables_path,
    master_table,
    species_table,
    max_samples,
    chunks,
    nprocs,
    uppercase=True,
):
    tables = []
    n_samples = 0

    

    n_files = sum(1 for i in (data_path).rglob("*" + filename + "*.parquet"))

    for filepath in tqdm((data_path).rglob("*" + filename + "*.parquet"), total=n_files):
        n_samples += 1
        if max_samples is not None and n_samples > max_samples:
            break

        uid = filepath.stem.split("_")[0]
        if filename in uid:
            uid = uid.split("." + filename)[0]
        if "." in uid:
            uid = uid.split(".")[0]

        # let's check the uid is at least in the master_table!
        assert uid in master_table.index, f"UID {uid} not found in master table"

        reference_species = filepath.stem.split(".")[1].split("_"+filename)[0]
        
        filepath_df = pandas.read_parquet(filepath)
        filepath_df['reference_species'] = reference_species

        species_table.at[(uid, reference_species), "has_" + filename] = True

        tables.append(filepath_df)

    tables_df = pandas.concat(tables)

    if filename == "effects":
        tables_df = tables_df.rename(columns={'uniqueid': 'run_accession'})
        for col in [
            "run_accession",
            "reference_species",
            "gene",
            "drug",
            "prediction",
            "catalogue_name",
            "catalogue_version",
            "prediction_values",
            "mutation",
        ]:
            print(col)
            tables_df[col] = tables_df[col].astype("category")
        tables_df.set_index(
            [   "run_accession",
                "reference_species",
                "catalogue_name",
                "catalogue_version",
                "prediction_values",
                "drug",
                "gene",
                "mutation",
            ],
            inplace=True,
        )

    elif filename == "predictions":
        tables_df = tables_df.rename(columns={'uniqueid': 'run_accession'})
        for col in [
            "run_accession",
            "reference_species",
            "drug",
            "prediction",
            "catalogue_name",
            "catalogue_version",
            "catalogue_values",
        ]:
            tables_df[col] = tables_df[col].astype("category")
        # tables_df = tables_df.rename(columns=str.upper)
        tables_df.set_index(
            [
                "run_accession",
                "reference_species",
                "catalogue_name",
                "catalogue_version",
                "catalogue_values",
                "drug",
            ],
            inplace=True,
        )

    elif filename == "variants":

        tables = []
        counter = 0

        for df_i in tqdm(numpy.array_split(tables_df, chunks)):

            df_i[
                [
                    "var",
                    "is_null",
                    "is_minor",
                    "minor_variant",
                    "minor_reads",
                    "coverage",
                ]
            ] = df_i.parallel_apply(parse_variants, axis=1)
            df_i.drop(columns=["variant","vcf_evidence"], inplace=True)
            df_i.rename(columns={"uniqueid": "run_accession", "var": "variant"}, inplace=True)

            # for col in [
            #     "gene",
            #     "reference_species",
            # ]:
            #     df_i[col] = df_i[col].astype("category")

            # df_i.set_index(
            #     ["run_accession", "reference_species", "gene", "variant"], inplace=True
            # )

            # df_i.to_parquet(
            #     str(tables_path / (filename.upper() + "_" + str(counter))) + ".parquet"
            # )

            tables.append(df_i)
            counter += 1

        tables_df = pandas.concat(tables)
        for col in [
            "run_accession",
            "variant",
            "reference_species",
            "gene",
            "indel_nucleotides",
            "minor_variant",
        ]:
            tables_df[col] = tables_df[col].astype("category")
        for col in [
            "gene_position",
            "minor_reads",
        ]:
            tables_df[col] = tables_df[col].astype("Int16")
        for col in [
            "nucleotide_index",
            "indel_length",
            "vcf_idx",
        ]:
            tables_df[col] = tables_df[col].astype("Int32")
        for col in [
            "coverage",
        ]:
            tables_df[col] = tables_df[col].astype("UInt16")
        for col in [
            "codon_idx",
        ]:
            tables_df[col] = tables_df[col].astype("Int8")

        tables_df.sort_values(
            by=["reference_species", "gene", "variant", "run_accession"],
            inplace=True,
        )

        tables_df.set_index(
            ["reference_species", "gene", "variant", "run_accession"], inplace=True
        )       

        tables_df.to_parquet(str(tables_path / "VARIANTS.parquet"), compression='zstd', compression_level=9, row_group_size=len(tables_df), write_statistics=True)

        # files = glob.glob(str(tables_path) + "/VARIANTS_*.parquet")
        # schema = pq.ParquetFile(files[0]).schema_arrow

        # with pq.ParquetWriter(
        #     str(tables_path) + "/VARIANTS.parquet", 
        #     schema=schema,
        #     compression='zstd',
        #     compression_level=3,
        #     use_dictionary=["run_accession", "reference_species", "gene"],
        #     write_statistics=True,
        # ) as writer:
        #     for file in tqdm(files):
        #         for batch in pq.ParquetFile(file).iter_batches(batch_size=250_000):
        #             writer.write_batch(batch, row_group_size=250_000)
        #         # writer.write_table(pq.read_table(file, schema=schema))

    elif filename == "mutations":
        tables = []
        for df_i in tqdm(numpy.array_split(tables_df, chunks)):
            df_i[
                [
                    "mut",
                    "is_null",
                    "is_minor",
                    "minor_mutation",
                    "minor_reads",
                ]
            ] = df_i.parallel_apply(parse_mutations, axis=1)
            df_i.drop(columns=["mutation"], inplace=True)
            df_i.rename(columns={"mut": "mutation", "uniqueid": "run_accession"}, inplace=True)
            tables.append(df_i)

        tables_df = pandas.concat(tables)
        
        for col in [
            "run_accession",
            "mutation",
            "reference_species",
            "gene",
            "ref",
            "alt",
            "indel_nucleotides",
            "amino_acid_sequence",
            "minor_mutation",
        ]:
            tables_df[col] = tables_df[col].astype("category")

        # make consistent with VARIANTS
        tables_df.minor_reads=tables_df.minor_reads.fillna(0)
        tables_df.indel_length=tables_df.indel_length.fillna(0)

        for col in [
                    "nucleotide_number",
                    "gene_position",
                    "amino_acid_number",
                    "minor_reads",
                ]:
            tables_df[col] = tables_df[col].astype("Int16")
        for col in [
                    "nucleotide_index",
                    "indel_length",
                ]:
            tables_df[col] = tables_df[col].astype("Int32")
        tables_df['number_nucleotide_changes'] = tables_df['number_nucleotide_changes'].astype("Int8")
        for col in [
                    "ref",
                    "alt",
                    "indel_nucleotides",
                    "amino_acid_sequence",
                ]:
            tables_df[col] = tables_df[col].cat.remove_categories(['None'])

        tables_df.sort_values(
            by=["reference_species", "gene", "mutation", "run_accession"],
            inplace=True,
        )

        tables_df.set_index(
            ["reference_species", "gene", "mutation", "run_accession"], inplace=True
        )

        # table = pa.Table.from_pandas(tables_df, preserve_index=True)

        tables_df.to_parquet(str(tables_path / "MUTATIONS.parquet"), compression='zstd', compression_level=9, row_group_size=len(tables_df), write_statistics=True)
                             

        # with pq.ParquetWriter(
        #     str(tables_path) + "/MUTATIONS.parquet",
        #     schema=table.schema,
        #     compression='zstd',
        #     compression_level=3,
        #     use_dictionary=["run_accession", "reference_species", "gene", "mutation", "ref", "alt"],
        #     write_statistics=True,
        # ) as writer:
        #     for batch in pq.ParquetFile(str(tables_path / filename.upper()) + ".parquet").iter_batches(batch_size=250_000):
        #         writer.write_batch(batch, row_group_size=250_000)
                


    if filename not in ["variants", "mutations"]:
        tables_df.to_parquet(str(tables_path / filename.upper()) + ".parquet", compression='zstd', compression_level=9, row_group_size=len(tables_df), write_statistics=True)
      
    with pandas.option_context("future.no_silent_downcasting", True):
        species_table = species_table.fillna(
            value={"has_" + filename: False}
        ).infer_objects(copy=False)

    return species_table
