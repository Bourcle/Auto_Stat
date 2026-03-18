import pandas as pd
import polars as pl
from adaptors.general_adaptor import (
    ADAPTOR_COL_NAME,
    read_fasta,
    get_digestion_parameters,
    count_peptide_occurrences,
    sample_name_mapper,
)

DIANN_COLS = ADAPTOR_COL_NAME["diann"]


def get_filter_info(psm_file: str, peptide_uniqueness: dict[str, int]) -> dict:
    res = dict()

    psm_df = pl.scan_csv(psm_file, separator="\t")

    unique_df = pl.DataFrame(
        {
            DIANN_COLS["peptide_sequence"]: list(peptide_uniqueness.keys()),
            "peptide_occurence_count": list(peptide_uniqueness.values()),
        }
    ).lazy()

    df = (
        psm_df.with_columns(
            [
                pl.col(DIANN_COLS["protein_id"]).str.split(";").list.first().alias("protein_id"),
                (1 - pl.col(DIANN_COLS["protein_q"])).alias("protein_probability"),
            ]
        )
        .join(unique_df, on=DIANN_COLS["peptide_sequence"], how="left")
        .with_columns(
            [
                pl.col("peptide_occurence_count").fill_null(1),
                (pl.col("peptide_occurence_count") == 1).alias("is_unique_peptide"),
                pl.lit(1).alias("spectral_count_unit"),
            ]
        )
        .group_by("protein_id")
        .agg(
            [
                pl.col(DIANN_COLS["peptide_sequence"]).n_unique().alias("combined_total_peptides"),
                pl.col("spectral_count_unit").sum().alias("combined_total_spectral_count"),
                pl.when(pl.col("is_unique_peptide"))
                .then(pl.col("spectral_count_unit"))
                .otherwise(0)
                .sum()
                .alias("combined_unique_spectral_count"),
                pl.col("protein_probability").mean().alias("protein_probability"),
            ]
        )
        .collect()
    )

    cols = [
        "protein_probability",
        "combined_total_peptides",
        "combined_total_spectral_count",
        "combined_unique_spectral_count",
    ]

    rows = df.to_dicts()

    for column in cols:
        res[column] = {row["protein_id"]: row[column] for row in rows}

    return res


def diann_process(quantification_df: pd.DataFrame, args: dict):
    res = pd.DataFrame()

    fasta_parsed = read_fasta(args.fasta)
    digestion_param = get_digestion_parameters(args)
    peptide_uniqueness = count_peptide_occurrences(fasta_parsed, digestion_param)
    protein_filter_info = get_filter_info(f"{args.input_path}/report.tsv", peptide_uniqueness)

    res["protein_id"] = quantification_df["Protein.Group"].str.split(";").str[0]
    res["protein_name"] = quantification_df["Protein.Names"].str.split(";").str[0]
    res["gene"] = quantification_df["Genes"].str.split(";").str[0]
    res["protein_description"] = quantification_df["First.Protein.Description"]
    res["protein_probability"] = res["protein_id"].map(protein_filter_info["protein_probability"])
    res["combined_total_peptides"] = res["protein_id"].map(protein_filter_info["combined_total_peptides"])
    res["combined_total_spectral_count"] = res["protein_id"].map(protein_filter_info["combined_total_spectral_count"])
    res["combined_unique_spectral_count"] = res["protein_id"].map(protein_filter_info["combined_unique_spectral_count"])

    sample_name_map = sample_name_mapper(quantification_df.columns, args.method)
    for column, sample in sample_name_map.items():
        res[sample] = quantification_df[column]

    return res
