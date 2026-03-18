import pandas as pd
from adaptors.general_adaptor import ADAPTOR_COL_NAME, sample_name_mapper


def split_fasta_info(quantification_df: pd.DataFrame, fasta_col: str) -> dict:
    res = {"protein_name": dict(), "gene": dict(), "protein_description": dict()}
    # >sp|O95881|TXD12_HUMAN Thioredoxin domain-containing protein 12 OS=Homo sapiens OX=9606 GN=TXNDC12 PE=1 SV=1

    for _, row in quantification_df.iterrows():
        splited_fasta_info = row[fasta_col].split("|")
        protein_id = splited_fasta_info[1]
        protein_name = splited_fasta_info[2].split(" ")[0]
        res["protein_name"][protein_id] = protein_name
        if "OS=" in splited_fasta_info[2]:
            p_description = " ".join(splited_fasta_info[2].split("OS=")[0].split(" ")[1:])
        else:
            p_description = "Unkown"
        res["protein_description"][protein_id] = p_description
        if "GN=" in splited_fasta_info[2]:
            gene_name = splited_fasta_info[2].split("GN=")[-1].split(" ")[0]
        else:
            gene_name = "Unkown"
        res["gene"][protein_id] = gene_name

    return res


def pd_process(quantification_df: pd.DataFrame, args: dict):
    res = pd.DataFrame()

    pd_cols = ADAPTOR_COL_NAME["pd"]

    res["protein_id"] = quantification_df[pd_cols["protein_id"]]
    fasta_info = split_fasta_info(quantification_df, pd_cols["protein_gene_name_description"])
    res["protein_name"] = quantification_df[pd_cols["protein_id"]].map(fasta_info["protein_name"])
    res["gene"] = quantification_df[pd_cols["protein_id"]].map(fasta_info["gene"])
    res["protein_description"] = quantification_df[pd_cols["protein_id"]].map(fasta_info["protein_description"])
    res["protein_probability"] = quantification_df[pd_cols["protein_probability"]]
    res["combined_total_peptides"] = quantification_df[pd_cols["combined_total_peptides"]]
    res["combined_total_spectral_count"] = quantification_df[pd_cols["combined_total_spectral_count"]]
    res["combined_unique_spectral_count"] = quantification_df[pd_cols["combined_unique_spectral_count"]]

    sample_name_map = sample_name_mapper(quantification_df.columns, args.method)
    for column, sample in sample_name_map.items():
        res[sample] = quantification_df[column]

    return res
