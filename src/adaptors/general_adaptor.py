import pandas as pd

ADAPTOR_COL_NAME = {
    "diann": {
        "protein_id": "Protein.Group",
        "protein_name": "Protein.Names",
        "gene": "Genes",
        "protein_description": "First.Protein.Description",
        "peptide_sequence": "Stripped.Sequence",
        "precursor_quantity": "Precursor.Quantity",
        "protein_q": "Protein.Q.Value",
    },
    "pd": {
        "protein_id": "Accession",
        "protein_gene_name_description": "FASTA Title Lines",
        "protein_probability": "Exp. q-value: Combined",
        "combined_unique_spectral_count": "# Unique Peptides",
        "combined_total_peptides": "# Peptides",
        "combined_total_spectral_count": "# PSMs",
    },
    "sage": {"filename": "filename", "scan_number": "scannr", "peptide": "peptide"},
}


def import_dataframe(args: dict):
    res = pd.DataFrame()

    path_to_data = f"{args.input_path}/{args.file_name}"
    # Read Excel Data from main_dir
    if path_to_data.endswith((".xlsx", ".xls", ".xlsm", ".xlsb")):
        res = pd.read_excel(path_to_data, sheet_name=0)
    elif path_to_data.endswith(".csv"):
        res = pd.read_csv(path_to_data)
    elif path_to_data.endswith(".tsv"):
        res = pd.read_csv(path_to_data, sep="\t")

    return res


def read_fasta(swissprot_path: str) -> dict:
    """Read fasta file to make a dictionary that has protein id for keys and peptide sequence for values

    Args:
        swissprot_path (str): Path where the fasta file is stored in

    Returns:
        dict: A dictionary with protein id for keys and peptide sequence for values.
    """

    res = dict()

    with open(swissprot_path, "r") as fasta_fh:
        header = ""
        seq = list()
        for line in fasta_fh:
            if line.startswith(">"):
                if header:
                    res[header] = "".join(seq)
                header = line.split("|")[1]
                seq = list()
                continue
            else:
                seq.append(line.strip())

        if header:
            res[header] = "".join(seq)

    return res


def get_digestion_parameters(searched_param: dict) -> dict:
    """Get the parameters for the tryptic digestion.

    Args:
        searched_param (dict): A searched parameter from user selected.

    Returns:
        dict: A dictionary that contains the information of target ammio acids, max missed cleavages, min length of peptide, max length of peptide,
        and bool to judge ignore to digest N terminal of P that comes after the target ammino acid which is the target of the enzyme.
    """

    res = {"target_amminoes": set(), "max_missed_cleavages": 0, "min_length": 0, "max_length": 0, "ignore_p": True}

    # convert enzyme name
    enzyme_name = searched_param["enzymeName"].upper()

    if enzyme_name == "TRYPSIN_P":
        enzyme_name = "TRYPSIN_STRICT"

    elif enzyme_name == "CHYMOTRYPSIN":
        enzyme_name = "TRYPSIN_CHYMO"

    # get digestion parameters
    res["max_missed_cleavages"] = int(searched_param["allowedMissedCleavages"])
    peptide_length_range = searched_param["peptideLengthRange"].strip().split("~")
    res["min_length"] = int(peptide_length_range[0])
    res["max_length"] = int(peptide_length_range[-1])

    if enzyme_name == "TRYPSIN_STRICT":
        res["target_amminoes"] = {"K", "R"}
        res["ignore_p"] = False

    elif enzyme_name == "TRYPSIN":
        res["target_amminoes"] = {"K", "R"}

    elif enzyme_name == "TRYPSIN_CHYMO":
        res["target_amminoes"] = {"F", "W", "Y", "L"}

    elif enzyme_name == "TRYPSIN_CHYMO_TRYPSIN":
        res["target_amminoes"] = {"K", "R", "F", "W", "Y", "L"}

    elif enzyme_name == "TRYPSIN_GLUC":
        res["target_amminoes"] = {"K", "R", "E"}

    elif enzyme_name == "GLUC":
        res["target_amminoes"] = {"E"}

    elif enzyme_name == "LYS-C":
        res["target_amminoes"] = {"K"}

    else:
        print("Names of enzyme is wrong. Please check the enzyme again.")

    return res


def tryptic_digestion(sequence: str, n_linked_glyco: list, digestion_param: dict) -> dict:
    """It will produce a dictionary with peptide sequences for keys and missed cleavage for values

    Args:
        sequence (str): Peptide sequence
        n_linked_glyco (list): List of N linked glyco protein
        digestion_param (dict): Dictionaries with digestion parameters made from get_digestion_parameters function.

    Returns:
        dict: A dictionary with peptide sequeces for keys and the number of missed cleavages for values.
    """

    res = dict()

    target_amminoes = digestion_param["target_amminoes"]
    max_missed_cleavages = digestion_param["max_missed_cleavages"]
    ignore_p = digestion_param["ignore_p"]
    min_length = digestion_param["min_length"]
    max_length = digestion_param["max_length"]

    cleavage_sites = [-1]

    # get cleavage site
    for index, amino_acid in enumerate(sequence):
        if amino_acid in target_amminoes:
            if ignore_p:
                if index + 1 < len(sequence) and sequence[index + 1] == "P":
                    continue
            cleavage_sites.append(index)

    cleavage_sites.append(index)  # add end

    # digest protein in peptide level by trypsin take missed cleaves in count.
    for start_index, start_site in enumerate(cleavage_sites):
        for end_index, end_site in enumerate(cleavage_sites):
            if start_index >= end_index:
                continue
            if end_index - start_index > max_missed_cleavages + 1:
                continue

            for blacklist_pos in n_linked_glyco:
                if start_site < blacklist_pos <= end_site:
                    break
            if min_length <= end_site - start_site <= max_length:
                tryptic_peptide = sequence[start_site + 1 : end_site + 1]
                res[tryptic_peptide] = (start_site + 2, end_site + 1)
                # Need to consider the sequence from the first site

            if start_index == 0:
                if min_length <= end_site - start_site <= max_length:
                    tryptic_peptide = sequence[start_site + 1 : end_site + 1]
                    res[tryptic_peptide] = (start_site + 2, end_site + 1)

                # make tryptic sequence with out "M"
                if sequence.startswith("M") and min_length <= end_site - start_site - 1 <= max_length:
                    tryptic_peptide = sequence[start_site + 2 : end_site + 1]
                    res[tryptic_peptide] = (start_site + 3, end_site + 1)

    return res


def count_peptide_occurrences(swissprot_proteins: dict, digestion_param: dict, meta_info={}) -> dict:
    """Make a dictionary to know the uniqueness of each peptide sequences

    Args:
        swissprot_proteins (dict): A dictionary which can get from fasta file. It is consisited of {protein_id: sequence}
        digestion_param (dict): A parameter that changed when user select digestion enzyme.
        meta_info (dict): Meta data that has the information of N-linked of each protein id

    Returns:
        dict: A dictionary with digested peptide sequences for keys and the count of peptide sequences in fasta file for values
    """

    res = dict()

    for protein_id, sequence in swissprot_proteins.items():
        n_linked_glyco = list()
        if protein_id in meta_info:
            signal_pos = meta_info[protein_id]["signal"]
            if signal_pos:
                sequence = sequence[signal_pos[1] + 1 :]

            n_linked_glyco = meta_info[protein_id]["N-linked"]

        tryptic_peptides = tryptic_digestion(sequence, n_linked_glyco, digestion_param)

        for peptide in tryptic_peptides:
            if peptide not in res:
                res[peptide] = 0
            res[peptide] += 1

    return res


def sample_name_mapper(columns: list, method: str) -> dict:
    res = dict()

    for column in list(columns):
        if method == "pd":
            if column.startswith("Abundance: "):
                splited_col: str = column.split("Abundance: ")[-1]
                group_name = splited_col.split(",")[1].strip().replace("_", "-")
                sample_name = splited_col.split(",")[0].strip().replace("_", "-")
                manifest = f"{group_name}_{sample_name}"
                res[column] = manifest
        elif method == "diann" or method == "sage":
            if column.endswith(".mzML"):
                # file name must be _{group}_{sample}.mzML
                splited_col: list = column.split(".mzML")[0].split("_")[-2:]
                manifest = "_".join(splited_col)
                res[column] = manifest

    return res
