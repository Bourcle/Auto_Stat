import pandas as pd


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
