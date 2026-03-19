import os
import pandas as pd
import json
import re
from adaptors.general_adaptor import ADAPTOR_COL_NAME

SAGE_COLS = ADAPTOR_COL_NAME["sage"]


def get_tmt_ms2_intensity(tmt_tsv: str, label_info: dict) -> dict:
    res = dict()

    columns = list()
    with open(tmt_tsv, "r") as tmt_fh:
        for line in tmt_fh:
            splited_line = line.rstrip("\n").split("\t")
            if not columns:
                columns = splited_line
                continue
            row = dict(zip(columns, splited_line))
            file_name = row[SAGE_COLS["filename"]]
            scan_number = row[SAGE_COLS["scan_number"]]
            tmt_intensity_key = f"{file_name}_{scan_number}"
            if tmt_intensity_key not in res:
                res[tmt_intensity_key] = dict()
            for tmt_num, sample_name in label_info.items():
                label_intensity = row[tmt_num]
                if label_intensity:
                    tmt_intensity = float(label_intensity)
                else:
                    tmt_intensity = 0.0
                res[tmt_intensity_key][sample_name] = tmt_intensity

    return res


def convert_tmt2lfq(psm_tsv: str, tmt_ms2_intensity: dict) -> None:
    columns = list()
    new_columns = list()
    new_psm_tsv = psm_tsv.replace(".tsv", "_editied.tsv")
    with open(psm_tsv, "r") as tmt_fh:
        for line in tmt_fh:
            splited_line = line.rstrip("\n").split("\t")
            if not columns:
                columns = splited_line
                continue
            row = dict(zip(columns, splited_line))
            peptide = row[SAGE_COLS["peptide"]].replace("-", "")
            row[SAGE_COLS["peptide"]] = re.sub(r"\[.*?\]", "", peptide)

            file_name = row[SAGE_COLS["filename"]]
            scan_number = row[SAGE_COLS["scan_number"]]

            tmt_intensity_key = f"{file_name}_{scan_number}"
            for sample_name, tmt_intensity in tmt_ms2_intensity[tmt_intensity_key].items():
                new_row = row.copy()
                new_row[SAGE_COLS["filename"]] = sample_name
                new_row["ms2_intensity"] = str(tmt_intensity)
                if not new_columns:
                    new_columns = "\t".join(list(new_row.keys())) + "\n"
                    with open(f"{new_psm_tsv}", "w") as new_psm_fh:
                        new_psm_fh.write(new_columns)
                new_line = "\t".join(list(new_row.values())) + "\n"
                with open(f"{new_psm_tsv}", "a") as new_psm_fh:
                    new_psm_fh.write(new_line)


def sage_process(quantification_df: pd.DataFrame, args: dict):
    res = pd.DataFrame()

    input_path = args.input_path
    psm_tsv = f"{args.input_path}/results.sage.tsv"

    if os.path.exists(f"{input_path}/tmt.tsv"):
        try:
            with open(f"{input_path}/lable_info.json", "r") as json_fh:
                label_info = json.load(json_fh)
        except FileNotFoundError as e:
            print(f"We need a label_info.json to process tmt: {e}")
        tmt_ms2_intensity = get_tmt_ms2_intensity(f"{input_path}/tmt.tsv", label_info)
        convert_tmt2lfq(psm_tsv, tmt_ms2_intensity)
        psm_tsv = f"{args.input_path}/results.sage_editied.tsv"

    return res
