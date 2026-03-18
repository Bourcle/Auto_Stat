import argparse
import os


def parse_statistic_args() -> dict:
    res = {}
    parser = argparse.ArgumentParser(description="It is a Class to do statistical process semi-automatically")
    parser.add_argument(
        "--input_path",
        "-i",
        help="The directory where excel file exists",
        required=True,
        default=os.__file__,
    )
    parser.add_argument(
        "--file_name",
        "-f",
        help="the name of excel file. Must add .xlsx, .xls, or .xlm on the end",
        required=True,
    )
    parser.add_argument("--method", "-m", help="Search Method", default="pd")
    parser.add_argument(
        "--protein_probability",
        "-pp",
        help="The value of Exp. q-value Combined cut-off. Data will be filtered when its value over this cut-off. Default: 0.01",
        default=0.01,
    )
    parser.add_argument(
        "--unique_peptides",
        "-up",
        help="The value of unique peptides cut-off. Data will be filtered when its value under this cut-off. Default: 1",
        default=1,
    )
    parser.add_argument(
        "--combined_total_peptides",
        "-ctp",
        help="The value of combined total peptides cut-off. Column name [Peptides]. Data will be filtered when its value under this cut-off. Default: 2",
        default=2,
    )
    parser.add_argument(
        "--combined_unique_spectral_count",
        "-cusc",
        help="The value of combined unique spectral count cut-off. Column name [PSMs]. Data will be filtered when its value under this cut-off. Default: 2",
        default=2,
    )
    parser.add_argument(
        "--imputation_threshold",
        "-imp",
        help="The value for imputation threshold. It will convert rows with number of values under the threshold to np.nan, otherwise it will convert nan values to the median of the row. Default: 0.6",
        default=0.6,
    )
    parser.add_argument(
        "--cv_threshold",
        "-cv",
        help="The value for cv filter threshold. It will filter out rows with cv value over the threshold. Default: 0.3",
        default=0.3,
    )
    parser.add_argument(
        "--log_positive_constant",
        "-lpc",
        help="A constant will multipy to the abundance value. This will prevent being negative when apply log on processed abundance value. Default: 1e7",
        default=1e7,
    )

    res = parser.parse_args()

    return res
