import numpy as np
import pandas as pd

import statistic_functions as s_func
from parse_statistic_args import parse_statistic_args

if __name__ == "__main__":

    args = parse_statistic_args()

    print("Read Excel Data...\n")
    # Read Excel Data from main_dir
    raw_df = pd.read_excel(f"{args.input_path}/{args.file_name}", sheet_name=0)
    # Subset Abundance dataframe from raw_df
    try:
        sub_df = raw_df.filter(regex="Abundance: ").astype(np.float64)
    except:
        raise Exception("Method Argument is wrong. Please check again :(")
    # Get Group dictionary
    print("Get Groups...\n")
    group_dict = s_func.column_dictionary(sub_df, args.method)
    # Filter Protein Probabilities and unique peptides etc.
    print("Filtering Data...\n")
    filtered_df = s_func.replace_defective_with_nan(
        raw_df,
        sub_df,
        float(args.protein_probability),
        int(args.unique_peptides),
        int(args.combined_total_peptides),
        int(args.combined_unique_spectral_count),
    )
    # Process data and store it in Excel file with sheet name as 'processed'
    print("Statistical Process...\n")
    processed_df = s_func.statistical_process(
        raw_df,
        filtered_df,
        group_dict,
        float(args.imputation_threshold),
        float(args.cv_threshold),
        float(args.log_positive_constant),
    )
    print("Writing Excel...\n")

    with pd.ExcelWriter(
        f"{args.input_path}/{args.file_name}", engine="openpyxl", mode="a", if_sheet_exists="replace"
    ) as writer:
        processed_df.to_excel(writer, sheet_name="_stat_processed", index=False, header=True)

    print("Done with statistical process! Have a good day! :)\n")
