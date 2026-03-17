from collections import defaultdict

import numpy as np
import pandas as pd
from scipy.stats import ttest_ind


def replace_defective_with_nan(
    df: pd.DataFrame,
    sub_df: pd.DataFrame,
    protein_probability=0.01,
    unique_peptides=1,
    combined_total_peptides=2,
    combined_spectral_count=2,
) -> pd.DataFrame:
    """Replace defective value with np.nan

    Args:
        df (pd.DataFrame): Raw dataframe. which is input of extract_filter_index function.
        sub_df (pd.DataFrame): subseted dataframe which only has abundance values
        method (str): search method. It could be pd, diann, etc.
        protein_probability (float, optional): The value of Exp. q-value Combined cut-off.
            The row will be cut out if it is over the cut-off. Defaults to 0.01.
        unique_peptides (int, optional): The value of unique peptides cut-off.
            The row will be cut out if it is under the cut-off. Defaults to 1.
        combined_total_peptides (int, optional): The value of combined total peptides cut-off.
            The row will be cut out if it is under the cut-off. Defaults to 2.
        combined_spectral_count (int, optional): The value of combined unique spectral count cut-off.
            The row will be cut out if it is under the cut-off. Defaults to 2.

    Returns:
        pd.DataFrame: subseted dataframe with the np.nan converted values caused by extract_filter_index function.
    """
    res = pd.DataFrame()
    # Extract index to replace value to Nan

    # PD abundance filtering
    # Filter out Protein probability < 0.99 = Exp. q-value Combined > 0.01
    # Filter out unique peptides < 1
    # Filter out Combined total peptides < 2
    # Filter out Combined unique spectral count < 2

    filter_index = df[
        (df["Exp. q-value: Combined"] > float(protein_probability))
        | (df["# Unique Peptides"] < int(unique_peptides))
        | (df["# Peptides"] < int(combined_total_peptides))
        | (df["# PSMs"] < int(combined_spectral_count))
    ].index

    if filter_index.empty:
        print("No index to filter.")
    else:
        # Replace value to Nan in dataframe with index of filter_index
        sub_df.loc[sub_df.index.isin(filter_index)] = np.nan
    res = sub_df

    return res


def column_dictionary(df: pd.DataFrame, method: str) -> dict:
    """Get a dictionary that has group names as keys and each columns belongs to each group as values

    Args:
        df (pd.DataFrame): Subsetted dataframe containing columns with group names
        method (str): search method. It could be pd, diann, etc.

    Returns:
        dict: It might return a dictionary {group_name: [each_column_names]}
    """
    res = defaultdict(list)  # use defaultdict instead of setdefault
    if method == "pd":
        for column_name in list(df.columns):
            # Set key of dictionary to group. It is always on the next side of ','
            group_name = column_name.split(",")[1].strip()
            # Append columns to group
            res[group_name].append(column_name)
    else:
        print("Please Check the Method input :(")

    return res


def get_protein_and_gene_name(df: pd.DataFrame) -> pd.DataFrame:
    """Get protein name and gene name from the column name "FASTA Title Lines" and append protein_name column and gene_name column.
    After create a dataframe with the protein_name and gene_name, FASTA Title Lines column will be dropped.

    Args:
        df (pd.DataFrame): Raw dataframe containing "FASTA Title Lines" column

    Returns:
        pd.DataFrame: Dataframe containing protein_name and gene_name as columns.
    """
    # Add .copy() to avoid SettingWithCopyWarning
    res = df[["Accession", "FASTA Title Lines"]].copy()
    protein_name = []
    gene_name = []

    for fasta_value in res["FASTA Title Lines"]:
        # Parsing FASTA Ttitle Lines to get protein names and gene names.
        # It is on third position when divided by "|", and comes before "OS="
        # Ex) parsed_fasta: COL1A1_HUMAN Collagen alpha-1(I) chain
        parsed_fasta = fasta_value.strip().split("|")[2].split("OS=")[0]
        # Ex) protein_gene_name: ['COL1A1_HUMAN', 'Collagen', 'alpha-1(I)', 'chain', '']
        protein_gene_name = parsed_fasta.split(" ")
        # The protein name is the chunk starting from the second position when divided by " ". Ex) Collagen alpha-1(I) chain
        protein_name.append(" ".join(protein_gene_name[1:-1]))
        # The gene name is on the first position when divided by " ". Ex) COL1A1
        gene_name.append(protein_gene_name[0].split("_")[0])

    res["protein_name"] = protein_name
    res["gene_name"] = gene_name
    res = res.drop(columns=["FASTA Title Lines"], axis=1)

    return res


def imputate_under_threshold(row_values: list) -> list:
    """Imputate when the row contains zero values under the imputation threshold.
    It will replace zero values with the median of remains

    Args:
        row_values (list): Row values of data frame.

    Returns:
        list: Imputated row value in list.
    """
    res = row_values
    site_of_zero = []
    non_zero_values = []

    for value_index, the_value in enumerate(res):
        if the_value == 0:
            site_of_zero.append(value_index)
        else:
            non_zero_values.append(the_value)
    # Get the accurate median value
    median_value = np.median(non_zero_values)
    # Replace zero with the median of remaining values

    for zero_index in site_of_zero:
        res[zero_index] = median_value

    return res


def imputate_values(df: pd.DataFrame, imputation_threshold_percent=0.6) -> pd.DataFrame:
    """Imputate the rows with the number of zero values under the threshold.
    Otherwise, replace the values of the row with zero.

    Args:
        df (pd.DataFrame): Dataframe contains samples of a group
        imputation_threshold_percent (int, optional): The threshold of imputation.
            If the row have zero values under the threshold, it will be imputed. Defaults to 60.

    Returns:
        pd.DataFrame: Imputated dataframe.
    """
    res = df.fillna(0, inplace=False)
    number_of_samples = len(res.columns)
    # If zeroes make up over 60% of the samples, that row will be replaced with zero.
    imputation_threshold = number_of_samples * imputation_threshold_percent

    for df_index, *row_values in res.itertuples():
        # If there are two zeros in the row, replace remaining values
        number_of_zeroes = row_values.count(0)
        if number_of_zeroes > imputation_threshold:
            row_values = [0] * len(row_values)
        else:
            row_values = imputate_under_threshold(row_values)

        res.loc[df_index] = row_values

    return res


def global_normalization(df: pd.DataFrame, column: str, log_posi_constant: int) -> pd.Series:
    """Global normalize on a sample.
    It will devide each abundance in sample by total protein abundance, and then multiply {log_posi_constant} to avoid being negative value when apply log.

    Args:
        df (pd.DataFrame): dataframe containing samples of a group.
        column (str): sample name.
        log_posi_constant (int): Constant value to avoid being negative when apply logarithm.

    Returns:
        pd.Series: Global normalized pd.Series.
    """
    res = []
    the_values = df[column]
    sum_of_columns = np.sum(the_values, axis=0)
    res = the_values * log_posi_constant / sum_of_columns

    return res


def cv_filter(df: pd.DataFrame, group: str, cv_threshold_percent=0.3) -> pd.DataFrame:
    """Calculates coefficient variants and filter out if the calculated coefficient variants over the threshold.

    Args:
        df (pd.DataFrame): Dataframe of samples of a group.
        group (str): Group name for the column name after calculating the coefficient variants
        cv_threshold_percent (int, optional): Threshold to filter out. Defaults to 30.

    Returns:
        pd.DataFrame: Filter outed dataframe according to the cv_threshold.
    """
    res = df.copy()
    column_list = list(res.columns)
    # Calculate Coefficient Variance
    res[f"CV_{group}"] = np.std(res, axis=1) / np.mean(res, axis=1)
    # Fill Nan value with Zero
    res[f"CV_{group}"].fillna(0, inplace=True)
    # Filter the rows with CV values over the threshold
    res.loc[res[f"CV_{group}"] > cv_threshold_percent, column_list] = 0

    return res


def median_tendency(main_median: np.float64, sub_sample: pd.DataFrame) -> pd.DataFrame:
    """The value of each group will be tuned according to the median of the first sample in group.

    Args:
        main_median (pd.DataFrame): Median of the first sample in group.
        sub_sample (pd.DataFrame): Dataframe contains samples of each group.

    Returns:
        pd.DataFrame: Median tendency normalized dataframe of a group.
    """
    res = pd.DataFrame()
    # Drop Nan of sub sample
    sub_median = np.median(sub_sample.dropna())
    # Calculate median difference between main_median and sub_median
    median_diff = main_median - sub_median
    # Add median difference to sub_sample values to make all values same as main_median
    res = sub_sample + median_diff

    return res


def calculate_fc_and_pvalue(df: pd.DataFrame, group_samples: dict) -> pd.DataFrame:
    """Calculates average fold change and p-value compare to the first group.
    Each groups except the first group will be compared to the group at first.
    Each calculated fold change and p-value will be attached to the end of the dataframe.
    If the numbers of samples in each groups are more than one, It can calculate the average fold change and p-value in Welch's t-test manner.
    However, if one of the groups contains only one sampls, It will calculate just fold change.
    Of course, if the other one contains multiple samples, the fold change will be compared with average of the group.

    Args:
        df (pd.DataFrame): Dataframe comes through the value imputation, global normalization, cv-filtering, median tendency normlization.
            It contains whole samples.
        group_samples (dict): A dictionary consisited of groups as keys and samples as values.

    Returns:
        pd.DataFrame: A dataframe has (average) fold change and p-value columns on the right side of it.
    """
    res = df.copy()
    # Set a group which comes first as control group
    control_group = list()

    for group, samples_of_group in list(group_samples.items()):
        if not control_group:
            # Set the group comes first as control group
            control_group = group
            # Subset dataframe of control group from main dataframe
            control_df = res[samples_of_group]
            number_of_control_samples = len(control_df.columns)
        else:
            # Subset dataframe of experimental group from main dataframe
            experimental_df = res[samples_of_group]
            number_of_experimental_samples = len(experimental_df.columns)
            # Calculate fold change (FC) between experimental group and control group. FC = group / control_group
            fold_change_column_name = f"average_fc_{group}/{control_group}"
            p_value_column_name = f"p-value_{group}/{control_group}"

            if number_of_control_samples > 1 and number_of_experimental_samples > 1:
                # It works when the number of samples on each groups more than one
                res[fold_change_column_name] = experimental_df.mean(axis=1) - control_df.mean(axis=1)
                # Calculate p-value from Welch's t-test between experimental group and control group. Welch's t-test is more general way to get p-value.
                res[p_value_column_name] = ttest_ind(experimental_df, control_df, axis=1, equal_var=False).pvalue
            elif number_of_control_samples > 1 and number_of_experimental_samples == 1:
                res[fold_change_column_name] = experimental_df - control_df.mean(axis=1)
                # Cannot get p-value because there is only one experimental sample
                res[p_value_column_name] = np.nan
            elif number_of_control_samples == 1 and number_of_experimental_samples > 1:
                res[fold_change_column_name] = experimental_df.mean(axis=1) - control_df
                # Cannot get p-value because there is only one control sample
                res[p_value_column_name] = np.nan
            else:
                # Cannot get average foldchange and p-value. yet get fold change instead
                res[f"fc_{group}/{control_group}"] = experimental_df - control_df
                # Calculate p-value from t-test between experimental group and control group.
                res[p_value_column_name] = np.nan

    return res


def statistical_process(
    raw_df: pd.DataFrame,
    df: pd.DataFrame,
    group_samples: dict,
    imputation_threshold: int,
    cv_threshold: int,
    log_posi_constant: int,
) -> pd.DataFrame:
    """Statistical process.
    It contains getting a dataframe contains only protein and gene name, imputation values, global normalization,
    coefficient variants filtering, log normalization, median tendency normalization, and calculating (average) fold change and p-value.

    Args:
        raw_df (pd.DataFrame): A dataframe. It is just a raw data in excel from search method.
        df (pd.DataFrame): A subsetted dataframe contains the abundance values of samples.
        group_samples (dict): A dictionary consisited of groups as keys and samples as values.
        imputation_threshold (int): The threshold of imputation.
            If the row have zero values under the threshold, it will be imputed.
        cv_threshold (int): Threshold to filter out.
        log_posi_constant (int): Constant value to avoid being negative when apply logarithm.

    Returns:
        pd.DataFrame: A dataframe comes through the statistical process.
    """
    res = get_protein_and_gene_name(raw_df)
    for group in group_samples:
        # Fill Nan values with Zero
        column_list = group_samples[group]
        tmp_df = df[column_list]
        tmp_df = imputate_values(tmp_df, imputation_threshold_percent=imputation_threshold)

        for column in column_list:
            # Calculate Global Normalization by dividing the sum of columns and multiply 10000000 to avoid being negative value when log2 normalization
            tmp_df[column] = global_normalization(tmp_df, column, log_posi_constant)

        if tmp_df.shape[1] > 1:
            # Filter rows with CV values over 30%
            tmp_df = cv_filter(tmp_df, group=group, cv_threshold_percent=cv_threshold)
        else:
            # Set CV values to Nan when there is only one sample in group
            tmp_df[f"CV_{group}"] = np.nan
        # Replace zeros to Nan to avoid error when put log2 on dataframe
        tmp_df.replace(0, np.nan, inplace=True)
        # Log2 normalization
        tmp_df.loc[:, column_list] = np.log2(tmp_df.loc[:, column_list])
        # Get median value of the first sample of a group without nan value
        median_max = 0.0
        for column in column_list:
            median_max = max(median_max, np.median(tmp_df[column].dropna()))

        for column in column_list:
            # Normalize other values with median value of the first sample
            tmp_df[column] = median_tendency(median_max, tmp_df[column])

        # merge those dataframe in one
        res = pd.merge(res, tmp_df, left_index=True, right_index=True, how="outer")
        # Calculate Fold Change and p-value for each group compare to the control group (group No.1).
    res = calculate_fc_and_pvalue(res, group_samples)

    return res
