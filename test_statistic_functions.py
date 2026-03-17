from collections import defaultdict

import numpy as np
import pandas as pd
import pytest
import statistic_functions as s_func
from pandas.testing import assert_frame_equal
from scipy.stats import ttest_ind


def test_replace_defective_with_nan():
    """test replace_defective_with_nan function
    defective value is
        Protein probability < 0.99 = Exp. q-value Combined > 0.01,
        unique peptides < 1
        Combined total peptides < 2
        Combined unique spectral count < 2

    goal is extract the index of defective value row and replace that line with np.nan
    """
    test_df = pd.DataFrame(
        {
            "Exp. q-value: Combined": [0.01, 0.02, 0, 0, 0.01, 0.02],
            "# Unique Peptides": [1, 1, 0, 2, 1, 0],
            "# Peptides": [2, 2, 2, 1, 3, 1],
            "# PSMs": [2, 2, 2, 2, 0, 1],
            "test_value1": [10, 20, 30, 40, 50, 60],
            "test_value2": [90, 80, 70, 60, 50, 40],
        }
    )

    test_sub_df1 = test_df[["test_value1", "test_value2"]]
    test_sub_df2 = test_df[["test_value1", "test_value2"]]
    test_sub_df3 = test_df[["test_value1", "test_value2"]]

    expected_1 = pd.DataFrame(
        {
            "test_value1": [
                10,  # saved
                np.nan,  # filtered out because of Exp. q-value: Combined
                np.nan,  # filtered out because of Unique Peptides
                np.nan,  # filtered out because of Peptides
                np.nan,  # filtered out because of PSMs
                np.nan,  # filtered out because of Exp. q-value: Combined, Unique Peptides, Peptides, and PSMs
            ],
            "test_value2": [90, np.nan, np.nan, np.nan, np.nan, np.nan],  # sample as above
        }
    )

    expected_2 = pd.DataFrame(  # Scenario that shows whole values are safe
        {
            "test_value1": [10, 20, 30, 40, 50, 60],
            "test_value2": [90, 80, 70, 60, 50, 40],
        }
    )

    expected_3 = pd.DataFrame(  # Scenario that shows whole values are filtered out
        {
            "test_value1": [np.nan, np.nan, np.nan, np.nan, np.nan, np.nan],
            "test_value2": [np.nan, np.nan, np.nan, np.nan, np.nan, np.nan],
        }
    )

    # Scenario that some of values are safe
    result_scenario_1 = s_func.replace_defective_with_nan(test_df, test_sub_df1, 0.01, 1, 2, 2)

    # Scenario that whole values are safe
    result_scenario_2 = s_func.replace_defective_with_nan(test_df, test_sub_df2, 0.02, 0, 0, 0)

    # Scenario that none of values is safe
    result_scenario_3 = s_func.replace_defective_with_nan(test_df, test_sub_df3, 0.00, 2, 3, 3)

    assert_frame_equal(expected_1, result_scenario_1)
    assert_frame_equal(expected_2, result_scenario_2)
    assert_frame_equal(expected_3, result_scenario_3)


def test_column_dictionary():
    """test column_dictionary function
    It makes a dictionary of {group} as keys and {samples} as values

    goal is checking appropriate dictionary
    """

    test_df = pd.DataFrame(
        {
            "Abundance: F1, 1": [1, 2, 3, 4, 5],
            "Abundance: F2, 1": [6, 7, 8, 9, 10],
            "Abundance: F3, 1": [11, 12, 13, 14, 15],
            "Abundance: F4, 2": [16, 17, 18, 19, 20],
            "Abundance: F5, 2": [21, 22, 23, 24, 25],
            "Abundance: F6, 2": [26, 27, 28, 29, 30],
        }
    )

    expected_dict = {
        "1": ["Abundance: F1, 1", "Abundance: F2, 1", "Abundance: F3, 1"],
        "2": ["Abundance: F4, 2", "Abundance: F5, 2", "Abundance: F6, 2"],
    }

    # Change type as dict because the output of column_dictionary is defaultdict
    retrieved_group_dict = s_func.column_dictionary(test_df, method="pd")

    for expected_key, expected_values in expected_dict.items():
        assert expected_values == retrieved_group_dict[expected_key]


def test_get_protein_and_gene_name():
    """test get_protein_and_gene_name function
    It gets protein name and gene name from FASTA Title Lines

    goal is checking that the function correctly extracts protein and gene names
    """
    test_df = pd.DataFrame(
        {
            "Accession": ["P02751", "P02452", "P08123", "P02461", "P12111"],
            "FASTA Title Lines": [
                ">sp|P02751|FINC_HUMAN Fibronectin OS=Homo sapiens OX=9606 GN=FN1 PE=1 SV=5",
                ">sp|P02452|CO1A1_HUMAN Collagen alpha-1(I) chain OS=Homo sapiens OX=9606 GN=COL1A1 PE=1 SV=6",
                ">sp|P08123|CO1A2_HUMAN Collagen alpha-2(I) chain OS=Homo sapiens OX=9606 GN=COL1A2 PE=1 SV=7",
                ">sp|P02461|CO3A1_HUMAN Collagen alpha-1(III) chain OS=Homo sapiens OX=9606 GN=COL3A1 PE=1 SV=4",
                ">sp|P12111|CO6A3_HUMAN Collagen alpha-3(VI) chain OS=Homo sapiens OX=9606 GN=COL6A3 PE=1 SV=5",
            ],
        }
    )

    expected_df = pd.DataFrame(
        {
            "Accession": ["P02751", "P02452", "P08123", "P02461", "P12111"],
            "protein_name": [
                "Fibronectin",
                "Collagen alpha-1(I) chain",
                "Collagen alpha-2(I) chain",
                "Collagen alpha-1(III) chain",
                "Collagen alpha-3(VI) chain",
            ],
            "gene_name": [
                "FINC",
                "CO1A1",
                "CO1A2",
                "CO3A1",
                "CO6A3",
            ],
        }
    )

    got_protein_gene_df = s_func.get_protein_and_gene_name(test_df)

    assert_frame_equal(expected_df, got_protein_gene_df)


def test_imputate_values():
    """test immutate values function
    It imputes missing values using the median of the remain columns

    goal is checking that the function correctly returns imputated values on row
    """
    # Example DataFrame
    test_df = pd.DataFrame(
        {
            "Abundance: F1, 1": [1, 0, 0, 4, 5],
            "Abundance: F2, 1": [2, 0, 0, 0, 6],
            "Abundance: F3, 1": [3, 7, 0, 7, 0],
            "Abundance: F4, 1": [4, 0, 0, 9, 10],
            "Abundance: F5, 1": [5, 0, 0, 10, 0],
        }
    )

    # Expected output DataFrame after imputation
    expected_df = pd.DataFrame(
        {
            "Abundance: F1, 1": [1, 0, 0, 4, 5],
            "Abundance: F2, 1": [2, 0, 0, 8, 6],
            "Abundance: F3, 1": [3, 0, 0, 7, 6],
            "Abundance: F4, 1": [4, 0, 0, 9, 10],
            "Abundance: F5, 1": [5, 0, 0, 10, 6],
        }
    )
    # Run the imputation
    imputated_df = s_func.imputate_values(test_df, imputation_threshold_percent=0.6)

    assert_frame_equal(expected_df, imputated_df)


def test_global_normalization():
    """test global normalization function
    It multiply log positive constant and devide the value by total protein abundance

    goal is checking the global normalization function works right
    """
    test_values = [26, 27, 28, 29, 30]
    test_df = pd.DataFrame({"Abundance: F1, 1": test_values})

    test_total_amount = np.sum(test_values)
    log_posi_constant = 10
    expacted_series = [
        26 * log_posi_constant / test_total_amount,
        27 * log_posi_constant / test_total_amount,
        28 * log_posi_constant / test_total_amount,
        29 * log_posi_constant / test_total_amount,
        30 * log_posi_constant / test_total_amount,
    ]

    global_normalized_series = s_func.global_normalization(test_df, "Abundance: F1, 1", log_posi_constant)

    assert expacted_series == list(global_normalized_series)


def test_cv_filter():
    """test coefficients variant filter function
    It will change the row that have coefficient variant over the threshold with zero

    goal is cv_filter function changes the row that have threshold-over cv value with zero
    """
    test_df = pd.DataFrame(
        {
            "Abundance: F1, 1": [10, 20, 30, 40, 50],
            "Abundance: F2, 1": [0, 25, 0, 45, 55],
            "Abundance: F3, 1": [10, 21, 29, 41, 49],
            "Abundance: F4, 1": [12, 22, 31, 42, 52],
        }
    )

    expected_df = pd.DataFrame(
        {
            "Abundance: F1, 1": [0, 20, 0, 40, 50],
            "Abundance: F2, 1": [0, 25, 0, 45, 55],
            "Abundance: F3, 1": [0, 21, 0, 41, 49],
            "Abundance: F4, 1": [0, 22, 0, 42, 52],
            "CV_1": [
                0.5863,
                0.0850,
                0.5782,
                0.0445,
                0.0444,
            ],
        }
    )

    cv_filtered_df = s_func.cv_filter(test_df, "1", 0.3)

    assert_frame_equal(expected_df, cv_filtered_df, check_exact=False, atol=1e-4)


def test_median_tendency():
    """test median tendency normalization function
    It will normalize remain columns according to the median of the column comes at first.
    The dataframe will have same median value for each column

    goal is median tendency normalization set the whole median of dataframe are equal.
    """
    test_df = pd.DataFrame(
        {
            "Abundance: F1, 1": [np.nan, 20, np.nan, 40, 50],  # median=40
            "Abundance: F2, 1": [np.nan, 25, np.nan, 45, 55],  # median=45
            "Abundance: F3, 1": [np.nan, 21, np.nan, 41, 49],  # median=41
            "Abundance: F4, 1": [np.nan, 22, np.nan, 42, 52],  # median=42
        }
    )
    test_median_of_first_column = 40

    expected_df = pd.DataFrame(
        {
            "Abundance: F1, 1": [np.nan, 20, np.nan, 40, 50],  # median=40
            "Abundance: F2, 1": [np.nan, 20, np.nan, 40, 50],  # median=40
            "Abundance: F3, 1": [np.nan, 20, np.nan, 40, 48],  # median=40
            "Abundance: F4, 1": [np.nan, 20, np.nan, 40, 50],  # median=40
        }
    )

    median_tendency_transformed_df = test_df.copy()
    column_list = ["Abundance: F1, 1", "Abundance: F2, 1", "Abundance: F3, 1", "Abundance: F4, 1"]
    for column in column_list:
        median_tendency_transformed_df[column] = s_func.median_tendency(
            test_median_of_first_column, median_tendency_transformed_df[column]
        )

    assert_frame_equal(expected_df, median_tendency_transformed_df)


def test_calculate_fc_and_pvalue():
    """test calculate_fc_and_pvalue function
    It will calculate fold change and p-value for each row

    goal is calculate_fc_and_pvalue function correctly calculate fold change and p-value for each row
    """
    test_df = pd.DataFrame(
        {
            "Abundance: F1, 1": [np.nan, 17, np.nan, 19, 20],
            "Abundance: F2, 1": [np.nan, 17, np.nan, 19, 20],
            "Abundance: F3, 1": [np.nan, 17, np.nan, 19, 20],
            "Abundance: F4, 1": [np.nan, 17, np.nan, 19, 29],
            "Abundance: F5, 2": [np.nan, 20, np.nan, 40, 50],
            "Abundance: F6, 2": [np.nan, 20, np.nan, 40, 50],
            "Abundance: F7, 2": [np.nan, 20, np.nan, 40, 48],
            "Abundance: F8, 2": [np.nan, 20, np.nan, 40, 50],
        }
    )

    test_group_sample_dict = {
        "1": ["Abundance: F1, 1", "Abundance: F2, 1", "Abundance: F3, 1", "Abundance: F4, 1"],
        "2": ["Abundance: F5, 2", "Abundance: F6, 2", "Abundance: F7, 2", "Abundance: F8, 2"],
    }

    expected_df = pd.DataFrame(
        {
            "Abundance: F1, 1": [np.nan, 17, np.nan, 19, 20],
            "Abundance: F2, 1": [np.nan, 17, np.nan, 19, 20],
            "Abundance: F3, 1": [np.nan, 17, np.nan, 19, 20],
            "Abundance: F4, 1": [np.nan, 17, np.nan, 19, 29],
            "Abundance: F5, 2": [np.nan, 20, np.nan, 40, 50],
            "Abundance: F6, 2": [np.nan, 20, np.nan, 40, 50],
            "Abundance: F7, 2": [np.nan, 20, np.nan, 40, 48],
            "Abundance: F8, 2": [np.nan, 20, np.nan, 40, 50],
            "average_fc_2/1": [np.nan, 3.0, np.nan, 21.0, 27.25],
            "p-value_2/1": [np.nan, 0.0, np.nan, 0.0, 0.0008],
        }
    )

    test_calculate_fc_and_pvalue_df = s_func.calculate_fc_and_pvalue(test_df, test_group_sample_dict)

    assert_frame_equal(expected_df, test_calculate_fc_and_pvalue_df, check_exact=False, atol=1e-4)


def test_statistical_process():
    """test whole process of statistical functions

    It will run whole process of statistical functions on the given dataset

    goal is whole process of statistical functions run correctly.
    """
    test_raw_df = pd.DataFrame(
        {
            "Accession": ["P02452", "P02751", "P08123", "P02461", "P12111"],
            "Exp. q-value: Combined": [0.01, 0.02, 0, 0, 0.01],
            "# Unique Peptides": [1, 1, 0, 2, 1],
            "# Peptides": [2, 2, 2, 1, 3],
            "# PSMs": [2, 2, 2, 2, 0],
            "FASTA Title Lines": [
                ">sp|P02452|CO1A1_HUMAN Collagen alpha-1(I) chain OS=Homo sapiens OX=9606 GN=COL1A1 PE=1 SV=6",
                ">sp|P02751|FINC_HUMAN Fibronectin OS=Homo sapiens OX=9606 GN=FN1 PE=1 SV=5",
                ">sp|P08123|CO1A2_HUMAN Collagen alpha-2(I) chain OS=Homo sapiens OX=9606 GN=COL1A2 PE=1 SV=7",
                ">sp|P02461|CO3A1_HUMAN Collagen alpha-1(III) chain OS=Homo sapiens OX=9606 GN=COL3A1 PE=1 SV=4",
                ">sp|P12111|CO6A3_HUMAN Collagen alpha-3(VI) chain OS=Homo sapiens OX=9606 GN=COL6A3 PE=1 SV=5",
            ],
            "Abundance: F1, 1": [30, 18, np.nan, 39, 39],
            "Abundance: F2, 1": [29, 42, np.nan, 40, np.nan],
            "Abundance: F3, 1": [31, np.nan, 19, 41, 38],
            "Abundance: F4, 1": [31, 21, 18, 41, np.nan],
            "Abundance: F5, 2": [38, 28, np.nan, 48, 42],
            "Abundance: F6, 2": [39, 26, np.nan, 46, 40],
            "Abundance: F7, 2": [39, 30, 37, 45, 42],
            "Abundance: F8, 2": [np.nan, 27, np.nan, 47, 43],
        }
    )
    test_group_sample_dict = {
        "1": ["Abundance: F1, 1", "Abundance: F2, 1", "Abundance: F3, 1", "Abundance: F4, 1"],
        "2": ["Abundance: F5, 2", "Abundance: F6, 2", "Abundance: F7, 2", "Abundance: F8, 2"],
    }
    test_sub_df = test_raw_df[
        [
            "Abundance: F1, 1",
            "Abundance: F2, 1",
            "Abundance: F3, 1",
            "Abundance: F4, 1",
            "Abundance: F5, 2",
            "Abundance: F6, 2",
            "Abundance: F7, 2",
            "Abundance: F8, 2",
        ]
    ]
    test_imputation_threshold = 0.6
    test_cv_threshold = 0.3
    test_log_posi_constant = 1e7

    expected_df = pd.DataFrame(
        {
            "Accession": ["P02452", "P02751", "P08123", "P02461", "P12111"],
            "protein_name": [
                "Collagen alpha-1(I) chain",
                "Fibronectin",
                "Collagen alpha-2(I) chain",
                "Collagen alpha-1(III) chain",
                "Collagen alpha-3(VI) chain",
            ],
            "gene_name": ["CO1A1", "FINC", "CO1A2", "CO3A1", "CO6A3"],
            "Abundance: F1, 1": [20.9854, np.nan, 20.2880, 21.3639, 21.3639],
            "Abundance: F2, 1": [20.9703, np.nan, 20.3217, 21.4342, 21.3791],
            "Abundance: F3, 1": [21.0278, np.nan, 20.3215, 21.4312, 21.3215],
            "Abundance: F4, 1": [21.0184, np.nan, 20.2341, 21.4217, 21.3310],
            "CV_1": [0.0754, 0.3065, 0.0582, 0.0567, 0.0585],
            "Abundance: F5, 2": [21.2160, 20.7754, np.nan, 21.5530, 21.3604],
            "Abundance: F6, 2": [21.2699, 20.6849, np.nan, 21.5081, 21.3064],
            "Abundance: F7, 2": [21.2347, 20.8562, np.nan, 21.4412, 21.3416],
            "Abundance: F8, 2": [21.2177, 20.6872, np.nan, 21.4869, 21.3586],
            "CV_2": [0.0208, 0.0448, np.nan, 0.0243, 0.0142],
            "average_fc_2/1": [0.2341, np.nan, np.nan, 0.0845, -0.0071],
            "p-value_2/1": [0.0000, np.nan, np.nan, 0.0283, 0.7130],
        }
    )

    test_statistical_process_df = s_func.statistical_process(
        test_raw_df,
        test_sub_df,
        test_group_sample_dict,
        test_imputation_threshold,
        test_cv_threshold,
        test_log_posi_constant,
    )

    assert_frame_equal(expected_df, test_statistical_process_df, check_exact=False, atol=1e-4)
