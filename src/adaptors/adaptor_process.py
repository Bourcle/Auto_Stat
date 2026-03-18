from adaptors import general_adaptor
from adaptors.proteomics import diann_adaptor, pd_adaptor, sage_adaptor
import pandas as pd


def run_adaptor_process(args: dict):

    res = pd.DataFrame()
    quantification_df = general_adaptor.import_dataframe(args)

    method_switch = {
        "pd": pd_adaptor.pd_process,
        "sage": sage_adaptor.sage_process,
        "diann": diann_adaptor.diann_process,
    }

    res = method_switch[args.method](quantification_df, args)

    return res
