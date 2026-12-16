# -*- coding: utf-8 -*-
"""
@author: ProtoQSAR,S.L.
"""
from dimorphite_dl import protonate_smiles
import pandas as pd
import os

def _protonate_one_smiles(smiles, pH):
    """
    Generate all protonation states for one SMILES.

    Returns
    -------
    tuple[str, str]
        All unique states separated by "; " and the first generated state.
        Empty strings are returned if protonation cannot be performed.
    """
    if pd.isna(smiles) or not str(smiles).strip():
        return "", ""

    try:
        protonated_states = protonate_smiles(
            str(smiles).strip(),
            ph_min=pH,
            ph_max=pH,
            precision=0.0,
            max_variants=1,
        )
    except Exception as exc:
        print(
            f'[WARNING] Protonation failed for SMILES '
            f'"{smiles}": {exc}'
        )
        return "", ""

    unique_states = list(dict.fromkeys(protonated_states or []))
    unique_states = sorted(unique_states)

    all_states = "; ".join(unique_states)
    first_state = unique_states[0] if unique_states else ""

    return all_states, first_state

def _protonate_smiles_column(df, smiles_col, pH_to_protonate):
    """
    Protonate each SMILES independently at the specified pH.

    Creates:
    - all_SMILES_protonated: all generated states separated by "; "
    - final_SMILES_protonated: first generated state
    """
    if smiles_col not in df.columns:
        raise KeyError(f'The SMILES column "{smiles_col}" was not found.')

    protonation_results = df[smiles_col].apply(
        lambda smiles: _protonate_one_smiles(smiles, pH=pH_to_protonate)
    )

    df["all_SMILES_protonated"] = protonation_results.str[0]
    df["final_SMILES_protonated"] = protonation_results.str[1]

    return df


if __name__ == "__main__":

    datasets = ['TK_MDCKIILE_Esaki2024','TK_MDCKIILE_Varma2012']

    for dataset in datasets:
        input_file_name = dataset + '_retrievedSMILES'
        path = os.path.join('..', 'data', dataset)



        df = pd.read_csv(os.path.join(path,f'{input_file_name}.csv'), sep=";")

        print(df.columns)

        pH_to_protonate = 7.4

        df = _protonate_smiles_column(df, smiles_col="Retrieved_SMILES", pH_to_protonate=pH_to_protonate)

        # Uncomment to persist the result
        df.to_csv(os.path.join(os.path.join(path,f'{dataset}-preprocessed.csv')), sep=";", index=False)
        # print(df.head())
