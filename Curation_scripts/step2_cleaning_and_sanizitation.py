# -*- coding: utf-8 -*-
"""
@author: protoQSAR
"""



# ----------------------------------------------------
# CLEAN ENVIRONMENT
# ----------------------------------------------------
for i in list(globals().keys()):
    if not i.startswith('_'):
        exec('del ' + i)


# ----------------------------------------------------
# IMPORTS
# ----------------------------------------------------

import pandas as pd
import os
import re
from pathlib import Path
from rdkit import Chem
from rdkit.Chem.SaltRemover import SaltRemover
from itertools import groupby
from statistics import median
from statistics import stdev
import numpy as np
import warnings
warnings.filterwarnings('ignore', category=FutureWarning)
pd.options.mode.chained_assignment = None
 ############################## SET WORKING DIRECTORY TO SCRIPT LOCATION ###########################

parent = Path(__file__).resolve().parent
os.chdir(parent)
print(f'Working on: \n {os.getcwd()}')


# ----------------------------------------------------
# FUNCTIONS
# ----------------------------------------------------



def uniq_values(iterable):
    seen = set()
    uniq_list = [x for x in list(iterable) if x in seen or seen.add(x)]
    return set(uniq_list)


def all_equal(iterable):
    g = groupby(iterable)
    return next(g, True) and not next(g, False)


def geo_mean(iterable):
    a = np.array(iterable)
    return a.prod() ** (1.0 / len(a))


def ari_mean(iterable):
    a = np.array(iterable)
    return a.sum() / len(a)


# ----------------------------------------------------
# FUNCTIONS
# ----------------------------------------------------

datasets = ['TK_MDCKIILE_Esaki2024','TK_MDCKIILE_Varma2012']


for dataset in datasets:


    PATH = os.path.join('..', 'data', dataset)
    INPUT_FILE = f'{dataset}-preprocessed.csv'

    print(f'\n[+] Working with file {PATH}/{INPUT_FILE}')

    df_dataset = pd.read_csv(os.path.join(PATH,INPUT_FILE), sep=';', encoding="utf-8")
    initial_shape = df_dataset.shape

    df_dataset['y'] = df_dataset['Original_VALUE'].apply(lambda val: 1 if val >=5 else 0)


    dataset_all = df_dataset

    ##############################################################################
    ######################### STEP 0: removing empty values #####################
    ##############################################################################


    dataset_all.set_index("ID", inplace=True)


    dataset_all = dataset_all.dropna(subset=['final_SMILES_protonated', 'y'])
    dataset_all.reset_index(inplace = True)


    dataset_smiles_y = dataset_all[["ID", 'final_SMILES_protonated', 'Original_VALUE', 'y']]

    print(dataset_smiles_y.head())

    dataset_smiles_y["ID"] = dataset_smiles_y["ID"].astype(str)

    # dataset_smiles_y = dataset_all[['SMILES','y']]
    ##############################################################################
    ######################### STEP 1: smile sanitization #####################
    ##############################################################################

    print("  [++] Sanitizing SMILES ")

    san_smiles = []
    incorrect_smiles = []

    for smi in dataset_all["final_SMILES_protonated"]:
        # print(smi,smi==np.NaN)
        if len(str(smi)) == 1:
            incorrect_smiles.append(smi)

    for smi in dataset_all["final_SMILES_protonated"]:
        try:
            sanitized_smi = Chem.MolToSmiles(Chem.MolFromSmiles(smi))
            san_smiles.append(sanitized_smi)
        except:
            san_smiles.append("-")
            incorrect_smiles.append(smi)
        # print(smi)

    dataset_smiles_y.insert(2, "SAN_SMILES", san_smiles)


    rows_to_drop_by_incorrect_smiles = set()

    for i, row in dataset_smiles_y.iterrows():
        # print(row)
        for j, value in enumerate(row.items()):

            if j == 1 and value[1] in incorrect_smiles:
                rows_to_drop_by_incorrect_smiles.add(i)


    rows_to_drop_by_incorrect_smiles = list(rows_to_drop_by_incorrect_smiles)

    df_clean_by_sanit = dataset_smiles_y.drop(
        dataset_smiles_y.index[rows_to_drop_by_incorrect_smiles]
    )

    df_clean_by_sanit.reset_index(inplace=True, drop=True)


    if len(rows_to_drop_by_incorrect_smiles) > 0:
        print(
            "\tYour dataset had {} incorrect molecules. They have been eliminated.:\n".format(
                len(rows_to_drop_by_incorrect_smiles)
            )
        )
        for inco_smi in rows_to_drop_by_incorrect_smiles:
            print("\t\t", dataset_smiles_y.iloc[inco_smi]["final_SMILES_protonated"], "\n")
    else:
        print("\tCongratulations, your dataset has not incorrect smiles.")


    ##############################################################################
    ############################ STEP 2: salt elimination ########################
    ##############################################################################

    print("  [++] Eliminating salts ")

    withoutsalts = []
    i = 1

    for smi in df_clean_by_sanit["SAN_SMILES"]:
        mol = Chem.MolFromSmiles(smi)
        remover = SaltRemover(
            defnData="[Na,Cl,K,O,OH,Fe,F,H,Al,Mg,Co,Ti,NH4,Mn,Si,Ca,Au,I,Hg,Mo,Zn,Br,Ag,Sr,Cu,Bi,S,Li,NH3,He,Y,Ar,Ba,La,Tl,Pb,B]"
        )
        mol = remover.StripMol(mol)
        smiles_new = Chem.MolToSmiles(mol)
        smiles_new = smiles_new.replace(".[H+]", "").replace(
            "[H+].", ""
        )  # because saltremover do not eliminate H+
        withoutsalts.append(smiles_new)


    df_clean_by_sanit.insert(3, "W/O SALTS", withoutsalts)


    prompt = []

    for smile_with, smile_without in zip(
        df_clean_by_sanit["SAN_SMILES"], df_clean_by_sanit["W/O SALTS"]
    ):
        if smile_with != smile_without:
            prompt.append("\t{} --> {}".format(smile_with, smile_without))

    if len(prompt) != 0:
        print("\tYour dataset had salts, that have been eliminated:\n")
        for messaje in prompt:
            print(messaje)
    else:
        print("\tCongratulations, your dataset has not salts.")



    # %%
    ##############################################################################
    ################ STEP 3: eliminate inorganic and organometallics #############
    ##############################################################################

    print("  [++] Eliminating inorganic and organometallic compounds")

    # allowed_atoms = [1,5,6,7,8,9,17,35,53,14,15,16,]
    allowed_atoms = ["H", "N", "C", "O", "P", "S", "Si", "P", "F", "Cl", "Br", "I"]

    organometalics_andbad = set()
    # check_for_Boro = []
    # bromo = []


    for san_smile in df_clean_by_sanit["W/O SALTS"]:

        mol = Chem.MolFromSmiles(san_smile)
        correct = True
        present_atoms = set()
        for atom in mol.GetAtoms():
            present_atoms.add(atom.GetSymbol())
            if atom.GetSymbol() not in allowed_atoms:
                correct = False
                break
        if correct == False:
            organometalics_andbad.add(san_smile)

        if "C" not in present_atoms:
            if "Si" not in present_atoms:
                organometalics_andbad.add(san_smile)

    # print()
    if len(organometalics_andbad) > 0:
        print(
            "\nYour dataset had {} molecules with forbiden atoms or are inorganic. They have been eliminated.".format(
                len(organometalics_andbad)
            )
        )
        for incorrect_smile in organometalics_andbad:
            print("\t", incorrect_smile)
    else:
        print(
            "\tCongratulations, your dataset has not inorganic and organometallic compounds."
        )

    rows_to_drop = set()

    for i, row in df_clean_by_sanit.iterrows():
        for j, value in enumerate(row.items()):
            if j == 3 and value[1] in organometalics_andbad:
                rows_to_drop.add(i)


    rows_to_drop = list(rows_to_drop)
    df_clean = df_clean_by_sanit.drop(df_clean_by_sanit.index[rows_to_drop])


    df_clean_by_sanit.reset_index(inplace=True, drop=True)
    df_clean = df_clean[["ID", "W/O SALTS", "Original_VALUE", "y"]]

    df_clean.columns = ["ID", "SMILES", "Original_VALUE", "y"]

    # in case that the original smaile is a salt, we have to drop also nan SMILES

    df_clean = df_clean[df_clean["SMILES"] != ""]


    ##############################################################################
    ####################### STEP 4: Check duplicated SMILES ######################
    ##############################################################################


    print("  [++] Checking for repeated compounds")

    # The management of duplicated cannot be performed automatically, because the y
    # value can be different among duplicates.


    # just first check
    san_smiles_unique = []
    san_smiles_repeated = []

    for smi in df_clean.SMILES:
        san_smi = Chem.MolToSmiles(Chem.MolFromSmiles(smi))
        if san_smi not in san_smiles_unique:
            san_smiles_unique.append(san_smi)
        elif san_smi not in san_smiles_repeated:
            san_smiles_repeated.append(san_smi)

    if len(df_clean.SMILES) != len(san_smiles_unique):
        print("\n\tWARNING! Your dataset contains duplicated compounds:")
        print("\t Repeated sanitized SMILES", san_smiles_repeated)
        print("\n\n\tPlease, check duplicated molecules manually")
    else:
        print("\tCongratulations, your dataset has not duplicated compounds.")

    # evaluate in deep

    if any(value not in (0, 1) for value in df_clean["y"]):
        print("The variable is numerical")
        # check if there are any duplicates
        uniq = uniq_values(df_clean.SMILES)

        # check if we got any duplicate molecules
        if len(uniq) == 0:
            print("\nThere are no duplicate molecules in the dataframe")
            df_filtered = df_clean
        else:
            # find response variables for duplicates
            to_keep = pd.DataFrame(columns=["ID", "SMILES", "y"])

            longitudes = []
            to_csv_df = pd.DataFrame(columns=["ID", "SMILES", "y"])

            # check all values in the list of duplicates
            for unival in uniq:
                print("\n################NEW DUPLICATED MOLECULE######\n")
                # save all the response variables (y) of the duplicated molecules
                idxs = [
                    row["ID"] for i, row in df_clean.iterrows() if row["SMILES"] == unival
                ]
                print(idxs[0])
                y_unival = [
                    row["y"] for i, row in df_clean.iterrows() if row["SMILES"] == unival
                ]
                print(
                    "\nResponse variable values for molecule {molec}:\n{alist} ".format(
                        molec=unival, alist=y_unival
                    )
                )
                # print standard deviation of all values
                print(
                    "\nAbsolute relative Standard Deviation of response values is {rsd}".format(
                        rsd=abs(stdev(y_unival) / ari_mean(y_unival))
                    )
                )

                ### modification for batch collection of data with stdev/mean <5%.
                ## comment block 2 and de-comment block 1

                # ############ --------------------- BLOC1-----------------------##########
                if abs((stdev(y_unival) / ari_mean(y_unival))) >= 0.2:
                    for value in y_unival:
                        new_index = "_".join(idxs)
                        to_csv_df = to_csv_df.append(
                            {"ID": new_index, "SMILES": unival, "y": value},
                            ignore_index=True,
                        )
                    print(
                        "\nThe duplicated molecules with their values will be saved in a csv file"
                    )

                else:

                    new_y = ari_mean(y_unival)
                    new_index = "_".join(idxs)
                    to_keep = to_keep._append(
                        {"ID": new_index, "SMILES": unival, "y": new_y}, ignore_index=True
                    )
                    print(
                        "\nThe arithmetic mean of the values has been calculated and assigned as the response value for this molecule"
                    )
                    print("\nValue:" + str(new_y))

                longitudes.append(y_unival)
                df_clean = df_clean.drop(df_clean[df_clean.SMILES == unival].index)
                df_clean.reset_index(inplace=True, drop=True)

            # finally, we append the rows with the unique molecules and response variables that we saved before
            df_filtered = df_clean._append(to_keep)

            print("\nWe keep ", to_keep.shape[0], " of the duplicated molecules")
            if to_csv_df.empty:
                pass
            else:

                to_csv_df.to_csv(
                    os.path.join(PATH,f"{dataset}-repeated_molecules_for_manual_analysis.csv"),
                    sep=";",
                    index=False,
                )
                print(
                    "\nThe selected repeated molecules have been saved in file '{}-repeated_molecules_for_manual_analysis.csv' for manual filtering.".format(
                        PATH + dataset
                    )
                )


    else:
        print("The variable is categorical")
        # check if there are any duplicates
        uniq = uniq_values(df_clean.SMILES)
        # check if we got any duplicate molecules
        if len(uniq) == 0:
            print("\nThere are no duplicate molecules in the dataframe")
            df_filtered = df_clean
        else:
            # find response variables for duplicates
            to_keep = pd.DataFrame(columns=["ID", "SMILES", "y"])
            # check all values in the list of duplicates
            for unival in uniq:
                # save all the response variables (y) of the duplicated molecules
                idxs = [
                    row["ID"] for i, row in df_clean.iterrows() if row["SMILES"] == unival
                ]
                y_unival = [
                    row["y"] for i, row in df_clean.iterrows() if row["SMILES"] == unival
                ]

                # check if all response variables have the same value.
                # if true, we keep only one copy of the molecule
                if all_equal(y_unival):
                    print(unival, " has the same response value, we keep only one copy")

                    to_keep = to_keep._append(
                        {"ID": "_".join(idxs), "SMILES": unival, "y": y_unival[0]},
                        ignore_index=True,
                    )

                else:
                    print(unival, " has different response values, we delete all copies")
                # we remove the duplicated molecules
                # if they have different response variable, we remove both molecules
                df_clean = df_clean.drop(df_clean[df_clean.SMILES == unival].index)
                df_clean.reset_index(inplace=True, drop=True)
            # finally, we append the rows with the unique molecules and response variables that we saved before
            df_filtered = df_clean._append(to_keep)
            print("We keep ", to_keep.shape[0], " of the duplicated molecules")


    # %%
    ##############################################################################
    ########################### STEP 5: Check mixtures ###########################
    ##############################################################################

    print("[+] Checking for mixtures")

    mixtures = []


    for smi in df_filtered.SMILES:

        if "." in smi:
            mixtures.append(smi)

    print(mixtures)
    if len(mixtures) > 0:
        print("HERE")
        print("\nYour dataset had {} mixtures".format(len(mixtures)))
        for mixture in mixtures:
            print("\t", mixture)

        df_mixtures = df_filtered[df_filtered.SMILES.isin(mixtures)]

        print("\nThe mixtures with their values will be saved in a csv file")
        print(df_mixtures)
        df_mixtures.to_csv(
            os.path.join(PATH,f"{dataset}-mixtures_for_manual_analysis.csv"),
            sep=";", index=False
        )

        df_filtered_single = df_filtered[~df_filtered.SMILES.isin(mixtures)]
        df_filtered_single.reset_index(inplace=True, drop=True)

    elif len(mixtures) == 0 and len(uniq) > 0:


        mixes = [pos_mix for pos_mix in uniq if "." in pos_mix]
        if len(mixes) > 0:
            print("\tPlease, check duplicates because it contains mixtures.")
            df_filtered_single = df_filtered

        else:
            print("\tCongratulations, your dataset has not mixtures.")
            df_filtered_single = df_filtered


    else:
        print("\tCongratulations, your dataset has not mixtures.")
        df_filtered_single = df_filtered



    print("\nA new file has been generated:\n")

    print(
        "{}.csv: contains the unique molecules, following your instructions".format(
            PATH + dataset
        )
    )
    df_filtered_single.to_csv(os.path.join(PATH,f"{dataset}.csv"), sep=";", index=False)

    print("Your input dataset has {} molecules.".format(initial_shape))
    print("Your output dataset has {} molecules.".format(df_filtered_single.shape[0]))


    print("thanks for using HYGIEIA!")
