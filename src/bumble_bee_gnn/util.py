'''

'''
import os
import numpy as np
import subprocess
import pandas as pd
from pathlib import Path
from sys import argv
from pprint import pprint
import random
from scipy.stats import pearsonr


def calculate_additive_encoding(vcf_file, out_dir, exp_name):
    """ run plink2 to calculate additive encoding and write output to .raw file

    Args:
        vcf_file: path to the input VCF file.
        out_dir: directory in which the output files are written.
        exp_name: name of the simulation experiment that generated the vcf
    """
    #TODO omit log files
    command = (f"plink2",
               f"--vcf", f"{vcf_file}",
               f"--set-missing-var-ids", "@:#",
               "--export", "A",
               "--out", f"{out_dir}/{exp_name}"
               )

    subprocess.run(command, stdout=subprocess.DEVNULL)

def file_iter(path):
    """ Iterate over the entries in a directory.

    Args:
        path: Path to the directory to scan.

    Yield:
        path to entry
    """
    for entry in os.scandir(path):
        yield entry.path

def load_additive_encoding(exp_name, vcf_dir, ae_out_dir):
    """ compute and load additive encoding SNP for all param sets.

     Args:
        exp_name:
        vcf_dir: directory containing the input vcf files.
        ae_out_dir: dir in which the additive encodings are written and from
            which they are read back.

    Returns:
        dict[str, dict[int, np.ndarray]]: dict with paramsets as keys and snp
        inner dicts with additive encoding stored as value
    """
    param_sets_dict = {}

    # calculate additive encoding for each file
    cur_file = 0
    for i, file in enumerate(file_iter(vcf_dir)):
        file_name = Path(file).name
        if file_name.startswith(exp_name):
            snp_dict = {}
            cur_file += 1
            calculate_additive_encoding(file, ae_out_dir,
                                  f"{exp_name}_"
                                  f"additive_encoding_paramset{cur_file + 1}")

    # additive encoding to inner dict
    curr_param_set_num = 1
    for file in file_iter(ae_out_dir):
        file_name = Path(file).name

        # only select raw files form the current experiment
        if file_name.startswith(exp_name) & file.endswith(".raw"):
            with open(file) as f:
                snp_labels_lst = tuple(f.readline().split()[6:])
                df = pd.read_csv(file, sep=r"\s+")
                for label in snp_labels_lst:
                    key_label = int(label[2:-2])

                    # save additive encoding to snp_dict as array
                    snp_dict[key_label] = df[label].to_numpy()[1:]
                param_sets_dict[f"param_set_{curr_param_set_num}"] = snp_dict
            curr_param_set_num += 1
    return param_sets_dict

def get_windows_split_pos(genome_size, window_size):
    """ calculate window start and end positions

        The remainder that doesn't fill a whole window is trimmed, half from
        the start and half from the end of the genome.

        Args:
            genome_size: total length of the genome
            window_size: length of each window

        Returns:
             list[tuple[int, int]]: list of (start, end) tuples
    """
    n_windows = genome_size // window_size
    # calculate size of excluded genome
    rest = genome_size % window_size
    # equally distributes trimmed position between start and end
    start = rest // 2
    window_pos = []

    # determine start end postion of each window and append to list
    for window in range(n_windows):
        end = start + window_size - 1
        window_pos.append((start, end))
        start = end + 1
    return window_pos

def load_windows(windows_lst, param_sets_dict):
    """Groups SNPs per paramset by windows.

    Args:
        windows_lst:
        param_sets_dict:

    Returns:
        dict[str, dict[str, dict[int, np.ndarray]]]: 3 level nested dict
        paramset[window][snps] with additive encoding as level 3 value
    """
    paramsets_window_dict = {}

    for paramset, snp_dict in param_sets_dict.items():
        # init inner window dict
        paramsets_window_dict[paramset] = {"windows": {}}

        # iterate over window list
        for i, (start, end) in enumerate(windows_lst):

            #label window key
            window_key = f'window_{i + 1}'

            # Init the window dictionary
            paramsets_window_dict[paramset]["windows"][window_key] = {}

            # add snp as key in window dict if it falls within the window
            for pos in snp_dict:
                if start <= pos <= end:
                    paramsets_window_dict[paramset]["windows"][window_key][
                        pos] = snp_dict[pos]

    return paramsets_window_dict

def load_labels(paramset_window_dict, labels_dir, exp_name):
    """ load the labels to the paramset dict, creating an inner dict structure

    Args:
        paramset_window_dict:
        labels_dir:
        exp_name:

    Returns:
        dict[str, dict[str, dict[int, np.ndarray]]]: 3 level nested dict
        paramset[window/label][snps] with window-specific SNP encodings
        stored under "windows" and Ne and standard deviation of colony size
        stored under "labels".
    """
    curr_param_set_num = 1
    for file in file_iter(labels_dir):
        file_name = Path(file).name

        if file_name.startswith(exp_name):
            labels_df = pd.read_csv(file)
            ne = labels_df["Ne"].to_numpy()
            sd_colony = labels_df["sd_colony"].iloc[0]

            param_set = f"param_set_{curr_param_set_num}"

            paramset_window_dict[param_set]["labels"] = {
                "Ne" : ne,
                "sd_colony" : sd_colony
            }

            curr_param_set_num += 1
    return paramset_window_dict


def load_data(vcf_dir, ae_out_dir, labels_dir, exp_name,  genome_size,
              window_size, n_sample_snp):
    """ Load all paramsets and per window snp with additive encoding

    Args:

    Retruns:
        dict[str, dict[str, dict[int, np.ndarray]]]: 3 level nested dict
        paramset[window/label][snps] with window-specific SNP encodings
        stored under "windows" and Ne and standard deviation of colony size
        stored under "labels".
    """
    param_sets_dict = load_additive_encoding(exp_name, vcf_dir, ae_out_dir)

    # sample snps
    for paramset, snp_dict in param_sets_dict.items():
        sampled_keys = random.sample(sorted(snp_dict), n_sample_snp)
        sampled_dict = {}
        for key in sampled_keys:
            sampled_dict[key] = snp_dict[key]
        param_sets_dict[paramset] = sampled_dict

    windows = get_windows_split_pos(genome_size, window_size)
    paramsets_window_dict = load_windows(windows, param_sets_dict)
    paramsets_window_label_dict = load_labels(paramsets_window_dict, labels_dir, exp_name)

    return paramsets_window_label_dict


def compute_edge_features(paramsets_window_dict, k_edge,
                          recombination_rate):
    """ cumputes genetic distance l

    """
    edge_features_dict = {}
    for paramset, window_dict in paramsets_window_dict.items():
        edge_features_dict[paramset] = {}
        for window, snp_dict in window_dict["windows"].items():
            r2_dict = compute_LD_edges(snp_dict, k_edge)

            # Change value to tuple with LD and genetic distance
            edge_features = {
                snp_pair_label: (r2, compute_genetic_distance(snp_pair_label,
                                                              recombination_rate))
                for snp_edges in r2_dict.values()
                for snp_pair_label, r2 in snp_edges.items()
            }

            edge_features_dict[paramset][window] = edge_features
    return edge_features_dict

def compute_LD_edges(snp_dict, k_edge):
    """ Computes edges for each snp and only keeps the top K
    Args:
        snp_dict: dict for one window that stores additive encoding for each snp
        k_edge: number of highest LD pairs to keep as edges

    Return:
        dict[str: float]" dict that stores LD for each snp pair label
    """
    r2_dict = {}

    # loop over each snp par combination
    for snp_a, encoding_a in snp_dict.items():
        top_k = []
        for snp_b, encoding_b in snp_dict.items():

            # skip duplicate pairs
            if snp_a == snp_b:
                continue

            # label snp pair
            snp_pair_label = f'{snp_a}:{snp_b}'

            #compute r2 and load in tuple with snp par label
            r2 = compute_r2(encoding_a, encoding_b)
            top_k.append((snp_pair_label, r2))

            # sort tuples based on the r2 (decending)
            top_k = sorted(top_k, key = lambda snp: snp[1], reverse = True)

            # only keep the top k
            if len(top_k) >= k_edge:
                top_k = top_k[:k_edge]

        r2_dict[snp_a] = {snp_pair_label: r2 for snp_pair_label, r2 in top_k}
    return r2_dict

def compute_r2(ae_snp_a, ae_snp_b):
    """pearsons correlation to compute LD

    pearson correlation performed as described in Gerard (2021)

    Args:
        ae_snp_a: array with additive encoding of one snp (a)
        ae_snp_b: array with additive encoding of one snp (b)

    Return: LD (float)
    """
    r, p_value = pearsonr(ae_snp_a, ae_snp_b)
    ld = float(r**2)
    return ld


def compute_genetic_distance(snp_pair_label, recombination_rate):
    """ use recombination rate and physical disntace to compute genomic distance
    """
    # split the snp pair label to obtain the location of each snp
    loc_snp_a, loc_snp_b = snp_pair_label.split(':')

    # calculate genetic distance and ensure result is positive
    genetic_distance = recombination_rate * abs(int(loc_snp_a) - int(loc_snp_b))
    return genetic_distance


def build_graph():
    """ """


def generate_train_test():
    """ """


def train_iter():
    """ """


def test_iter():
    """ """
