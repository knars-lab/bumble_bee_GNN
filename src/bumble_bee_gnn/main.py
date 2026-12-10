#!/usr/bin/env python3
"""
Run DL model

Usage:
    uv run python main.py <experiment_name> <environment>

Arguments:
    experiment_name:
        name of the experiment that corresponds the experiment name used
        in the simulation

    environment:
        The environment in which the scripts are executed: 'local' or 'server'

Example:
    uv run python main.py testV1 local

Output:
    TODO
"""

from util import *
from sys import argv
from pprint import pprint
from nest_tree import tree

PROJECT_ROOT = Path(__file__).resolve().parents[2]


def get_config(environment, project_root):
    simulation_project_root = (project_root.parents[0] /
                               "haplodiploid_forward_simulation")
    if environment == "local":
        vcf_dir =  simulation_project_root / "data" / "test_vcf"
        ae_out_dir = project_root / "data" / "additive_encoding"
        labels_dir =  simulation_project_root / "data" / "labels"

    elif environment == "server":
        #TODO
        print("TODO server")

    else:
        raise ValueError("specify 'local' or 'server' as environment at the"
                         " second command-line argument")

    return vcf_dir, ae_out_dir, labels_dir


def main():
    exp_name = argv[1]
    environment = argv[2]
    genome_size = 19740000
    window_size = 1000000
    n_sample_snp = 50
    k_edge = 2
    recombination_rate = 9e-8

    vcf_dir, ae_out_dir, labels_dir = get_config(environment, PROJECT_ROOT)
    paramsets_window_label_dict = load_data(vcf_dir, ae_out_dir, labels_dir,
                                            exp_name, genome_size, window_size,
                                            n_sample_snp)
    print("\nparamsets_window_label_dict: \n")
    tree(paramsets_window_label_dict["param_set_1"], leaf="none")

    edge_features_dict = compute_edge_features(paramsets_window_label_dict,
                                               k_edge, recombination_rate)
    print("\nedge_features_dict: \n")
    tree(edge_features_dict["param_set_1"], leaf="none")

if __name__ == "__main__":
    main()