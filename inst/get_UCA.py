import argparse
from Bio.Seq import Seq
import json
import logomaker
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from multiprocessing import Pool
import numpy as np
import olga.load_model as load_model
import olga.generation_probability as pgen
import os
import pandas as pd 
import random
import sys

def read_starting_and_ending_points(file_path):
    with open(file_path, 'r') as file:
        content = file.read().strip()
        starting_point, ending_point = map(int, content.split())
    return starting_point, ending_point

def generate_codon_list(codons, starting_germline, starting_point, ending_point, cdr3_only, tree_df):
    if cdr3_only:
        codons_cdr3 = [(i, starting_germline[i:i+3]) for i in range(starting_point, ending_point, 3)]
        positions = [pos for pos, _ in codons_cdr3]
        positions = [
            pos for pos in positions
            if len(tree_df[tree_df['site'] == pos / 3]) > 1
        ]
        new_order = random.sample(positions, len(positions))
    else:
        new_order = random.sample(range(len(codons)), len(codons))
    return new_order

def build_tree_lookup(igphyml_df):
    lookup = {}
    for site, codon, value in zip(igphyml_df['site'], igphyml_df['codon'], igphyml_df['partial_likelihood']):
        value = float(value)
        lookup.setdefault((int(site), codon), value if np.isfinite(value) else -1e6)
    n_sites = int(igphyml_df['site'].max()) + 1
    return lookup, n_sites

def get_new_lhood(proposed_combination, starting_point, ending_point, pgen_model, tree):
    tree_lookup, n_sites = tree
    cdr3 = proposed_combination[starting_point:ending_point]
    new_pgen = pgen_model.compute_nt_CDR3_pgen(cdr3)
    if new_pgen == 0:
        new_pgen = new_pgen + 1e-323
    new_pgen = np.log(new_pgen)
    new_codons = [proposed_combination[i:i+3] for i in range(0, len(proposed_combination), 3)]
    if n_sites > len(new_codons):
        raise ValueError(f"Tree table has {n_sites} codon sites but the germline has only "
                         f"{len(new_codons)} codons; the table and germline don't match.")
    new_tree_likelihood = sum(tree_lookup.get((i, new_codons[i]), -1e6) for i in range(n_sites))
    new_lhood = new_pgen + new_tree_likelihood
    lhood_vector = [new_pgen, new_tree_likelihood, new_lhood]
    return lhood_vector

def translate_to_amino_acid(codon):
    return str(Seq(codon).translate())

def process_option(new_codon, codon, current_germline, starting_point, ending_point, tree, pgen_model):
    testing_germline = current_germline[:codon] + new_codon + current_germline[codon+3:]
    new_lhoods = get_new_lhood(testing_germline, starting_point, ending_point, pgen_model, tree)
    temp_data = {
            'site': codon//3,
            'codon': new_codon,
            'joint_log_likelihood': new_lhoods[2],
            'tree_log_likelihood': new_lhoods[1],
            'pgen_log_likelihood': new_lhoods[0],
            }
    return testing_germline, new_lhoods, temp_data

def process_option_wrapper(args):
    return process_option(*args)

def process_nt_option(base, codons, codon_numbers, codon_group_index, site_codon_indx, current_germline, starting_point, ending_point,
                      tree, pgen_model):
    codon_list = list(codons[codon_group_index])
    codon_list[site_codon_indx] = base
    test_codon = ''.join(codon_list)
    if test_codon in ["TAA", "TAG", "TGA"]:
        return None, None, None
    seq_list = list(current_germline)
    for idx, b in zip(codon_numbers[codon_group_index], test_codon):
        seq_list[idx-1] = b
    testing_germline = ''.join(seq_list)
    new_lhoods = get_new_lhood(testing_germline, starting_point, ending_point, pgen_model, tree)
    temp_data = {
            'site': (max(codon_numbers[codon_group_index]) // 3) - 1,
            'nt_site': codon_numbers[codon_group_index][site_codon_indx],
            'codon': test_codon,
            'nt': base,
            'joint_log_likelihood': new_lhoods[2],
            'tree_log_likelihood': new_lhoods[1],
            'pgen_log_likelihood': new_lhoods[0],  
            }
    return testing_germline, new_lhoods, temp_data

def get_updated_germline(starting_germline, igphyml_df, pgen_model, starting_point, ending_point, cdr3_only=True, max_iter=100, nproc = 1, quiet = 0):
    current_codons = [starting_germline[i:i+3] for i in range(0, len(starting_germline), 3)]
    current_germline = starting_germline
    starting_site = starting_point//3
    ending_site = ending_point//3 - 1
    starting_options = igphyml_df[igphyml_df["site"] == starting_site]
    starting_options = starting_options[starting_options['codon'].apply(translate_to_amino_acid) == 'C']
    ending_options = igphyml_df[igphyml_df["site"] == ending_site]
    ending_options = ending_options[ending_options['codon'].apply(translate_to_amino_acid).isin(['W', 'F'])]
    filtered_igphyml_df = igphyml_df[~igphyml_df['site'].isin([starting_site, ending_site])]
    igphyml_df_new = pd.concat([filtered_igphyml_df, starting_options, ending_options])
    igphyml_df_new = igphyml_df_new.sort_values(by='site', ascending=True)
    tree = build_tree_lookup(igphyml_df_new)
    current_lhoods = get_new_lhood(current_germline, starting_point, ending_point, pgen_model, tree)
    still_improving = True
    tested_combinations = []
    tested_lhoods_pgen = []
    tested_lhoods_tree = []
    tested_lhoods_combo = []
    tested_iterations = []
    iteration = 0

    iteration_df = pd.DataFrame(columns=['site', 'codon', 'joint_log_likelihood', 'tree_log_likelihood',
                                         'pgen_log_likelihood', 'relative_likelihood'])

    pool = Pool(nproc) if nproc > 1 else None
    try:
        while still_improving and iteration < max_iter:
            still_improving = False
            codon_list = generate_codon_list(current_codons, current_germline, starting_point, ending_point, cdr3_only, igphyml_df_new)
            # No variable CDR3 sites — nothing to optimise, return starting germline unchanged.
            if len(codon_list) == 0:
                if quiet > 0:
                    print("No variable CDR3 sites found (all positions have only 1 codon option). "
                          "Returning starting germline unchanged.")
                break
            iteration += 1
            iteration_data = []
            for codon in codon_list:
                options = igphyml_df_new.loc[igphyml_df_new["site"] == codon/3, "codon"]
                tasks = [(new_codon, codon, current_germline, starting_point, ending_point, tree, pgen_model)
                         for new_codon in options]
                if pool is not None:
                    results = pool.map(process_option_wrapper, tasks)
                else:
                    results = [process_option(*task) for task in tasks]
                results_array = np.array([result[1] for result in results])
                lhood_index = 2
                best_index = np.argmax(results_array[:, lhood_index])
                tested_combinations.append(results[best_index][0])
                tested_lhoods_pgen.append(results[best_index][1][0])
                tested_lhoods_tree.append(results[best_index][1][1])
                tested_lhoods_combo.append(results[best_index][1][2])
                tested_iterations.append(f"{iteration}_{codon_list.index(codon)}")
                if results_array[best_index][lhood_index] > current_lhoods[lhood_index]:
                    current_lhoods = list(results_array[best_index])
                    current_germline = results[best_index][0]
                    still_improving = True

                iteration_data.extend(result[2] for result in results)

            iteration_df = pd.DataFrame(iteration_data)
            iteration_df['site'] = iteration_df['site'].astype(int)
            iteration_df = iteration_df.sort_values(by=['site', 'codon'], ascending=[True, True])
            iteration_df['relative_likelihood'] = iteration_df.groupby('site')['joint_log_likelihood'].transform(
                lambda x: np.exp(x - np.logaddexp.reduce(x))
            )
    finally:
        if pool is not None:
            pool.close()
            pool.join()

    data = {
        'germline': tested_combinations,
        'pgen_lhood': tested_lhoods_pgen,
        'tree_lhood': tested_lhoods_tree,
        'combo_lhood': tested_lhoods_combo,
        'iteration': tested_iterations,
        }    
    data = pd.DataFrame(data)
    return current_germline, current_lhoods, data, iteration_df

def get_updated_germline_nt(starting_germline, igphyml_df, pgen_model, starting_point, ending_point, max_iter=100):
    current_germline = starting_germline
    starting_site = starting_point//3
    ending_site = ending_point//3 - 1
    starting_options = igphyml_df[igphyml_df["site"] == starting_site]
    starting_options = starting_options[starting_options['codon'].apply(translate_to_amino_acid) == 'C']
    ending_options = igphyml_df[igphyml_df["site"] == ending_site]
    ending_options = ending_options[ending_options['codon'].apply(translate_to_amino_acid).isin(['W', 'F'])]
    filtered_igphyml_df = igphyml_df[~igphyml_df['site'].isin([starting_site, ending_site])]
    igphyml_df_new = pd.concat([filtered_igphyml_df, starting_options, ending_options])
    igphyml_df_new = igphyml_df_new.sort_values(by='site', ascending=True)
    tree = build_tree_lookup(igphyml_df_new)
    current_lhoods = get_new_lhood(current_germline, starting_point, ending_point, pgen_model, tree)
    still_improving = True
    tested_combinations = []
    tested_lhoods_pgen = []
    tested_lhoods_tree = []
    tested_lhoods_combo = []
    tested_iterations = []
    iteration = 0

    iteration_df = pd.DataFrame(columns=['site', 'nt_site', 'codon', 'nt', 'joint_log_likelihood',
                                         'tree_log_likelihood', 'pgen_log_likelihood', 'relative_likelihood'])

    junction_sites = list(range(starting_point + 1, ending_point + 1))
    junction_site_groups = [junction_sites[i:i+3] for i in range(0, len(junction_sites), 3)]
    positions = [max(group) // 3 - 1 for group in junction_site_groups]
    positions = [
        pos for pos in positions
        if len(igphyml_df_new[igphyml_df_new['site'] == pos]) > 1
    ]
    positions = [
        group for group in junction_site_groups
        if (max(group) // 3 - 1) in positions
    ]
    junction_sites = [site for group in positions for site in group]

    while still_improving and iteration < max_iter:
        still_improving = False
        codon_numbers = [list(range(i, min(i+3, len(current_germline)+1))) for i in range(1, len(current_germline)+1, 3)]
        iteration += 1
        iteration_data = []
        random_junction_sites = random.sample(junction_sites, len(junction_sites))
        
        for i in random_junction_sites:
            current_codons = [current_germline[j:j+3] for j in range(0, len(current_germline), 3)]
            codon_group_index = next(idx for idx, group in enumerate(codon_numbers) if i in group)
            site_codon_indx = codon_numbers[codon_group_index].index(i)
            testing_bases = ['A', 'C', 'G', 'T']
            results = []
            for base in testing_bases:
                result = process_nt_option(base, current_codons, codon_numbers, codon_group_index, site_codon_indx,
                                           current_germline, starting_point, ending_point, tree, pgen_model)
                if result[0] is not None:
                    results.append(result)

            if not results:
                continue
            results_array = np.array([result[1] for result in results], dtype=float)
            lhood_index = 2
            best_index = np.argmax(results_array[:, lhood_index])
            tested_combinations.append(results[best_index][0])
            tested_lhoods_pgen.append(results[best_index][1][0])
            tested_lhoods_tree.append(results[best_index][1][1])
            tested_lhoods_combo.append(results[best_index][1][2])
            best_base = results[best_index][2]['nt']
            tested_iterations.append(f"{iteration}_{testing_bases.index(best_base)}")
            if results_array[best_index][lhood_index] > current_lhoods[lhood_index]:
                current_lhoods = list(results_array[best_index])
                current_germline = results[best_index][0]
                still_improving = True

            iteration_data.extend(result[2] for result in results)

        # no variable junction sites: keep the empty, column-named iteration_df from above
        if iteration_data:
            iteration_df = pd.DataFrame(iteration_data)
            iteration_df['site'] = iteration_df['site'].astype(int)
            iteration_df['nt_site'] = iteration_df['nt_site'].astype(int)
            
            iteration_df = iteration_df.drop_duplicates(subset=['site', 'codon'], keep='last')
            iteration_df = iteration_df.sort_values(by=['site', 'codon'], ascending=[True, True])

            iteration_df['relative_likelihood'] = (iteration_df.groupby('site')['joint_log_likelihood'].transform(
                lambda x: np.exp(x - np.logaddexp.reduce(x))))

    data = {
    'germline': tested_combinations,
    'pgen_lhood': tested_lhoods_pgen,
    'tree_lhood': tested_lhoods_tree,
    'combo_lhood': tested_lhoods_combo,
    'iteration': tested_iterations,
    }
    data = pd.DataFrame(data)
    return current_germline, current_lhoods, data, iteration_df

def process_row(row):
    directory = row['directory']
    id = row['id']
    quiet = row['quiet']
    model_folder = row['model_folder']
    model_folder_igk = row['model_folder_igk']
    model_folder_igl = row['model_folder_igl']
    
    clone_number = row['clone_ids']
    base_string = directory + "/" + id + "_" + clone_number
    if quiet > 0:
        print("\nRunning on clone", clone_number, "with locus", row['chains'], "saved at", base_string)

    os.makedirs(base_string, exist_ok=True)
    chain = row['chains']

    table_path = row['tree_table']    
    igphyml_df = pd.read_csv(table_path, sep = "\t", header = None)
    igphyml_df.columns = ["site", "codon", "partial_likelihood", "log_likelihood_site", 
                          "upper_partial_log_likelihood", "upper_partial_likelihood", "equilibrium"]
    igphyml_df['site'] = igphyml_df['site'].astype(int)
    igphyml_df['partial_likelihood'] = igphyml_df['partial_likelihood'].replace(
        [np.inf, -np.inf], np.nan).fillna(-1e6)
    igphyml_df['equilibrium'] = igphyml_df['equilibrium'].clip(lower=1e-300)
    igphyml_df['value'] = igphyml_df['partial_likelihood'] + np.log(igphyml_df['equilibrium'])
    germline_string = row['starting_germline']
    junction_string = row['junction_locations']
    starting_point, ending_point = read_starting_and_ending_points(junction_string)
    with open(germline_string, "r") as f:
        starting_germline = f.read().strip()
    starting_cdr3 = starting_germline[starting_point:ending_point]
    v_gene = starting_germline[0:starting_point]
    j_gene = starting_germline[ending_point:len(starting_germline)]
    if "N" in v_gene or "N" in j_gene or "N" in starting_cdr3:
        if quiet > 0:
            print("N starting sequence")
        codons = [starting_germline[i:i+3] for i in range(0, len(starting_germline), 3)]
        indices_with_N = [index for index, value in enumerate(codons) if 'N' in value and not (len(v_gene) // 3 + 1 <= index <= len(codons) - len(j_gene) // 3  - 1)]
        new_rows = []
        for index in indices_with_N:
            sub = igphyml_df[igphyml_df['site'] == index]
            sub = sub[sub['codon'].str.fullmatch(codons[index].replace("N", "."))]
            site_lhood = np.logaddexp.reduce(sub['value']) if not sub.empty else -1e6
            new_rows.append({'site': index, 'codon': codons[index], 'partial_likelihood': site_lhood})
        igphyml_df = pd.concat([igphyml_df, pd.DataFrame(new_rows)], ignore_index=True)
        igphyml_df = igphyml_df.sort_values(by='site', ascending=True)
        # Ns in the CDR3: replace with C and rebuild by position
        starting_germline = v_gene + starting_cdr3.replace("N", "C") + j_gene

    if chain == "IGH":
        pass  # model_folder is already the heavy-chain folder
    elif chain == "IGK":
        model_folder = model_folder_igk
    elif chain == "IGL":
        model_folder = model_folder_igl
    else:
        raise ValueError(f"Invalid chain type '{chain}'. Please use IGH, IGK, or IGL.")

    params_file_name = model_folder + '/model_params.txt'
    marginals_file_name = model_folder + '/model_marginals.txt'
    V_anchor_pos_file = model_folder + '/V_gene_CDR3_anchors.csv'
    J_anchor_pos_file = model_folder + '/J_gene_CDR3_anchors.csv'

    if chain == "IGH":
        genomic_data = load_model.GenomicDataVDJ()
        genomic_data.load_igor_genomic_data(params_file_name, V_anchor_pos_file, J_anchor_pos_file)
        generative_model = load_model.GenerativeModelVDJ()
        generative_model.load_and_process_igor_model(marginals_file_name)
        pgen_model = pgen.GenerationProbabilityVDJ(generative_model, genomic_data)
    else:
        genomic_data = load_model.GenomicDataVJ()
        genomic_data.load_igor_genomic_data(params_file_name, V_anchor_pos_file, J_anchor_pos_file)
        generative_model = load_model.GenerativeModelVJ()
        generative_model.load_and_process_igor_model(marginals_file_name)
        pgen_model = pgen.GenerationProbabilityVJ(generative_model, genomic_data)
    
    values = get_updated_germline_nt(starting_germline, igphyml_df, pgen_model,
                                     starting_point, ending_point,
                                     max_iter=int(row["max_iters"]))

    new_germline = values[0]
    new_lhoods = values[1]
    data = values[2]
    iteration_df = values[3]
    if not iteration_df.empty:
        iteration_df['site'] = iteration_df['site'].astype(int)
        iteration_df['nt_site'] = iteration_df['nt_site'].astype(int)
    junction_sites_full = list(range(starting_point + 1, ending_point + 1))
    junction_site_groups = [junction_sites_full[i:i+3] for i in range(0, len(junction_sites_full), 3)]

    tested_sites = iteration_df['nt_site'].tolist()
    only_in_positions_set = sorted(set(junction_sites_full) - set(tested_sites))

    rows = []
    for s in only_in_positions_set:
        codon_group_index = next(idx for idx, group in enumerate(junction_site_groups) if s in group)
        max_value_in_group = max(junction_site_groups[codon_group_index])
        site_val = max_value_in_group // 3 - 1
        codon_val = new_germline[3*site_val:3*site_val + 3]
        position_in_group = junction_site_groups[codon_group_index].index(s)
        nt_val = codon_val[position_in_group]

        rows.append({
        'site': int(site_val),
        'nt_site': int(s),
        'codon': codon_val,
        'nt': nt_val,
        'joint_log_likelihood': np.nan,
        'tree_log_likelihood': np.nan,
        'pgen_log_likelihood': np.nan,
        'relative_likelihood': 1/3
        })
        
    skipped_sites_df = pd.DataFrame(rows)
    iteration_df = pd.concat([iteration_df, skipped_sites_df], ignore_index=True)
    iteration_df = iteration_df.sort_values(by=['site', 'codon'], ascending=[True, True])
    iteration_df['amino_acid'] = iteration_df['codon'].apply(translate_to_amino_acid)
    iteration_df['uca_codon'] = iteration_df.groupby('site')['relative_likelihood'].transform(
        lambda x: x == x.max())
    logo_df = iteration_df.groupby(['site', 'amino_acid'], as_index=False).agg({
        'relative_likelihood': 'sum'  # Sum relative likelihoods for duplicates
    })
    pwm = logo_df.pivot(index='site', columns='amino_acid', values='relative_likelihood').fillna(0).infer_objects()
    plt.figure(figsize=(max(10, pwm.shape[0]), 4))
    logo = logomaker.Logo(pwm, color_scheme='chemistry')
    logo.style_spines(visible=False)
    logo.style_spines(spines=['left', 'bottom'], visible=True)
    logo.ax.set_ylabel('Relative Likelihood')
    logo.ax.set_xlabel('Codon Site')
    plt.title('Amino Acid Logo Plot Based on Relative Likelihoods')
    try:
        if chain == "IGH":
            with open(base_string + "/UCA.txt", "w") as f:
                f.write(new_germline + "\n")
            with open(base_string + "/UCA_lhoods.txt", "w") as f:
                f.write(str([float(x) for x in new_lhoods]) + "\n")
            data.to_csv(base_string + "/UCA_data.csv", index=False)
            iteration_df.to_csv(base_string + "/recombination_stats.csv", index=False)
            pwm.to_csv(base_string + "/logo_plot_pwm.csv", index=False)
            plt.savefig(base_string + "/amino_acid_logo_plot.png", dpi=300, bbox_inches='tight')
        else:
            with open(base_string + "/UCA_light.txt", "w") as f:
                f.write(new_germline + "\n")
            with open(base_string + "/UCA_lhoods_light.txt", "w") as f:
                f.write(str([float(x) for x in new_lhoods]) + "\n")
            data.to_csv(base_string + "/UCA_data_light.csv", index=False)
            iteration_df.to_csv(base_string + "/recombination_stats_light.csv", index=False)
            pwm.to_csv(base_string + "/logo_plot_pwm_light.csv", index=False)
            plt.savefig(base_string + "/amino_acid_logo_plot_light.png", dpi=300, bbox_inches='tight')
        plt.close('all')
    except Exception as e:
        raise RuntimeError(
            f"Error writing output files for clone {clone_number} ({chain}) to {base_string}: {e}"
        ) from e


if __name__ == '__main__':
    # Initialize the argument parser
    parser = argparse.ArgumentParser(description='Process UCA arguments.')
    parser.add_argument('--args_json', required=True, help='Path to JSON file with all arguments')
    args = parser.parse_args()

    with open(args.args_json) as f:
        params = json.load(f)

    if int(params.get("quiet", 0)) > 0:
        print("Arguments: ", params)

    clone_ids_list = params.get("clone_ids", "").split(',')
    starting_germlines_list = params.get("starting_germlines", "").split(',')
    junction_locations_list = params.get("junction_locations", "").split(',')
    tree_table_list = params.get("tree_tables", "").split(',')
    chains_list = params.get("chains", "").split(',')

    valid_chains = {"IGH": "model_folder", "IGK": "model_folder_igk", "IGL": "model_folder_igl"}
    bad_chains = sorted(set(chains_list) - set(valid_chains))
    if bad_chains:
        sys.exit(f"Invalid chain type(s): {', '.join(bad_chains)}. Please use IGH, IGK, or IGL.")
    for chain in set(chains_list):
        folder = params.get(valid_chains[chain], "")
        if folder in ("", "NULL") or not os.path.isdir(folder):
            sys.exit(f"No OLGA model folder for {chain} chains (got '{folder}').")
        
    if params.get("search", "") == "codon":
        index_table = pd.DataFrame({
            'clone_ids': clone_ids_list,
            'starting_germline': starting_germlines_list,
            'junction_locations': junction_locations_list,
            'tree_table': tree_table_list,
            'chains': chains_list
        })
        for _, row in index_table.iterrows():
            clone_number = row['clone_ids']
            base_string = params.get("directory", "") + "/" + params.get("id", "") + "_" + clone_number
            if int(params.get("quiet", 0)) > 0:
                print("\nRunning on clone", clone_number, "with locus", row['chains'], "saved at", base_string)

            os.makedirs(base_string, exist_ok=True)
            chain = row['chains']

            table_path = row['tree_table']
            igphyml_df = pd.read_csv(table_path, sep = "\t", header = None)
            igphyml_df.columns = ["site", "codon", "partial_likelihood", "log_likelihood_site",
                                  "upper_partial_log_likelihood", "upper_partial_likelihood", "equilibrium"]
            igphyml_df['site'] = igphyml_df['site'].astype(int)
            igphyml_df['partial_likelihood'] = igphyml_df['partial_likelihood'].replace(
                [np.inf, -np.inf], np.nan).fillna(-1e6)
            igphyml_df['equilibrium'] = igphyml_df['equilibrium'].clip(lower=1e-300)
            igphyml_df['value'] = igphyml_df['partial_likelihood'] + np.log(igphyml_df['equilibrium'])
            germline_string = row['starting_germline']
            junction_string = row['junction_locations']
            starting_point, ending_point = read_starting_and_ending_points(junction_string)
            with open(germline_string, "r") as f:
                starting_germline = f.read().strip()
            starting_cdr3 = starting_germline[starting_point:ending_point]

            v_gene = starting_germline[0:starting_point]
            j_gene = starting_germline[ending_point:len(starting_germline)]
            if "N" in starting_germline:
                if int(params.get("quiet", 0)) > 0:
                    print("N in starting germline -- marginalising V/J N codons")
                
                codons = [starting_germline[i:i+3] for i in range(0, len(starting_germline), 3)]
                indices_with_N = [index for index, value in enumerate(codons) if 'N' in value and not (len(v_gene) // 3 + 1 <= index <= len(codons) - len(j_gene) // 3  - 1)]
                new_rows = []
                for index in indices_with_N:
                    sub = igphyml_df[igphyml_df['site'] == index]
                    sub = sub[sub['codon'].str.fullmatch(codons[index].replace("N", "."))]
                    site_lhood = np.logaddexp.reduce(sub['value']) if not sub.empty else -1e6
                    new_rows.append({'site': index, 'codon': codons[index], 'partial_likelihood': site_lhood})
                igphyml_df = pd.concat([igphyml_df, pd.DataFrame(new_rows)], ignore_index=True)
                igphyml_df = igphyml_df.sort_values(by='site', ascending=True)
                # Ns in the CDR3: replace with C and rebuild by position (not by splitting on the V/J sequences)
                starting_germline = v_gene + starting_cdr3.replace("N", "C") + j_gene

            if chain == "IGH":
                model_folder = params.get("model_folder", "")
            elif chain == "IGK":
                model_folder = params.get("model_folder_igk", "")
            elif chain == "IGL":
                model_folder = params.get("model_folder_igl", "")
            else:
                raise ValueError(f"Invalid chain type '{chain}'. Please use IGH, IGK, or IGL.")

            params_file_name = model_folder + '/model_params.txt'
            marginals_file_name = model_folder + '/model_marginals.txt'
            V_anchor_pos_file = model_folder + '/V_gene_CDR3_anchors.csv'
            J_anchor_pos_file = model_folder + '/J_gene_CDR3_anchors.csv'

            if chain == "IGH":
                genomic_data = load_model.GenomicDataVDJ()
                genomic_data.load_igor_genomic_data(params_file_name, V_anchor_pos_file, J_anchor_pos_file)
                generative_model = load_model.GenerativeModelVDJ()
                generative_model.load_and_process_igor_model(marginals_file_name)
                pgen_model = pgen.GenerationProbabilityVDJ(generative_model, genomic_data)
            else:
                genomic_data = load_model.GenomicDataVJ()
                genomic_data.load_igor_genomic_data(params_file_name, V_anchor_pos_file, J_anchor_pos_file)
                generative_model = load_model.GenerativeModelVJ()
                generative_model.load_and_process_igor_model(marginals_file_name)
                pgen_model = pgen.GenerationProbabilityVJ(generative_model, genomic_data)

            values = get_updated_germline(starting_germline, igphyml_df, pgen_model, starting_point, ending_point,
                                          cdr3_only=True, max_iter=int(params.get("max_iters", 100)),
                                          nproc=int(params.get("nproc", 1)), quiet=int(params.get("quiet", 0)))

            new_germline = values[0]
            new_lhoods = values[1]
            data = values[2]
            iteration_df = values[3]
            iteration_df['site'] = iteration_df['site'].astype(int)

            # check for skipped sites for the logo plot
            codons_cdr3 = [(i, starting_germline[i:i+3]) for i in range(starting_point, ending_point, 3)]
            positions = [pos for pos, _ in codons_cdr3]
            positions = [p // 3 for p in positions]
            
            if iteration_df.empty or 'site' not in iteration_df.columns:
                sites = []
            else:
                sites = iteration_df['site'].tolist()
            only_in_positions_set = sorted(set(positions) - set(sites))
            rows = []
            for s in only_in_positions_set:
                codon_val = new_germline[3*s:3*s + 3]
                rows.append({
                    'site': int(s),
                    'codon': codon_val,
                    'joint_log_likelihood': np.nan,
                    'tree_log_likelihood': np.nan,
                    'pgen_log_likelihood': np.nan,
                    'relative_likelihood': 1
                })
            skipped_sites_df = pd.DataFrame(rows)
            iteration_df = pd.concat([skipped_sites_df, iteration_df], ignore_index=True)
            iteration_df = iteration_df.sort_values(by=['site', 'codon'], ascending=[True, True])
            

            # make the logo plot
            iteration_df['amino_acid'] = iteration_df['codon'].apply(translate_to_amino_acid)
            logo_df = iteration_df.groupby(['site', 'amino_acid'], as_index=False).agg({
                'relative_likelihood': 'sum'  # Sum relative likelihoods for duplicates
            })
            pwm = logo_df.pivot(index='site', columns='amino_acid', values='relative_likelihood').fillna(0).infer_objects()

            plt.figure(figsize=(max(10, pwm.shape[0]), 4))
            logo = logomaker.Logo(pwm, color_scheme='chemistry')
            logo.style_spines(visible=False)
            logo.style_spines(spines=['left', 'bottom'], visible=True)
            logo.ax.set_ylabel('Relative Likelihood')
            logo.ax.set_xlabel('Codon Site')
            plt.title('Amino Acid Logo Plot Based on Relative Likelihoods')

            try:
                if chain == "IGH":
                    with open(base_string + "/UCA.txt", "w") as f:
                        f.write(new_germline + "\n")
                    with open(base_string + "/UCA_lhoods.txt", "w") as f:
                        f.write(str([float(x) for x in new_lhoods]) + "\n")
                    data.to_csv(base_string + "/UCA_data.csv", index=False)
                    iteration_df.to_csv(base_string + "/recombination_stats.csv", index=False)
                    pwm.to_csv(base_string + "/logo_plot_pwm.csv", index=False)
                    plt.savefig(base_string + "/amino_acid_logo_plot.png", dpi=300, bbox_inches='tight')
                else:
                    with open(base_string + "/UCA_light.txt", "w") as f:
                        f.write(new_germline + "\n")
                    with open(base_string + "/UCA_lhoods_light.txt", "w") as f:
                        f.write(str([float(x) for x in new_lhoods]) + "\n")
                    data.to_csv(base_string + "/UCA_data_light.csv", index=False)
                    iteration_df.to_csv(base_string + "/recombination_stats_light.csv", index=False)
                    pwm.to_csv(base_string + "/logo_plot_pwm_light.csv", index=False)
                    plt.savefig(base_string + "/amino_acid_logo_plot_light.png", dpi=300, bbox_inches='tight')
                plt.close('all')
            except Exception as e:
                raise RuntimeError(
                    f"Error writing output files for clone {clone_number} ({chain}) to {base_string}: {e}"
                ) from e
    elif params.get("search", "") == "nt":
        index_table = pd.DataFrame({
            'clone_ids': clone_ids_list,
            'starting_germline': starting_germlines_list,
            'junction_locations': junction_locations_list,
            'tree_table': tree_table_list,
            'chains': chains_list,
            'directory': params.get("directory", ""),
            'id': params.get("id", ""),
            'max_iters': params.get("max_iters", 100),
            'quiet': int(params.get("quiet", 0)),
            'model_folder': params.get("model_folder", ""),
            'model_folder_igk': params.get("model_folder_igk", ""),
            'model_folder_igl': params.get("model_folder_igl", "")
        })

        rows = [row.to_dict() for _, row in index_table.iterrows()]
        nproc = int(params.get("nproc", 1))

        if nproc > 1:
            with Pool(processes=nproc) as pool:
                pool.map(process_row, rows)
        else:
            for row in rows:
                process_row(row)
    else:
        sys.exit(f"Unknown search '{params.get('search', '')}'. Please use codon or nt.")