"""
Predict oligomeric state from AlphaFold output based on ipTM scores.
Uses ranked models 1-3, mean ipTM >=0.65 and selected mean pLDDT >=60.
"""

import argparse
import glob
import json
import math
import numpy as np
import re
import tarfile
import os
import tempfile
import shutil
import pickle

MODEL_RANKS = (1, 2, 3)
MIN_MEAN_PLDDT = 60.0

def extract_tar_gz(input_path):
    """Extract tar.gz file to temporary directory."""
    if tarfile.is_tarfile(input_path):
        with tarfile.open(input_path, "r:gz") as tar:
            temp_dir = tempfile.mkdtemp()
            tar.extractall(temp_dir)
            return temp_dir
    else:
        raise ValueError(f"{input_path} is not a valid .tar.gz file")

def detect_prefix(files):
    """Automatically detect the prefix used in the files."""
    pattern = r"(.+?)\.(\d+)_(?:unrelaxed|scores)_rank_\d+"
    prefixes = {}
    
    for file in files:
        basename = os.path.basename(file)
        match = re.search(pattern, basename)
        
        if match:
            prefix = match.group(1)
            prefixes[prefix] = prefixes.get(prefix, 0) + 1
    
    if prefixes:
        most_common_prefix = max(prefixes.items(), key=lambda x: x[1])[0]
        is_consistent = len(prefixes) == 1
        return most_common_prefix, is_consistent, prefixes
    
    return None, False, {}

def determine_subunit_info(files, prefix):
    """Determine available subunit counts and structures."""
    subunit_structures = {}
    
    for file in files:
        basename = os.path.basename(file)
        pattern = rf"^{re.escape(prefix)}\.(\d+)_(?:unrelaxed|scores)_rank_00(\d+)"
        match = re.search(pattern, basename)
        
        if match:
            try:
                subunit_count = int(match.group(1))
                structure_num = int(match.group(2))
                
                if subunit_count not in subunit_structures:
                    subunit_structures[subunit_count] = set()
                
                subunit_structures[subunit_count].add(structure_num)
            except (ValueError, IndexError):
                continue
    
    if not subunit_structures:
        return 0, {}
    
    max_subunits = max(subunit_structures.keys())
    num_structures_dict = {s: max(nums) + 1 for s, nums in subunit_structures.items()}
    
    return max_subunits, num_structures_dict

def extract_model_scores(files, prefix, max_subunits, num_structures_dict):
    """Read ipTM and mean residue pLDDT for ColabFold ranks 1-3 only.

    Keep the rank attached to each record so missing ranks cannot be replaced by
    ranks 4-5. Invalid records are retained as errors for completeness reporting.
    """
    model_scores = {}
    pattern = re.compile(rf"^{re.escape(prefix)}\.(\d+)_scores_rank_(\d+)(?:_|\.json$)")
    ranked_files = {}
    for path in files:
        match = pattern.match(os.path.basename(path))
        if not match or not path.endswith('.json'):
            continue
        subunits, rank = map(int, match.groups())
        if rank not in MODEL_RANKS or subunits not in num_structures_dict:
            continue
        key = (subunits, rank)
        if key in ranked_files:
            raise ValueError(f"Multiple score JSON files for {prefix}, "
                             f"{subunits} subunits, rank {rank:03d}.")
        ranked_files[key] = path

    for subunits in sorted(num_structures_dict):
        if not 2 <= subunits <= max_subunits:
            continue
        records = model_scores[subunits] = {}
        for rank in MODEL_RANKS:
            path = ranked_files.get((subunits, rank))
            if path is None:
                continue
            try:
                with open(path) as handle:
                    data = json.load(handle)
                plddt = np.asarray(data.get('plddt'), dtype=float)
                if (plddt.ndim != 1 or not plddt.size
                        or not np.isfinite(plddt).all()
                        or (plddt < 0).any() or (plddt > 100).any()):
                    raise ValueError("missing or invalid residue pLDDT array")
                records[rank] = {'iptm': data.get('iptm'),
                                 'mean_plddt': float(plddt.mean())}
            except (ValueError, TypeError, OSError, AttributeError) as error:
                records[rank] = {'error': str(error)}
    return model_scores


def validate_prediction_options(threshold, min_structures):
    if not np.isfinite(threshold) or not 0 <= threshold <= 1:
        raise ValueError("ipTM threshold must be finite and between 0 and 1.")
    if min_structures not in MODEL_RANKS:
        raise ValueError("--min-structures must be 1, 2 or 3; only ranks 1-3 are scored.")


def predict_oligomeric_state(model_scores, threshold=0.65, min_structures=3):
    """Select the highest mean ipTM, then apply ipTM and pLDDT criteria.

    model_scores maps subunit counts to rank-keyed records containing 'iptm'
    and 'mean_plddt'. The default requires all of ranks 1, 2 and 3. Explicitly
    lowering min_structures allows fewer consecutive ranks starting at 1;
    this is a nonstandard partial-model analysis, not the manuscript protocol.
    """
    validate_prediction_options(threshold, min_structures)
    subunits_state_dict = {
        1: 'Monomer', 2: '2-mer', 3: '3-mer', 4: '4-mer',
        5: '5-6-mer', 6: '5-6-mer',
        7: '7+-mer', 8: '7+-mer', 9: '7+-mer', 10: '7+-mer',
    }
    means, plddt_means, scores_used, ranks_used, unscored = {}, {}, {}, {}, {}
    for subunits in sorted(model_scores):
        models = model_scores[subunits]
        ranks = sorted(rank for rank in models if rank in MODEL_RANKS)
        if (len(ranks) < min_structures
                or ranks != list(range(1, len(ranks) + 1))):
            unscored[subunits] = (f"need consecutive ranks 1-{min_structures} "
                                  f"(up to 3); found {ranks}")
            continue
        try:
            for rank in ranks:
                record = models[rank]
                if 'error' in record:
                    raise ValueError(f"rank {rank:03d}: {record['error']}")
                for metric, upper in [('iptm', 1), ('mean_plddt', 100)]:
                    value = record.get(metric)
                    if (not isinstance(value, (int, float))
                            or isinstance(value, bool)
                            or not np.isfinite(value) or not 0 <= value <= upper):
                        raise ValueError(f"rank {rank:03d}: missing or invalid {metric}")
        except ValueError as error:
            unscored[subunits] = str(error)
            continue
        scores_used[subunits] = [float(models[rank]['iptm']) for rank in ranks]
        ranks_used[subunits] = ranks
        # Compensated summation preserves the catalogue's means at 0.65 and
        # near ties, without rounding scores or relaxing either threshold.
        means[subunits] = math.fsum(scores_used[subunits]) / len(ranks)
        plddt_means[subunits] = math.fsum(models[rank]['mean_plddt'] for rank in ranks) / len(ranks)

    if not means:
        details = '; '.join(f'{n}-mer: {reason}' for n, reason in unscored.items())
        raise ValueError('No stoichiometry has usable top-ranked ipTM and pLDDT scores. '
                         + details)
    # Numeric iteration order preserves the catalogue's lower-N tie break.
    winner = max(means, key=means.get)
    max_iptm, selected_plddt = means[winner], plddt_means[winner]
    failed = []
    if max_iptm < threshold:
        failed.append('mean ipTM below threshold')
    if selected_plddt < MIN_MEAN_PLDDT:
        failed.append('selected mean pLDDT below 60')
    predicted = 1 if failed else winner
    return {
        'predicted_state': predicted,
        'predicted_state_bin': subunits_state_dict.get(predicted, 'Monomer'),
        'max_iptm': max_iptm,
        'max_iptm_subunits': predicted,
        'top_multimer_subunits': winner,
        'top_multimer_mean_plddt': selected_plddt,
        'confidence_passed': not failed,
        'confidence_reason': '; '.join(failed) if failed else 'passed',
        'all_scores': scores_used,
        'per_subunits_mean_iptm': means,
        'per_subunits_mean_plddt': plddt_means,
        'model_ranks_used': ranks_used,
        'unscored_subunits': unscored,
        'iptm_threshold': threshold,
        'minimum_mean_plddt': MIN_MEAN_PLDDT,
        'minimum_structures': min_structures,
    }


def predict_from_directory(input_path, prefix=None, threshold=0.65, min_structures=3,
                           subunits=None):
    """
    Run the full prediction on a directory of ColabFold outputs for one protein.
    If subunits is given, only those stoichiometries are considered.

    Returns:
        (prefix, results) tuple. Raises ValueError if no usable outputs are found.
    """
    validate_prediction_options(threshold, min_structures)
    files = glob.glob(os.path.join(input_path, '*'))

    if not prefix:
        detected_prefix, is_consistent, prefix_counts = detect_prefix(files)
        if not detected_prefix:
            raise ValueError("Could not auto-detect prefix. Please provide using -p option.")
        if not is_consistent:
            prefixes_info = ', '.join([f"'{p}' ({c} files)" for p, c in prefix_counts.items()])
            print(f"Warning: Multiple prefixes detected: {prefixes_info}")
            print(f"Using most common prefix: '{detected_prefix}'")
        prefix = detected_prefix
    else:
        _, _, prefix_counts = detect_prefix(files)
        if prefix not in prefix_counts:
            raise ValueError(f"Provided prefix '{prefix}' does not match any files.")

    max_subunits, num_structures_dict = determine_subunit_info(files, prefix)
    if max_subunits == 0:
        raise ValueError(f"No valid structure files found matching prefix '{prefix}'.")

    if subunits is not None:
        num_structures_dict = {n: count for n, count in num_structures_dict.items()
                               if n in subunits}
    model_scores = extract_model_scores(files, prefix, max_subunits, num_structures_dict)
    return prefix, predict_oligomeric_state(model_scores, threshold, min_structures)


def format_output(results, prefix):
    """Format prediction results for display."""
    print(f"\n=== Oligomeric State Prediction for {prefix} ===")
    print(f"Predicted State: {results['predicted_state_bin']}")
    print(f"Max mean ipTM: {results['max_iptm']:.3f}")
    print(f"Best subunit count: {results['max_iptm_subunits']}")
    print(f"Selected multimer mean pLDDT: {results['top_multimer_mean_plddt']:.2f}")
    print(f"Confidence: {results['confidence_reason']}")
    
    if results['per_subunits_mean_iptm']:
        print(f"\nMean ipTM by subunit count:")
        for subunit_count, mean_iptm in sorted(results['per_subunits_mean_iptm'].items()):
            print(f"  {subunit_count}-mer: {mean_iptm:.3f}")

def main():
    """Predict oligomeric state from AlphaFold output based on ipTM scores."""
    
    parser = argparse.ArgumentParser(description='Predict oligomeric state from AlphaFold output based on ipTM scores.')
    parser.add_argument('-i', '--input', type=str, required=True,
                        help='Path to the input file or directory containing AlphaFold output')
    parser.add_argument('-o', '--output', type=str,
                        help='Optional output pickle file to save results')
    parser.add_argument('-p', '--prefix', type=str,
                        help='Prefix used in colab output (auto-detected if not provided)')
    parser.add_argument('-t', '--threshold', type=float, default=0.65,
                        help='ipTM threshold for confident prediction (default: 0.65)')
    parser.add_argument('-m', '--min-structures', type=int, default=3, choices=MODEL_RANKS,
                        help='Minimum consecutive ranks starting at 1 (default: 3); '
                             '1 or 2 permits a nonstandard partial-model analysis')
    
    args = parser.parse_args()
    
    try:
        validate_prediction_options(args.threshold, args.min_structures)
    except ValueError as error:
        parser.error(str(error))

    # Validate input path exists
    if not os.path.exists(args.input):
        print(f"Error: Input path '{args.input}' does not exist.")
        return
    
    temp_dir = None
    
    try:
        # Handle tar.gz input
        if args.input.endswith('.tar.gz'):
            temp_dir = extract_tar_gz(args.input)
            input_path = temp_dir
        else:
            input_path = args.input
        
        prefix, results = predict_from_directory(
            input_path, args.prefix, args.threshold, args.min_structures)
        print(f"Using prefix: '{prefix}'")
        print(f"Scored subunit counts: {sorted(results['all_scores'])}")
        for n, reason in sorted(results['unscored_subunits'].items()):
            print(f'Warning: {n}-mer not scored: {reason}')

        # Display results
        format_output(results, prefix)
        
        # Save results if requested
        if args.output:
            with open(args.output, 'wb') as f:
                pickle.dump(results, f)
            print(f"\nResults saved to {args.output}")
    
    except ValueError as e:
        print(f"Error: {e}")
        return 1
    except Exception as e:
        print(f"Unexpected error: {e}")
        return 1
    finally:
        # Clean up temporary directory
        if temp_dir and os.path.exists(temp_dir):
            shutil.rmtree(temp_dir)

if __name__ == '__main__':
    raise SystemExit(main())
