"""Summarise saved validation searches without altering the benchmark or raw hits.

Thresholds below are descriptive analysis criteria; they are not trained
or selected using validation performance.
"""
from pathlib import Path
import argparse
import hashlib
import json

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RUN = ROOT / 'manuscript/data/homology'
OUT = ROOT / 'manuscript/generated/homology'
CUTOFF = '2021-09-30'
BASE = 'query target pident nident alnlen qlen tlen qstart qend tstart tend qcov tcov evalue bits'.split()
STRUCT = 'qtmscore ttmscore alntmscore lddt prob'.split()


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1048576), b''):
            h.update(chunk)
    return h.hexdigest()


def fasta_ids(path):
    return {line[1:].split()[0] for line in path.read_text().splitlines() if line.startswith('>')}


def best(frame, columns, ascending):
    return frame.sort_values(['query', *columns, 'target'],
                             ascending=[True, *ascending, True]).drop_duplicates('query')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run-dir', type=Path, default=RUN)
    parser.add_argument('--output', type=Path, default=OUT, help='Default: manuscript/generated/homology')
    args = parser.parse_args()
    run(args.run_dir.resolve(), args.output.resolve())


def run(run_dir, output):
    # Explicit arguments also allow reproduction from a portable data package.
    RUN, OUT = run_dir, output
    queries = pd.read_csv(RUN / 'validation_queries.csv')
    ids = set(queries.phrog)
    reference = fasta_ids(RUN / 'inputs/reference.faa')
    assert len(ids) == len(queries) == 30 and len(reference) == 313
    assert ids == fasta_ids(RUN / 'inputs/validation.faa') and not ids & reference
    dates = pd.read_csv(RUN / 'inputs/pdb_deposition_dates.csv').set_index('pdb').deposition_date
    released = set((RUN / 'inputs/pdb_released_pre_cutoff.txt').read_text().split())
    sources = [RUN / 'validation_queries.csv', RUN / 'inputs/reference.faa',
               RUN / 'inputs/validation.faa', RUN / 'inputs/pdb_deposition_dates.csv',
               RUN / 'inputs/pdb_released_pre_cutoff.txt', RUN / 'preparation.json',
               RUN / 'structural_preparation.json', RUN / 'inputs/pre_cutoff_release_query.json',
               RUN / 'inputs/pre_cutoff_release_entries.json', Path(__file__).resolve()]
    preparation = json.loads((RUN / 'preparation.json').read_text())
    structural_preparation = json.loads((RUN / 'structural_preparation.json').read_text())
    assert preparation['cutoff_exclusive'] == CUTOFF
    frames = {}
    for label in ['reference_sequence', 'pdb_sequence', 'pdb_structure']:
        path = RUN / f'complete_search/{label}_hits.tsv'
        if not path.is_file():
            path = path.with_suffix('.tsv.gz')
        sources.append(path)
        df = pd.read_csv(path, sep='\t', names=BASE + (STRUCT if label == 'pdb_structure' else []))
        assert set(df['query']) <= ids
        assert df.qcov.between(0, 1).all() and df.pident.between(0, 100).all()
        assert df.evalue.ge(0).all() and df[BASE].notna().all().all()
        # MMseqs2 emitted zero nident for every sequence hit despite nonzero
        # pident. Preserve the raw files, omit that unusable field from reports.
        df = df.drop(columns='nident')
        if label.startswith('pdb'):
            df['pdb'] = df.target.str[:4].str.lower()
            df['deposition_date'] = df.pdb.map(dates)
            assert df.deposition_date.notna().all() and df.deposition_date.lt(CUTOFF).all()
            df['released_pre_cutoff'] = df.pdb.isin(released)
        else:
            assert set(df.target) <= reference
        frames[label] = df
    OUT.mkdir(parents=True, exist_ok=True)
    summary = queries.set_index('phrog')
    grids, counts, selected = [], [], []
    for label, original in frames.items():
        structural = label == 'pdb_structure'
        strata = {'deposited_pre_cutoff': original,
                  'released_pre_cutoff': original[original.released_pre_cutoff]} if label.startswith('pdb') else {'reference': original}
        for stratum, df in strata.items():
            tag = f'{label}_{stratum}'
            counts.append(dict(search=label, stratum=stratum, hits=len(df), queries_with_hits=df['query'].nunique(),
                               pdb_entries=df.pdb.nunique() if 'pdb' in df else None))
            score = 'qtmscore' if structural else 'pident'
            for selection, eligible in [
                ('best_evalue', df),
                ('best_score', df),
                ('best_score_significant', df[df.evalue <= 1e-3]),
                ('best_score_significant_qcov80', df[(df.evalue <= 1e-3) & (df.qcov >= .8)])
            ]:
                sort = ['evalue', score, 'bits'] if selection == 'best_evalue' else [score, 'evalue', 'bits']
                order = [True, False, False] if selection == 'best_evalue' else [False, True, False]
                top = best(eligible, sort, order)
                selected.append(top.assign(search=label, stratum=stratum, selection=selection))
                cols = ['target', 'pident', 'alnlen', 'qcov', 'tcov', 'evalue'] + (STRUCT[:3] if structural else [])
                if 'pdb' in top:
                    cols += ['pdb', 'deposition_date', 'released_pre_cutoff']
                summary = summary.join(top.set_index('query')[cols].add_prefix(f'{tag}_{selection}_'))
            for evalue in [1e-3, 1e-5]:
                for coverage in [0, .5, .8]:
                    for threshold in ([0, .5, .6] if structural else [0, 20, 30, 40]):
                        eligible = df[(df.evalue <= evalue) & (df.qcov >= coverage) & (df[score] >= threshold)]
                        passing = set(eligible['query'])
                        grids.append(dict(search=label, stratum=stratum, maximum_evalue=evalue,
                                          minimum_query_coverage=coverage, score=score, minimum_score=threshold,
                                          queries_with_match=len(passing), total_queries=30,
                                          phrogs=';'.join(sorted(passing))))
            criterion = (df.evalue <= 1e-3) & (df.qcov >= .8)
            if structural:
                criterion &= df.qtmscore >= .5
            passing = set(df.loc[criterion, 'query'])
            summary[f'{tag}_meets_match_criteria'] = summary.index.isin(passing)
    summary.to_csv(OUT / 'per_phrog_homology.csv')
    overview = summary[['curated_state_bin', 'sequence_length']].copy()
    for label, prefix, fields in [
        ('reference', 'reference_sequence_reference_best_evalue_', ['target', 'pident', 'qcov', 'evalue']),
        ('pdb_sequence', 'pdb_sequence_deposited_pre_cutoff_best_score_significant_qcov80_',
         ['target', 'pident', 'qcov', 'evalue']),
        ('pdb_structure', 'pdb_structure_deposited_pre_cutoff_best_score_significant_qcov80_',
         ['target', 'pident', 'qcov', 'evalue', 'qtmscore', 'ttmscore'])
    ]:
        for field in fields:
            overview[f'{label}_{field}'] = summary[prefix + field]
    for col in summary:
        if col.endswith('_meets_match_criteria'):
            overview[col] = summary[col]
    overview.to_csv(OUT / 'overview.csv')
    pd.concat(selected, ignore_index=True).to_csv(OUT / 'selected_hits.csv', index=False)
    pd.DataFrame(grids).to_csv(OUT / 'threshold_sensitivity.csv', index=False)
    pd.DataFrame(counts).to_csv(OUT / 'search_counts.csv', index=False)
    nref = int(summary.reference_sequence_reference_meets_match_criteria.sum())
    nseq = int(summary.pdb_sequence_deposited_pre_cutoff_meets_match_criteria.sum())
    nstruct = int(summary.pdb_structure_deposited_pre_cutoff_meets_match_criteria.sum())
    report = f'''Validation homology analysis

All 30 curated validation PHROGs were compared with the 313 reference sequences
and the available PDB sequence/structure databases. Validation/reference ID
overlap is zero.

Sequence searches used MMseqs2 18.8cc5c, exhaustive prefilter mode 2,
alignment-mode 3, reporting E <= 10. Structure searches used Foldseek
10.941cd33, exhaustive search, alignment type 2 and exact TM-score calculation.
Target sequences: {preparation['pre_cutoff_sequences']:,} chains from {preparation['pre_cutoff_entries']:,} entries deposited before
{CUTOFF}. Structure targets: {structural_preparation['pre_cutoff_chains']:,} chains from {structural_preparation['pre_cutoff_entries']:,} pre-cutoff entries.
See preparation.json and structural_preparation.json for database coverage.

Illustrative analysis criteria: E <= 0.001 and query coverage >= 0.8; structural
matches additionally require query-normalised TM-score >= 0.5. These thresholds
describe this analysis and have not been optimised against benchmark performance.

Reference sequence matches: {nref}/30.
Pre-cutoff PDB sequence matches: {nseq}/30.
Pre-cutoff PDB structural matches: {nstruct}/30.

Reference sequence hits with E <= 0.001 at any coverage occur for
{frames['reference_sequence'].query('evalue <= 0.001')['query'].nunique()}/30 PHROGs. The least
reference E-value is {frames['reference_sequence'].evalue.min():.5g}.
The broad E <= 0.001 PDB sequence screen (without coverage filtering) detects
{frames['pdb_sequence'].query('evalue <= 0.001')['query'].nunique()}/30 PHROGs.

Interpretation: the date-based validation split does not demonstrate absence of
similar older structures. No significant reference sequence match was detected
under these search settings; this does not establish absence of remote family
relationships. Structural resemblance of a monomer does not establish its
oligomeric state, nor actual inclusion in AlphaFold's training set. No structural
search against the 313 reference proteins was performed by this workflow.

Both deposition-before-cutoff and the subset released-before-cutoff are
reported. Deposition alone does not imply public availability on that date.
The released subset uses the saved RCSB initial_release_date query plus cached
entry metadata. PDB sequence and structure databases have different coverage;
they are local snapshots, not a reconstruction of all historical PDB contents.
Missing or nonsignificant matches are not evidence of biological independence.
Multiple chains/assemblies from one PDB entry are not independent observations.

overview.csv gives a compact 30-row table. Its reference hit is lowest E-value
without significance/coverage filtering. Its PDB hits have E <= 0.001 and query
coverage >= 0.8, then maximise sequence identity or query TM-score respectively;
the separate match-criteria flags apply the additional structural TM cutoff.
per_phrog_homology.csv retains all 30 queries, including those with no hit.
Its four best-hit selections distinguish highest score from lowest E-value
and apply significance/coverage before selection where specified. Missing
best-hit fields mean no eligible hit in the saved search, not a zero score.
selected_hits.csv gives these selections in long form with target dates.
threshold_sensitivity.csv reports E-value, query coverage, sequence identity
and structural TM-score criteria separately. Identity is in percent; coverage
and TM-scores range from 0 to 1. No minimum target coverage is imposed.

Raw MMseqs2 nident values are zero despite nonzero pident; that unusable column
is omitted from derived tables. Reported pident comes from alignment-mode 3.
Raw outputs are preserved. Thresholds use the precision of saved TSV values.

Technical references:
https://github.com/soedinglab/MMseqs2 (alignment-mode 3 sequence identities)
https://github.com/soedinglab/MMseqs2/issues/979 (zero nident report)
https://github.com/steineggerlab/foldseek/blob/master/README.md (TM-score fields)

This analysis does not modify set membership, thresholds, predictions or the
reported benchmark performance. Regenerate with:
python -B summarize_validation_homology.py --run-dir RUN_DIR --output OUTPUT_DIR
'''
    (OUT / 'summary.txt').write_text(report)
    provenance = dict(cutoff_exclusive=CUTOFF, query_count=30, reference_count=313,
                      reference_validation_overlap=0,
                      input_sha256={(str(p.relative_to(RUN)) if p.is_relative_to(RUN) else 'source/' + p.name): sha(p) for p in sources},
                      output_sha256={p.name: sha(p) for p in OUT.iterdir() if p.is_file() and p.name != 'provenance.json'})
    (OUT / 'provenance.json').write_text(json.dumps(provenance, indent=2) + '\n')
    print(report)


if __name__ == '__main__':
    main()
