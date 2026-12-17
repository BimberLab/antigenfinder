import logging
import os
import tempfile

import pandas as pd

from antigenfinder.epitopes import peptides as pep
from antigenfinder.epitopes.alleles import Allele
from antigenfinder.epitopes.runners import PREDICTORS, PredictorUnavailableError

logger = logging.getLogger(__name__)


def merge_predictions(results: dict[str, pd.DataFrame]) -> pd.DataFrame:
    """
    Outer-join results from each tool on (peptide, allele). Each tool contributes <tool>_score,
    <tool>_percentile_rank and <tool>_affinity_nM, if it provides them.
    """
    merged = None
    for tool, df in results.items():
        if df is None or df.empty:
            continue

        cols = {'score': tool + '_score', 'percentile_rank': tool + '_percentile_rank'}
        if df['affinity_nM'].notna().any():
            cols['affinity_nM'] = tool + '_affinity_nM'

        sub = df[['peptide', 'allele'] + list(cols.keys())].rename(columns=cols)
        sub = sub.drop_duplicates(subset=['peptide', 'allele'])
        merged = sub if merged is None else merged.merge(sub, on=['peptide', 'allele'], how='outer')

    if merged is None:
        return pd.DataFrame(columns=['peptide', 'allele'])

    rank_cols = [c for c in merged.columns if c.endswith('_percentile_rank')]
    merged['min_percentile_rank'] = merged[rank_cols].min(axis=1)
    merged['n_tools_reporting'] = merged[rank_cols].notna().sum(axis=1)

    return merged.sort_values(['allele', 'min_percentile_rank', 'peptide']).reset_index(drop=True)


def predict_epitopes(input_df: pd.DataFrame, alleles: list[Allele], predictors: list[str], output_prefix: str,
                     lengths=pep.DEFAULT_LENGTHS, executables: dict[str, str | None] | None = None,
                     skip_unavailable: bool = False, workdir: str | None = None) -> dict[str, pd.DataFrame]:
    """
    Enumerate peptides from process-vcf output, run each requested predictor, and write:
      <prefix>.peptides.tsv      peptide -> source row mapping
      <prefix>.<tool>.tsv        one file per predictor, long format (peptide x allele)
      <prefix>.merged.tsv        all predictors side by side, joined on (peptide, allele)
    """
    executables = executables or {}
    unknown = [p for p in predictors if p not in PREDICTORS]
    if unknown:
        raise ValueError('Unknown predictor(s): {}. Choose from: {}'.format(', '.join(unknown), ', '.join(PREDICTORS)))

    runners = {name: PREDICTORS[name](executable=executables.get(name)) for name in predictors}

    for name, runner in list(runners.items()):
        if not runner.is_available():
            if skip_unavailable:
                logger.warning('%s is not available and will be skipped', name)
                del runners[name]
            else:
                runner.require_executable()

    if not runners:
        raise PredictorUnavailableError('None of the requested predictors are available')

    peptide_map = pep.enumerate_peptides(input_df, lengths=lengths)
    unique_peptides = list(dict.fromkeys(peptide_map['peptide']))
    print('Unique candidate peptides: {:,}'.format(len(unique_peptides)))

    out_dir = os.path.dirname(os.path.abspath(output_prefix))
    os.makedirs(out_dir, exist_ok=True)
    peptide_map.to_csv(output_prefix + '.peptides.tsv', sep='\t', index=False)

    results = {}
    with tempfile.TemporaryDirectory(prefix='antigenfinder-', dir=workdir) as tmp:
        for name, runner in runners.items():
            print('Running {} on {:,} peptides'.format(name, len(unique_peptides)))
            tool_dir = os.path.join(tmp, name)
            os.makedirs(tool_dir)
            df = runner.predict(unique_peptides, alleles, tool_dir) if unique_peptides else runner.empty_result()
            df.to_csv('{}.{}.tsv'.format(output_prefix, name), sep='\t', index=False)
            results[name] = df

    merged = merge_predictions(results)
    merged.to_csv(output_prefix + '.merged.tsv', sep='\t', index=False)

    return results
