import logging
import shutil
import tempfile
import os

import pandas as pd

from antigenfinder.epitopes.alleles import Allele
from antigenfinder.epitopes.runners.base import Predictor, COMMON_COLUMNS

logger = logging.getLogger(__name__)

# Map netmhcpan columns to our names. Supports both netmhcpan 4.1 and 4.2, which have
# slightly different colnames.
_BLOCK_COLUMNS = {
    'el_score': 'score',
    'el_rank': 'percentile_rank',
    'nm': 'affinity_nM',
    'ba_score': 'netmhcpan_ba_score',
    'ba_rank': 'netmhcpan_ba_rank',
    'core': 'netmhcpan_core',
    'icore': 'netmhcpan_icore',
}


def _normalize(name: str) -> str:
    return name.strip().lower().replace('-', '_')


class NetMhcPanPredictor(Predictor):
    name = 'netmhcpan'
    default_executable = 'netMHCpan'
    env_var = 'ANTIGENFINDER_NETMHCPAN'
    supported_lengths = range(8, 15)

    def allele_names(self, allele: Allele) -> list[str]:
        return allele.netmhcpan_candidates()

    def supported_alleles(self) -> set[str] | None:
        try:
            res = self._run([self.require_executable(), '-listMHC'])
        except RuntimeError:
            logger.warning('netmhcpan: could not list supported alleles; passing all alleles through')
            return None

        return {line.split()[0] for line in res.stdout.splitlines() if line.strip() and not line.startswith('#')}

    def predict(self, peptides: list[str], alleles: list[Allele], workdir: str) -> pd.DataFrame:
        exe = self.require_executable()
        peptides = self.filter_peptides(peptides)

        usable = self.resolve_alleles(alleles)
        if not usable or not peptides:
            return self.empty_result()

        # netMHCpan chokes on long paths, so run it in a short temp directory with relative filenames.
        run_dir = tempfile.mkdtemp(prefix='nmp')
        try:
            with open(os.path.join(run_dir, 'p.txt'), 'w') as f:
                f.write('\n'.join(peptides) + '\n')

            common = ['-a', ','.join(usable.keys()), '-BA', '-xls', '-xlsfile', 'o.xls']
            res = self._run([exe, '-p', '-f', 'p.txt'] + common, cwd=run_dir, env={'TMPDIR': run_dir})

            out_file = os.path.join(run_dir, 'o.xls')
            if not os.path.exists(out_file):
                raise RuntimeError(
                    'netMHCpan produced no output file. Command: {}\nLast output:\n{}'.format(
                        ' '.join([exe, '-p', '-f', 'p.txt'] + common), res.stdout[-2000:]))

            # Keep a copy next to the other per-tool working files 
            kept = os.path.join(workdir, 'netmhcpan.output.xls')
            shutil.copyfile(out_file, kept)
            return self.parse_xls(kept, usable)
        finally:
            shutil.rmtree(run_dir, ignore_errors=True)

    @staticmethod
    def parse_xls(path: str, allele_map: dict[str, str] | None = None) -> pd.DataFrame:
        """
        Parse the tool xls output.
        Line 1 names each allele and line 2 is the header.
        """
        allele_map = allele_map or {}
        with open(path) as f:
            lines = [line.rstrip('\n') for line in f if line.strip() and not line.startswith('#')]

        allele_line = lines[0].split('\t')
        header = [_normalize(h) for h in lines[1].split('\t')]
        rows = [line.split('\t') for line in lines[2:]]

        starts = [(i, name.strip()) for i, name in enumerate(allele_line) if name.strip()]
        end_of_blocks = header.index('ave') if 'ave' in header else len(header)
        pep_idx = header.index('peptide')

        records = []
        for n, (start, allele_name) in enumerate(starts):
            end = starts[n + 1][0] if n + 1 < len(starts) else end_of_blocks
            cols = {header[j]: j for j in range(start, end)}
            for r in rows:
                rec = {'peptide': r[pep_idx], 'allele': allele_map.get(allele_name, allele_name), 'tool': 'netmhcpan'}
                for src, dest in _BLOCK_COLUMNS.items():
                    if src in cols:
                        rec[dest] = r[cols[src]]
                records.append(rec)

        df = pd.DataFrame(records)
        for c in COMMON_COLUMNS:
            if c not in df.columns:
                df[c] = None

        for c in ['score', 'percentile_rank', 'affinity_nM', 'netmhcpan_ba_score', 'netmhcpan_ba_rank']:
            if c in df.columns:
                df[c] = pd.to_numeric(df[c], errors='coerce')

        return df[COMMON_COLUMNS + [c for c in df.columns if c not in COMMON_COLUMNS]]
