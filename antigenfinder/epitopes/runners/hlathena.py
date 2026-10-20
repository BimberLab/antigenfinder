import os
import uuid

import pandas as pd

from antigenfinder.epitopes.alleles import Allele
from antigenfinder.epitopes.runners.base import Predictor, COMMON_COLUMNS


class HlathenaPredictor(Predictor):
    """
    Runs HLAthena's predict script, patched by docker/hlathena/patch_hlathena.sh and installed in the image
    as `hlathena-predict`.
    """
    name = 'hlathena'
    default_executable = 'hlathena-predict'
    env_var = 'ANTIGENFINDER_HLATHENA'
    supported_lengths = range(8, 12)

    def allele_names(self, allele: Allele) -> list[str]:
        name = allele.for_hlathena()
        return [name] if name else []

    def predict(self, peptides: list[str], alleles: list[Allele], workdir: str) -> pd.DataFrame:
        exe = self.require_executable()
        peptides = self.filter_peptides(peptides)

        by_name = self.resolve_alleles(alleles)
        if not by_name or not peptides:
            return self.empty_result()

        rundir = os.path.abspath(os.path.join(workdir, 'hlathena'))
        os.makedirs(rundir, exist_ok=True)
        in_file = os.path.join(rundir, 'peptides.txt')
        with open(in_file, 'w') as f:
            f.write('pep\n' + '\n'.join(peptides) + '\n')

        run_id = 'af-' + uuid.uuid4().hex[:8]
        self._run([exe, '-a', ','.join(by_name.keys()), '-p', in_file, '--rundir', rundir, '--runID', run_id])

        out_file = os.path.join(rundir, '{}-predictions.txt'.format(run_id))
        if not os.path.exists(out_file):
            raise RuntimeError('hlathena did not write {}. Check {}/tmp_*/{}-out.log (rerun with --debug to keep it)'.format(out_file, rundir, run_id))

        return self.parse_output(out_file, by_name)

    @staticmethod
    def parse_output(path: str, allele_map: dict[str, str] | None = None) -> pd.DataFrame:
        allele_map = allele_map or {}
        raw = pd.read_csv(path, sep='\t')
        hla_names = [c[len('MSi_'):] for c in raw.columns if c.startswith('MSi_')]

        frames = []
        for h in hla_names:
            f = pd.DataFrame({
                'peptide': raw['pep'],
                'allele': allele_map.get(h, h),
                'tool': 'hlathena',
                'score': raw['MSi_' + h],
                'percentile_rank': raw.get('prank.MSi_' + h),
                'affinity_nM': None,
                'hlathena_model': raw.get('model_' + h),
            })
            if 'assign.MSi_allele' in raw.columns:
                f['hlathena_assigned'] = raw['assign.MSi_allele'] == h
            frames.append(f)

        if not frames:
            return pd.DataFrame(columns=COMMON_COLUMNS)

        return pd.concat(frames, ignore_index=True)
