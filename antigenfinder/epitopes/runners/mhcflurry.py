import os

import pandas as pd

from antigenfinder.epitopes.alleles import Allele
from antigenfinder.epitopes.runners.base import Predictor, COMMON_COLUMNS


class MhcflurryPredictor(Predictor):
    name = 'mhcflurry'
    default_executable = 'mhcflurry-predict'
    env_var = 'ANTIGENFINDER_MHCFLURRY'
    supported_lengths = range(5, 16)

    def allele_names(self, allele: Allele) -> list[str]:
        return [allele.for_mhcflurry()]

    def supported_alleles(self) -> set[str]:
        # mhcflurry-predict aborts the whole run on any unsupported allele, so alleles are filtered first.
        res = self._run([self.require_executable(), '--list-supported-alleles'])
        return {line.strip() for line in res.stdout.splitlines() if line.strip()}

    def predict(self, peptides: list[str], alleles: list[Allele], workdir: str) -> pd.DataFrame:
        exe = self.require_executable()
        peptides = self.filter_peptides(peptides)

        by_name = self.resolve_alleles(alleles)
        if not by_name or not peptides:
            return self.empty_result()

        in_file = os.path.join(workdir, 'mhcflurry.input.csv')
        out_file = os.path.join(workdir, 'mhcflurry.output.csv')
        pd.DataFrame(
            [(tool_name, p) for tool_name in by_name for p in peptides],
            columns=['allele', 'peptide']
        ).to_csv(in_file, index=False)

        self._run([exe, in_file, '--out', out_file])

        return self.parse_output(out_file, by_name)

    @staticmethod
    def parse_output(path: str, allele_map: dict[str, str] | None = None) -> pd.DataFrame:
        raw = pd.read_csv(path)
        allele_map = allele_map or {}
        ret = pd.DataFrame({
            'peptide': raw['peptide'],
            'allele': raw['allele'].map(lambda x: allele_map.get(x, x)),
            'tool': 'mhcflurry',
            'score': raw['mhcflurry_presentation_score'],
            'percentile_rank': raw['mhcflurry_presentation_percentile'],
            'affinity_nM': raw['mhcflurry_affinity'],
        })

        for col in ['mhcflurry_affinity_percentile', 'mhcflurry_processing_score']:
            if col in raw.columns:
                ret[col] = raw[col]

        return ret[COMMON_COLUMNS + [c for c in ret.columns if c not in COMMON_COLUMNS]]
