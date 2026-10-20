import os
import tempfile
import unittest

import pandas as pd

from antigenfinder.epitopes import predict_epitopes
from antigenfinder.epitopes.alleles import parse_alleles
from antigenfinder.epitopes.peptides import read_process_vcf_output
from antigenfinder.epitopes.runners import PREDICTORS

DATA = os.path.join(os.path.dirname(__file__), 'data', 'predictors')
ALLELES = parse_alleles('HLA-A*02:01,HLA-B*07:02')


def _available(name):
    return PREDICTORS[name]().is_available()


class TestPredictorsIntegration(unittest.TestCase):
    def _run(self, name):
        df = read_process_vcf_output(os.path.join(DATA, 'process_vcf.output.tsv'))
        with tempfile.TemporaryDirectory() as tmp:
            prefix = os.path.join(tmp, 'it')
            results = predict_epitopes(df, ALLELES, [name], prefix, lengths=[9])
            res = results[name]
            self.assertFalse(res.empty)
            self.assertEqual(set(res['allele']), {a.canonical for a in ALLELES})
            self.assertTrue(res['percentile_rank'].notna().all())
            rank = res[(res['peptide'] == 'NLVPMVATV') & (res['allele'] == 'HLA-A*02:01')]['percentile_rank'].iloc[0]
            self.assertLess(rank, 1.0)
            merged = pd.read_csv(prefix + '.merged.tsv', sep='\t')
            self.assertIn(name + '_percentile_rank', merged.columns)

    @unittest.skipUnless(_available('mhcflurry'), 'mhcflurry-predict not installed')
    def test_mhcflurry(self):
        self._run('mhcflurry')

    @unittest.skipUnless(_available('netmhcpan'), 'netMHCpan not installed')
    def test_netmhcpan(self):
        self._run('netmhcpan')

    @unittest.skipUnless(_available('hlathena'), 'hlathena-predict not installed')
    def test_hlathena(self):
        self._run('hlathena')


if __name__ == '__main__':
    unittest.main()
