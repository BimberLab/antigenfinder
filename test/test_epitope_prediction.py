import os
import stat
import tempfile
import unittest
from unittest import mock

from antigenfinder.__main__ import build_parser
from antigenfinder.epitopes import merge_predictions
from antigenfinder.epitopes.alleles import parse_allele, parse_alleles
from antigenfinder.epitopes.peptides import peptides_from_sequence, enumerate_peptides, read_process_vcf_output
from antigenfinder.epitopes.runners import COMMON_COLUMNS, PredictorUnavailableError
from antigenfinder.epitopes.runners.hlathena import HlathenaPredictor
from antigenfinder.epitopes.runners.mhcflurry import MhcflurryPredictor
from antigenfinder.epitopes.runners.netmhcpan import NetMhcPanPredictor

DATA = os.path.join(os.path.dirname(__file__), 'data', 'predictors')


class TestPeptides(unittest.TestCase):
    def test_only_overlapping_peptides(self):
        seq = 'ACDEFGHIKLkMNPQRSTVWY'
        peps = peptides_from_sequence(seq, lengths=[9])
        self.assertEqual(len(peps), 9)
        self.assertTrue(all('K' in p for p in peps))
        self.assertTrue(all(p.isupper() for p in peps))
        self.assertIn('DEFGHIKLK', peps)
        self.assertIn('KMNPQRSTV', peps)

    def test_no_mutation_no_peptides(self):
        self.assertEqual(peptides_from_sequence('ACDEFGHIKLMNPQRSTVWY', lengths=[8]), [])

    def test_offsets_mark_wild_type_rows(self):
        peps = peptides_from_sequence('ACDEFGHIKLMNPQRSTVWY', lengths=[8], altered_offsets={0})
        self.assertEqual(peps, ['ACDEFGHI'])

    def test_deletion_junction(self):
        peps = peptides_from_sequence('AAAAAAAAAA-CCCCCCCCCC', lengths=[8])
        self.assertEqual(len(peps), 7)
        self.assertTrue(all('A' in p and 'C' in p for p in peps))

    def test_stop_truncates(self):
        peps = peptides_from_sequence('ACDEFGHIk*MNPQRSTVWY', lengths=[8])
        self.assertTrue(all('M' not in p for p in peps))
        self.assertIn('CDEFGHIK', peps)

    def test_unknown_breaks_sequence(self):
        peps = peptides_from_sequence('ACDEFGHIk~MNPQRSTVWY', lengths=[8])
        self.assertEqual(peps, ['CDEFGHIK'])

    def test_enumerate_from_process_vcf_output(self):
        df = read_process_vcf_output(os.path.join(DATA, 'process_vcf.output.tsv'))
        peps = enumerate_peptides(df, lengths=[9])
        self.assertEqual(set(peps['GeneName']), {'GENE1', 'GENE2', 'GENE3'})
        self.assertIn('VPMVATVLG', set(peps['peptide']))
        self.assertTrue((peps['length'] == 9).all())


class TestAlleles(unittest.TestCase):
    def test_formats(self):
        a = parse_allele('HLA-A*02:01')
        self.assertEqual(a.for_mhcflurry(), 'HLA-A*02:01')
        self.assertEqual(a.for_netmhcpan(), 'HLA-A02:01')
        self.assertEqual(a.for_hlathena(), 'A0201')
        self.assertEqual(a.netmhcpan_candidates(), ['HLA-A02:01'])

    def test_variants_normalize(self):
        for name in ['HLA-A02:01', 'A*02:01', 'HLA-A*02:01:01:02L', 'A0201', 'HLA-A0201']:
            self.assertEqual(parse_allele(name).canonical, 'HLA-A*02:01', name)

    def test_non_human(self):
        a = parse_allele('Mamu-A1*001:01')
        self.assertEqual(a.canonical, 'Mamu-A1*001:01')
        self.assertIsNone(a.for_hlathena())
        self.assertIn('Mamu-A1:00101', a.netmhcpan_candidates())
        self.assertIn('Mamu-A1*00101', a.netmhcpan_candidates())

    def test_list_and_dedupe(self):
        self.assertEqual(len(parse_alleles(['HLA-A*02:01,HLA-B*07:02', 'A0201'])), 2)

    def test_invalid(self):
        with self.assertRaises(ValueError):
            parse_allele('not-an-allele')


class TestParsers(unittest.TestCase):
    def _check_common(self, df, tool):
        self.assertEqual(list(df.columns[:len(COMMON_COLUMNS)]), COMMON_COLUMNS)
        self.assertTrue((df['tool'] == tool).all())

    def test_mhcflurry(self):
        df = MhcflurryPredictor.parse_output(os.path.join(DATA, 'mhcflurry.output.csv'))
        self._check_common(df, 'mhcflurry')
        row = df[(df['peptide'] == 'NLVPMVATV') & (df['allele'] == 'HLA-A*02:01')].iloc[0]
        self.assertLess(row['percentile_rank'], 0.5)
        self.assertLess(row['affinity_nM'], 50)

    def test_netmhcpan_42(self):
        df = NetMhcPanPredictor.parse_xls(os.path.join(DATA, 'netmhcpan42.output.xls'), {'HLA-A02:01': 'HLA-A*02:01'})
        self._check_common(df, 'netmhcpan')
        self.assertEqual(len(df), 6)
        self.assertEqual(set(df['allele']), {'HLA-A*02:01', 'HLA-B07:02'})
        row = df[(df['peptide'] == 'NLVPMVATV') & (df['allele'] == 'HLA-A*02:01')].iloc[0]
        self.assertAlmostEqual(row['percentile_rank'], 0.047388)
        self.assertAlmostEqual(row['score'], 0.904030)
        self.assertAlmostEqual(row['netmhcpan_ba_rank'], 0.224770)
        self.assertTrue(df['affinity_nM'].isna().all())
        row = df[(df['peptide'] == 'NLVPMVATV') & (df['allele'] == 'HLA-B07:02')].iloc[0]
        self.assertAlmostEqual(row['percentile_rank'], 12.203373)

    def test_netmhcpan_41_layout(self):
        df = NetMhcPanPredictor.parse_xls(os.path.join(DATA, 'netmhcpan41.output.xls'), {'HLA-A02:01': 'HLA-A*02:01'})
        self._check_common(df, 'netmhcpan')
        self.assertEqual(len(df), 4)
        row = df[(df['peptide'] == 'NLVPMVATV') & (df['allele'] == 'HLA-A*02:01')].iloc[0]
        self.assertAlmostEqual(row['percentile_rank'], 0.05)
        self.assertAlmostEqual(row['affinity_nM'], 20.5)

    def test_hlathena(self):
        df = HlathenaPredictor.parse_output(os.path.join(DATA, 'hlathena.predictions.txt'), {'A0201': 'HLA-A*02:01', 'B0702': 'HLA-B*07:02'})
        self._check_common(df, 'hlathena')
        self.assertEqual(len(df), 8)
        row = df[(df['peptide'] == 'NLVPMVATV') & (df['allele'] == 'HLA-A*02:01')].iloc[0]
        self.assertLess(row['percentile_rank'], 0.5)
        self.assertTrue(df['affinity_nM'].isna().all())


class TestMerge(unittest.TestCase):
    def test_merge(self):
        results = {
            'mhcflurry': MhcflurryPredictor.parse_output(os.path.join(DATA, 'mhcflurry.output.csv')),
            'hlathena': HlathenaPredictor.parse_output(os.path.join(DATA, 'hlathena.predictions.txt'), {'A0201': 'HLA-A*02:01', 'B0702': 'HLA-B*07:02'}),
        }
        merged = merge_predictions(results)
        self.assertIn('mhcflurry_affinity_nM', merged.columns)
        self.assertNotIn('hlathena_affinity_nM', merged.columns)
        row = merged[(merged['peptide'] == 'NLVPMVATV') & (merged['allele'] == 'HLA-A*02:01')].iloc[0]
        self.assertEqual(row['n_tools_reporting'], 2)
        self.assertEqual(len(merged.drop_duplicates(['peptide', 'allele'])), len(merged))


class TestExecutableResolution(unittest.TestCase):
    def test_env_var_and_missing(self):
        with tempfile.TemporaryDirectory() as tmp:
            exe = os.path.join(tmp, 'fake')
            with open(exe, 'w') as f:
                f.write('#!/bin/sh\n')
            os.chmod(exe, os.stat(exe).st_mode | stat.S_IEXEC)

            with mock.patch.dict(os.environ, {'ANTIGENFINDER_HLATHENA': exe}):
                self.assertEqual(HlathenaPredictor().executable, exe)

            p = HlathenaPredictor(executable=os.path.join(tmp, 'missing'))
            self.assertFalse(p.is_available())
            with self.assertRaises(PredictorUnavailableError):
                p.require_executable()


class TestCli(unittest.TestCase):
    def test_predict_defaults(self):
        args = build_parser().parse_args(['predict-epitopes', '--input', 'x.tsv', '--alleles', 'HLA-A*02:01', '--output-prefix', 'out/x'])
        self.assertEqual(args.predictors, 'netmhcpan,mhcflurry,hlathena')
        self.assertFalse(args.skip_unavailable)


if __name__ == '__main__':
    unittest.main()
