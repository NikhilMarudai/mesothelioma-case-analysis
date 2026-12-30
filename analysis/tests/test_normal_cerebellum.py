"""Numerical and provenance regressions for the new normal-reference comparison."""
import importlib.util
import hashlib
import json
from pathlib import Path
import unittest

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location('normal_cerebellum', ROOT/'analysis/normal_cerebellum.py')
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


class NormalCerebellumTests(unittest.TestCase):
    def test_encoded_zero_and_positive_tpm_roundtrip(self):
        logged = pd.DataFrame([[-9.966, np.log2(1.001), np.log2(10.001)]])
        np.testing.assert_allclose(module.linear_tpm(logged), [[0, 1, 10]], atol=1e-12)

    def test_invalid_negative_expression_is_not_silently_clipped(self):
        with self.assertRaises(AssertionError):
            module.linear_tpm(pd.DataFrame([[-12.0]]))

    def test_rank_definition_handles_ties_and_extreme_orderings(self):
        examples = pd.DataFrame([[1,1,1,1],[3,4,1,2],[1,2,3,4]], columns=list('abcd'))
        np.testing.assert_allclose(module.tead(examples,['a','b'],['c','d']), [0,.5,-.5])
        np.testing.assert_allclose(module.pairwise(examples,['a','b'],['c','d']), [0,.5,-.5])

    def test_reference_selection_and_reported_ranks(self):
        selected = pd.read_csv(ROOT/'references/normal-cerebellum/sample_selection.tsv',sep='\t')
        selected = selected[selected.selected]
        self.assertFalse(selected.duplicated(['detailed_category','donor']).any())
        normal = selected[selected['_study']=='GTEX']
        self.assertEqual(normal.donor.nunique(),143)
        scores = pd.read_csv(ROOT/'results/normal-cerebellum/sample_scores.tsv',sep='\t')
        summary = pd.read_csv(ROOT/'results/normal-cerebellum/score_summary.tsv',sep='\t')
        for _, row in summary.iterrows():
            sub = scores[(scores.cohort==row.cohort)&(scores.metric==row.metric)]
            ref = sub[sub['sample']!='CASE']
            self.assertEqual(len(ref),row.n)
            self.assertAlmostEqual(module.percentile(ref.score,row.case_score),row.percentile)
        normal_tead = summary[(summary.metric=='TEAD482')&(summary.cohort!='Mesothelioma')]
        self.assertEqual(normal_tead.n.tolist(),[112,96])
        self.assertTrue((normal_tead.percentile==100).all())

    def test_recorded_inputs_and_results_have_not_changed(self):
        manifest = json.loads((ROOT/'results/normal-cerebellum/manifest.json').read_text())
        for group in ['input_sha256','output_sha256']:
            for relative, expected in manifest[group].items():
                with self.subTest(path=relative):
                    actual = hashlib.sha256((ROOT/relative).read_bytes()).hexdigest()
                    self.assertEqual(actual,expected)


if __name__=='__main__':
    unittest.main()
