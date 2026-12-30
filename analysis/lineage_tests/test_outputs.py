from pathlib import Path
import unittest,json,hashlib
import numpy as np,pandas as pd
from sklearn.metrics import balanced_accuracy_score
ROOT=Path(__file__).resolve().parents[2]
O=ROOT/'results/lineage'
class ClassifierChecks(unittest.TestCase):
 def test_heldout_accounting_and_metrics(self):
  d=pd.read_csv(O/'heldout_predictions.tsv',sep='\t');s=json.loads((O/'summary.json').read_text())
  self.assertTrue(d['sample'].is_unique);self.assertNotIn('CASE',set(d['sample']));self.assertEqual(set(d.fold),set(range(5)));self.assertEqual(len(d),sum(s['training_counts'].values()))
  for model,key in [('centroid','centroid_balanced_accuracy'),('logistic','logistic_balanced_accuracy')]:self.assertAlmostEqual(balanced_accuracy_score(d.true,d[model]),s[key])
 def test_margin_contributions_reconstruct_model_difference(self):
  s=json.loads((O/'summary.json').read_text());c=s['margin_contrast'];d=pd.read_csv(O/'case_scores.tsv',sep='\t').query("model=='rank_logistic'").set_index('label');g=pd.read_csv(O/'feature_contributions.tsv',sep='\t')
  self.assertEqual(len(g),500);self.assertTrue(g.gene.is_unique)
  self.assertAlmostEqual(g.logistic_margin_contribution.sum()+c['intercept_difference'],d.loc[c['winner'],'score']-d.loc[c['runner_up'],'score'])
 def test_inconclusive_result_is_not_overridden_by_top_label(self):
  s=json.loads((O/'summary.json').read_text());self.assertFalse(s['clinical_calibration']);self.assertIn('INCONCLUSIVE',s['patient']['diagnostic_status'])
  d=pd.read_csv(O/'external_predictions.tsv',sep='\t');self.assertEqual(d[d.source=='MESOMICS'].accepted.sum(),0);self.assertEqual(d[d.source=='outside_classes'].accepted.sum(),9)
 def test_recorded_provenance_matches_files(self):
  s=json.loads((O/'manifest.json').read_text())
  for group in ['input_sha256','output_sha256']:
   for relative,expected in s[group].items():
    with self.subTest(path=relative):self.assertEqual(hashlib.sha256((ROOT/relative).read_bytes()).hexdigest(),expected)
if __name__=='__main__':unittest.main()
