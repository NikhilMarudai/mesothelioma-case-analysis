from pathlib import Path
import hashlib,json,unittest
import numpy as np
import pandas as pd
from sklearn.metrics import balanced_accuracy_score
ROOT=Path(__file__).resolve().parents[2]
O=ROOT/'results/lineage-sensitivity'
class SensitivityChecks(unittest.TestCase):
 def test_exact_switch_decomposition(self):
  s=json.loads((O/'summary.json').read_text());g=pd.read_csv(O/'gene_switch_evidence.tsv',sep='\t')
  self.assertTrue(g.gene.is_unique)
  self.assertTrue(np.allclose(g.swapped_contribution-g.primary_contribution,g.contribution_change))
  self.assertAlmostEqual(g.contribution_change.sum()+s['anchor_change'],s['swapped_margin']-s['primary_margin'])
  self.assertAlmostEqual(sum(s['contribution_change_by_membership'].values()),g.contribution_change.sum())
  self.assertEqual((g.primary_selected & g.swapped_selected).sum(),s['shared_selected'])
 def test_controlled_intervention_accounting(self):
  d=pd.read_csv(O/'controlled_comparisons.tsv',sep='\t').set_index('scenario')
  self.assertTrue(d.index.is_unique)
  self.assertTrue(np.allclose(d.anchor_offset+d.contribution_sum,d.MESO_minus_LUSC_margin))
  self.assertEqual(d.loc['UCSF_primary','logistic'],'MESO')
  self.assertEqual(d.loc['UW_replacement','logistic'],'LUSC')
  self.assertEqual(d.loc['UW_fixed_UCSF_features','logistic'],'MESO')
  self.assertEqual(d.loc['UCSF_fixed_UW_features','logistic'],'LUSC')
  reps=pd.read_csv(O/'equal_size_repeats.tsv',sep='\t');self.assertEqual(reps.seed.nunique(),20);self.assertTrue((reps.MEN_n==183).all())
 def test_validation_and_unsupported_labels(self):
  s=json.loads((O/'summary.json').read_text());d=pd.read_csv(O/'reference_cv.tsv',sep='\t')
  for name,q in d.groupby('experiment'):
   self.assertTrue(q.row.is_unique);self.assertEqual(set(q.fold),set(range(5)))
   self.assertAlmostEqual(balanced_accuracy_score(q.true,q.predicted),s['reference_cv'][name])
  e=pd.read_csv(O/'external_predictions.tsv',sep='\t');binary=e[e.scenario=='TCGA_MESO_vs_LUSC']
  self.assertTrue((binary.label_represented==binary.true.isin(['MESO','LUSC'])).all())
  self.assertFalse(s['patient_used_for_fitting'])
 def test_length_rule_and_perturbation_accounting(self):
  s=json.loads((O/'summary.json').read_text())['length_perturbation']
  self.assertEqual(s['shared_genes_with_factor'],17702)
  self.assertGreater(s['fingerprint_median']['genomic_span'],.99)
  self.assertLess(s['fingerprint_median']['exon_union'],.05)
  lens=pd.read_csv(O/'reference_gene_lengths.tsv',sep='\t')
  self.assertTrue(lens.gene.is_unique);self.assertTrue((lens.genomic_span>=lens.exon_union).all())
  self.assertTrue(np.allclose(lens.factor,lens.genomic_span/lens.exon_union))
  grid=pd.read_csv(O/'length_fingerprint.tsv',sep='\t');self.assertEqual(len(grid),2*279)
  d=pd.read_csv(O/'controlled_comparisons.tsv',sep='\t').set_index('scenario')
  self.assertEqual(d.loc['UW_exon_union_approx_reselect','logistic'],'MESO')
 def test_provenance(self):
  s=json.loads((O/'manifest.json').read_text());self.assertFalse(s['network'])
  for key in ['input_sha256','output_sha256']:
   for path,h in s[key].items():
    with self.subTest(path=path):self.assertEqual(hashlib.sha256((ROOT/path).read_bytes()).hexdigest(),h)
if __name__=='__main__':unittest.main()
