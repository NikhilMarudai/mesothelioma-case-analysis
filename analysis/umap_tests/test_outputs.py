from pathlib import Path
import unittest,json,hashlib
import pandas as pd,numpy as np
from sklearn.neighbors import NearestNeighbors
from sklearn.metrics import adjusted_rand_score,adjusted_mutual_info_score
R=Path(__file__).resolve().parents[2];D=R/'results/tcga-umap'
class UmapChecks(unittest.TestCase):
 def test_reference_identity_and_label_mapping(self):
  p=pd.read_csv(D/'reference_points.tsv',sep='\t');s=json.loads((D/'summary.json').read_text());raw=json.loads((R/'references/tcga-umap/gdc_tcga_project_mapping.json').read_text())['data']['hits'];mapping={r['submitter_id']:r['project']['project_id'] for r in raw}
  self.assertEqual(len(p),s['reference_samples']);self.assertTrue(p.study_donor_id.is_unique);self.assertEqual(p.project.nunique(),33)
  self.assertTrue((p.study_donor_id.map(mapping)==p.project).all());self.assertFalse(s['patient_used_for_fit']);self.assertFalse(s['labels_used_for_embedding'])
  self.assertFalse(p.specimen_code.between(10,19).any());self.assertNotIn('PATIENT',p.th_dataset_id.tolist())
 def test_saved_cluster_metrics(self):
  p=pd.read_csv(D/'reference_points.tsv',sep='\t');s=json.loads((D/'summary.json').read_text())
  for space,col in [('PCA50','PCA_cluster'),('UMAP2D','UMAP_cluster')]:
   cl=p[col].to_numpy();labels=p.project.to_numpy();keep=cl>=0;m=s['clusters'][space]
   self.assertAlmostEqual(keep.mean(),m['coverage'])
   for name,mask in [('with_noise',np.ones(len(p),bool)),('assigned_only',keep)]:
    self.assertAlmostEqual(adjusted_rand_score(labels[mask],cl[mask]),m[name]['ARI']);self.assertAlmostEqual(adjusted_mutual_info_score(labels[mask],cl[mask]),m[name]['AMI'])
 def test_patient_neighbors_recomputed_in_PCA(self):
  p=pd.read_csv(D/'reference_PCA.tsv.gz',sep='\t');q=pd.read_csv(D/'patient_projection.tsv',sep='\t');cols=[f'PC{i+1}' for i in range(50)]
  distance=np.linalg.norm(p[cols].to_numpy()-q[cols].to_numpy(),axis=1);order=np.argsort(distance)[:50]
  saved=pd.read_csv(D/'patient_neighbors.tsv',sep='\t').query("space=='PCA50'")
  self.assertEqual(p.loc[order,'th_dataset_id'].tolist(),saved['sample'].tolist());self.assertTrue(np.allclose(distance[order],saved.distance,atol=1e-5))
 def test_embeddings_and_gene_accounting(self):
  p=pd.read_csv(D/'reference_points.tsv',sep='\t');s=json.loads((D/'summary.json').read_text());g=pd.read_csv(D/'gene_selection.tsv',sep='\t')
  self.assertTrue(g.gene.is_unique);self.assertEqual(len(g),s['feature_universe']);self.assertEqual(g.selected_for_PCA.sum(),2000)
  e=pd.read_csv(D/'all_reference_embeddings.tsv.gz',sep='\t');self.assertEqual(len(e),5*len(p));self.assertTrue(np.isfinite(e[['umap1','umap2']]).all().all())
  for _,x in e.groupby(['seed','n_neighbors']):self.assertEqual(set(x['sample']),set(p.th_dataset_id))
 def test_hashes(self):
  s=json.loads((D/'manifest.json').read_text());self.assertFalse(s['network_during_analysis'])
  for group in ['input_sha256','output_sha256']:
   for f,h in s[group].items():
    with self.subTest(path=f):self.assertEqual(hashlib.sha256((R/f).read_bytes()).hexdigest(),h)
if __name__=='__main__':unittest.main()
