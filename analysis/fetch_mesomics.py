import requests,json,concurrent.futures
from pathlib import Path
j=json.load(open('references/mesomics_tree.json'));sha=j['sha'];base=f'https://raw.githubusercontent.com/IARCbioinfo/MESOMICS_data/{sha}/phenotypic_map/MESOMICS/'
files=['gene_FPKM_matrix_1_50.csv','gene_FPKM_matrix_51_100.csv','gene_FPKM_matrix_101_129.csv','TableS2-3_SamplesOverview.xlsx','Preprocessing_MESOMICS.R']
def fetch(f):
 p=Path('references')/('MESOMICS_'+f)
 if not p.exists():
  r=requests.get(base+f,timeout=120);r.raise_for_status();p.write_bytes(r.content)
 print(f,p.stat().st_size,flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:list(ex.map(fetch,files))
