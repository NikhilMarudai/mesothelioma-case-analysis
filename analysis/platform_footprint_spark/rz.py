"""read a zip member list, or fetch chosen members, from a remote zip by HTTP range"""
import io,sys,zipfile,urllib.request,shutil,os
U='https://zenodo.org/api/records/17154015/files/caris_combatseq_ms_data.zip/content'; N=7946724560
class R(io.RawIOBase):
    p=0
    def seekable(s): return True
    def readable(s): return True
    def seek(s,o,w=0): s.p={0:o,1:s.p+o,2:N+o}[w]; return s.p
    def tell(s): return s.p
    def readinto(s,b):
        n=min(len(b),N-s.p)
        if n<=0: return 0
        d=urllib.request.urlopen(urllib.request.Request(U,headers={'Range':f'bytes={s.p}-{s.p+n-1}'}),timeout=120).read(); b[:len(d)]=d; s.p+=len(d); return len(d)
z=zipfile.ZipFile(io.BufferedReader(R(),8<<20))
if len(sys.argv)<2:
    for i in z.infolist(): print(i.file_size,i.compress_size,i.filename)
for m in sys.argv[1:]:
    with z.open(m) as f, open(os.path.basename(m),'wb') as o: shutil.copyfileobj(f,o,8<<20)
    print('got',m)
