import numpy as np, os, sys; sys.path.insert(0, os.path.expanduser('~/code/platform-footprint')); import readlevel as r
R=r.R; lab=np.load(R+'lab.npy'); st=np.load(R+'st.npy'); L=[int(l.split('\t')[1]) for l in open(R+'hg38.fa.fai')]; N={l.split('\t')[0]:int(l.split('\t')[1]) for l in open(R+'hg38.fa.fai')}
off=np.r_[0,np.cumsum([N[c] for c in r.CH])]; g=np.zeros(len(lab),np.uint8)
for f,a in r.gtf():
    if f[2]=='gene': o=off[r.CH.index(f[0])]; g[o+int(f[3])-1:o+int(f[4])] |= 1 if f[6]=='+' else 2
m=lab==1; st[m]=g[m]; np.save(R+'st2.npy',st); os.replace(R+'st2.npy',R+'st.npy'); print('patched')
