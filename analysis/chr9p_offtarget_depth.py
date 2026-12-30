"""Off-target read density along chr9:14-40 Mb in the tumour exome (bait-independent copy-number check).
Usage: python3 chr9p_offtarget_depth.py BAM SAMTOOLS ALL_TARGETS_BED [BIN_SIZE]; PAD is the distance kept clear of targets."""
import sys,subprocess,bisect,collections,statistics as st
BAM,ST,BED=sys.argv[1:4]
LO,HI=14_000_000,40_000_000; PAD=2000  # 600 was used for the 250 kb table; BIN=int(sys.argv[4]) if len(sys.argv)>4 else 250_000
tg=sorted((int(s)-PAD,int(e)+PAD) for c,s,e,*_ in (l.split('\t') for l in open(BED)) if c=='chr9')
# merge
m=[]
for s,e in tg:
    if m and s<=m[-1][1]: m[-1][1]=max(m[-1][1],e)
    else: m.append([s,e])
starts=[x[0] for x in m]
def on(p):
    i=bisect.bisect_right(starts,p)-1
    return i>=0 and p<=m[i][1]
def offlen(a,b):
    L=b-a
    for s,e in m:
        if e<a: continue
        if s>b: break
        L-=max(0,min(e,b)-max(s,a))
    return L
cnt=collections.Counter();tot=0
p=subprocess.Popen([ST,'view','-q','20','-F','0xD04',BAM,f'chr9:{LO}-{HI}'],stdout=subprocess.PIPE,text=True)
for l in p.stdout:
    f=l.split('\t',9); pos=int(f[3]); tot+=1
    if on(pos) or on(pos+len(f[9])): continue
    cnt[pos//BIN]+=1
print('#reads',tot,'offtarget',sum(cnt.values()))
for b in range(LO//BIN,HI//BIN):
    L=offlen(b*BIN,(b+1)*BIN)
    print(b*BIN,L,cnt[b],round(cnt[b]/L*1e3,3) if L>20000 else 'NA',sep='\t')
