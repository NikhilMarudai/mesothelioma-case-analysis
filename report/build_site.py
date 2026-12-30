"""Build the linked evidence report: notes/evidence-report-2026-12-29.md plus every note, table,
script and figure it links to (transitively), de-identified, into report/site/.
Text assets are packed into three JSON bundles so the page stays under 60 files.
Run from the project root: python3 report/build_site.py"""
import re,html,os,sys,shutil,json
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
HERE=os.path.dirname(os.path.abspath(__file__))
OUT=os.path.join(HERE,'site')
shutil.rmtree(OUT,ignore_errors=True); os.makedirs(OUT)
TEXT={'.tsv','.txt','.json','.py','.cov','.genes'}
SCRUB=[(r'https?://(drive|docs)\.google\.com/[^\s)>"\']+','[private link removed]'),(r'TN2\d-\d{5,6}(_\d+)?','[case-id]'),(re.escape(ROOT)+'/?',''),(r'/Users/\w+/Desktop/Code/mesothelioma/?',''),(r'/Users/\w+','~'),(r'/home/\w+/','~/'),
       (r'[\w.]+@gmail\.com','[email]'),(r'(?i)popvax-yash','open-pancreatic'),(r'(?i)\byash\b','[name]')]
# personal names and private repository names live in report/private_terms.txt (one regex per line), never shared
_pt=os.path.join(HERE,'private_terms.txt')
if os.path.exists(_pt):
    _n=[l.strip() for l in open(_pt) if l.strip()]
    SCRUB=[(r'https?://github\.com/(?i:'+'|'.join(_n)+r')[^\s)>"\']*','[private link removed]'),(r'(?i)\b\w*('+'|'.join(_n)+r')\w*\b','[name]')]+SCRUB
hits={}
def scrub(t,src):
    for pat,rep in SCRUB:
        t,n=re.subn(pat,rep,t)
        if n: hits[(src,pat)]=n
    return t
queue=[];seen={}
def want(rel):
    rel=os.path.normpath(rel)
    if rel.startswith('..'): return None
    top=rel.split('/')[0]
    if top not in ('notes','results','analysis'): return None
    if top=='notes' and re.search(r'wispr|context-and-analysis|verification|extracted',rel): return None
    p=os.path.join(ROOT,rel)
    if not os.path.isfile(p): return None
    ext=os.path.splitext(rel)[1]
    if ext=='.md': dest=rel[:-3]+'.html'
    elif ext=='.png': dest=rel
    elif ext in TEXT:
        if os.path.getsize(p)>400000 and ext!='.py': return None
        dest=rel+'.txt' if ext!='.txt' else rel
    else: return None
    if rel not in seen: seen[rel]=dest; queue.append(rel)
    return dest
def slug(t): return re.sub(r'[^a-z0-9]+','-',t.lower()).strip('-')
def inl(t,base):
    t=html.escape(t,quote=False)
    codes=[]
    def c(m): codes.append(m.group(1)); return f'\x00{len(codes)-1}\x00'
    t=re.sub(r'`([^`]+)`',c,t)
    def link(m):
        label,url=m.group(1),m.group(2)
        if url.startswith('http'): return f'<a href="{url}" target="_blank" rel="noopener">{label}</a>'
        path,_,frag=url.partition('#')
        if not path: return label
        rel=os.path.normpath(os.path.join(base,path)); d=want(rel)
        if not d: return label
        kind={'.md':'note','.png':'fig','.py':'code'}.get(os.path.splitext(rel)[1],'data')
        return f'<a href="#" class="ev ev-{kind}" data-open="{d}" data-src="{rel}" data-frag="{frag}">{label}</a>'
    t=re.sub(r'(?<!!)\[([^\]]+)\]\(([^)\s]+)\)',link,t)
    t=re.sub(r'(?<![">])(https?://[^\s<)]+)',r'<a href="\1" target="_blank" rel="noopener">\1</a>',t)
    t=re.sub(r'\*\*([^*]+)\*\*',r'<strong>\1</strong>',t)
    t=re.sub(r'(?<![\w*])\*([^*\s][^*]*)\*(?!\w)',r'<em>\1</em>',t)
    def code(m):
        s=codes[int(m.group(1))]
        # a bare path in backticks becomes a link when the file exists
        raw=html.unescape(s)
        for cand in (os.path.join(base,raw),raw,os.path.join('notes',raw),os.path.join('notes',raw+'.md'),os.path.join('notes',raw+'-2026-12-28.md')):
            if re.match(r'^[\w./-]+$',raw) and ('/' in raw or '.' in raw or '-' in raw):
                d=want(cand)
                if d:
                    rel=os.path.normpath(cand)
                    return f'<a href="#" class="ev" data-open="{d}" data-src="{rel}" data-frag=""><code>{s}</code></a>'
        return f'<code>{s}</code>'
    return re.sub(r'\x00(\d+)\x00',code,t)
def cells(l): return [c.strip() for c in re.split(r'(?<!\\)\|',l.strip().strip('|'))]
def convert(md,base,number=False):
    src=md.split('\n');out=[];i=0;title='';nfig=0;ntab=0;lead=[]
    while i<len(src):
        l=src[i]
        if not l.strip(): i+=1;continue
        if l.startswith('```'):
            j=i+1;buf=[]
            while j<len(src) and not src[j].startswith('```'): buf.append(src[j]);j+=1
            out.append('<pre>'+html.escape('\n'.join(buf))+'</pre>');i=j+1;continue
        m=re.match(r'(#{1,5}) (.*)',l)
        if m:
            n=len(m.group(1));t=m.group(2)
            if n==1 and not title: title=t
            elif False: pass
            else: out.append(f'<h{n} id="{slug(t)}">{inl(t,base)}</h{n}>')
            i+=1;continue
        m=re.match(r'\s*!\[([^\]]*)\]\(([^)]+)\)\s*$',l)
        if m:
            rel=os.path.normpath(os.path.join(base,m.group(2)));d=want(rel)
            if d:
                nfig+=1; lab=f'<b>Figure {nfig}.</b> ' if number else ''
                cap=CAPTIONS.get(os.path.basename(rel)) if number else None
                out.append(f'<figure id="fig{nfig}"><img src="{d}" alt="" loading="lazy" data-open="{d}" data-src="{rel}"><figcaption>{lab}{inl(cap or m.group(1),base)} <span class="src">{rel}</span></figcaption></figure>')
            i+=1;continue
        if l.lstrip().startswith('|') and i+1<len(src) and re.match(r'\s*\|[\s:|-]+\|\s*$',src[i+1]):
            rows=[]
            while i<len(src) and src[i].lstrip().startswith('|'): rows.append(cells(src[i]));i+=1
            ntab+=1; cap=''
            if number and out and out[-1].startswith('<p>') and i>0:
                pass
            out.append('<div class="tw"><table><thead><tr>'+''.join(f'<th>{inl(c,base)}</th>' for c in rows[0])+'</tr></thead><tbody>'+''.join('<tr>'+''.join(f'<td>{inl(c,base)}</td>' for c in r)+'</tr>' for r in rows[2:])+'</tbody></table></div>')
            continue
        if l.startswith('>'):
            buf=[]
            while i<len(src) and src[i].startswith('>'): buf.append(src[i].lstrip('> '));i+=1
            out.append('<blockquote>'+inl(' '.join(buf),base)+'</blockquote>');continue
        if re.match(r'\s*([-*] |\d+\. )',l):
            # nested lists by indent
            def parse(ind):
                nonlocal i
                ordered=bool(re.match(r'\s*\d+\. ',src[i])); st=re.match(r'\s*(\d+)',src[i])
                tag='ol' if ordered else 'ul'; h=f'<{tag}'+(f' start="{st.group(1)}"' if ordered and st and st.group(1)!='1' else '')+'>'
                while i<len(src):
                    mm=re.match(r'(\s*)([-*] |\d+\. )(.*)',src[i])
                    if not mm:
                        if src[i].strip() and len(src[i])-len(src[i].lstrip())>ind and not src[i].lstrip().startswith('|'):
                            h=h[:-5]+' '+inl(src[i].strip(),base)+'</li>' if h.endswith('</li>') else h; i+=1; continue
                        break
                    cur=len(mm.group(1))
                    if cur<ind: break
                    if cur>ind:
                        sub=parse(cur); h=h[:-5]+sub+'</li>' if h.endswith('</li>') else h+sub; continue
                    h+=f'<li>{inl(mm.group(3),base)}</li>'; i+=1
                return h+f'</{tag}>'
            out.append(parse(len(l)-len(l.lstrip())));continue
        if re.match(r'\s*(---+|\*\*\*+)\s*$',l): out.append('<hr>');i+=1;continue
        buf=[l.strip()];i+=1
        while i<len(src) and src[i].strip() and not re.match(r'\s*(#{1,5} |[-*] |\d+\. |\||```|>|!\[)',src[i]): buf.append(src[i].strip());i+=1
        out.append('<p>'+inl(' '.join(buf),base)+'</p>')
    return title,'\n'.join(out)
CAPTIONS={}
cp=os.path.join(ROOT,'results/report-figures/captions.json')
if os.path.exists(cp): CAPTIONS={k:scrub(v,'captions') for k,v in json.load(open(cp)).items()}
main=scrub(open(f'{ROOT}/notes/evidence-report-2026-12-29.md').read(),'main')
title,body=convert(main,'notes',number=True)
# title block: the italic paragraphs right after the title become the byline
m=re.match(r'((?:<p><em>.*?</em></p>\n?)+)',body)
byline=m.group(1) if m else ''; body=body[len(byline):]
k=0
while k<len(queue):
    rel=queue[k];k+=1;dest=os.path.join(OUT,seen[rel]);os.makedirs(os.path.dirname(dest),exist_ok=True)
    ext=os.path.splitext(rel)[1];src=os.path.join(ROOT,rel)
    if ext=='.png': shutil.copy(src,dest)
    elif ext=='.md':
        t,b=convert(scrub(open(src).read(),rel),os.path.dirname(rel))
        open(dest,'w').write(f'<h1>{html.escape(t)}</h1>\n'+b)
    else: open(dest,'w').write(scrub(open(src,errors='replace').read(),rel))
tpl=open(os.path.join(HERE,'template.html')).read()
open(f'{OUT}/index.html','w').write(tpl.replace('__TITLE__',html.escape(title)).replace('__BYLINE__',byline).replace('__BODY__',body))
# pack text assets into bundles; figures stay as files
bund={}
for rel,dest in seen.items():
    if dest.endswith('.png'): continue
    p=os.path.join(OUT,dest); bund.setdefault(dest.split('/')[0],[]).append({'path':dest,'text':open(p).read()}); os.remove(p)
for g,items in bund.items():
    with open(f'{OUT}/bundle_{g}.json','w') as f: f.write('[\n'+',\n'.join(json.dumps(x) for x in items)+'\n]')
for d,_,_ in sorted(os.walk(OUT),reverse=True):
    if not os.listdir(d): os.rmdir(d)
tot=sum(os.path.getsize(os.path.join(d,f)) for d,_,fs in os.walk(OUT) for f in fs)
print(len(seen),'files',round(tot/1e6,1),'MB')
for kk,v in sorted(hits.items()): print('scrub',kk,v)
json.dump(seen,open(os.path.join(HERE,'files.json'),'w'),indent=0)
print(sum(len(f) for _,_,f in os.walk(OUT)),'files in site')
