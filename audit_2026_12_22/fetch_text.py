"""Fetch PMC Open Access main text (.txt) and SI text (PDF/DOCX -> text, same recipe as scripts/rebuild_withheld.py).

  python fetch_text.py main|si PMCID_LIST.txt TEXT_DIR

Texts are a local cache for the audit and are not redistributed."""
import asyncio, aiohttp, sys, re, gzip, io, zipfile, subprocess, tempfile, json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
S3="https://pmc-oa-opendata.s3.amazonaws.com"
mode=sys.argv[1]; ids=[l.strip() for l in open(sys.argv[2]) if l.strip()]
ROOT=Path(sys.argv[3]); OUT=ROOT/mode; LST=ROOT/'keys'; OUT.mkdir(parents=True,exist_ok=True); LST.mkdir(exist_ok=True)
ex=ThreadPoolExecutor(4)
def topdf(b):
    with tempfile.NamedTemporaryFile(suffix='.pdf') as f:
        f.write(b); f.flush()
        try: return subprocess.run(["pdftotext","-raw",f.name,"-"],capture_output=True,text=True,timeout=240,errors='replace').stdout
        except Exception: return ''
async def get(s,u,to=300,binary=True):
    for k in range(5):
        try:
            async with s.get(u,timeout=aiohttp.ClientTimeout(total=to)) as r:
                if r.status==404: return None
                if r.status==200: return await r.read()
        except Exception: pass
        await asyncio.sleep(1.5*2**k)
    return None
async def keys(s,p):
    f=LST/f'{p}.json'
    if f.exists(): return json.loads(f.read_text())
    b=await get(s,f"{S3}/?list-type=2&prefix={p}.",60)
    if b is None: return None
    k=[(a.replace('&amp;','&'),int(z)) for a,z in re.findall(r"<Key>([^<]+)</Key>.*?<Size>(\d+)</Size>",b.decode())]
    f.write_text(json.dumps(k)); return k
async def one(s,sem,p,st):
    f=OUT/f'{p}.txt.gz'
    if f.exists(): st['have']+=1; return
    async with sem:
        k=await keys(s,p)
        if not k: st['nokeys']+=1; return
        vs=sorted({int(a.split('/')[0].split('.')[1]) for a,_ in k}); v=vs[-1]
        if mode=='main':
            b=await get(s,f"{S3}/{p}.{v}/{p}.{v}.txt",120)
            if b is None: st['notxt']+=1; return
            txt=b.decode('utf-8','replace')
        else:
            txt=''; loop=asyncio.get_running_loop(); parts=[]
            for a,z in k:
                if not a.startswith(f'{p}.{v}/') or not re.search(r'\.(pdf|docx)$',a,re.I) or a.endswith(f'{p}.{v}.pdf') or z>60e6: continue
                b=await get(s,f"{S3}/"+a.replace(' ','%20').replace('+','%2B').replace('#','%23'),600)
                if b is None: st['misspdf']+=1; continue
                n0=len(txt)
                if a.lower().endswith('.docx'):
                    try:
                        d=zipfile.ZipFile(io.BytesIO(b)).read('word/document.xml').decode('utf-8','replace')
                        txt+=re.sub(r"<[^>]+>","",re.sub(r"</w:p>","\n",d))+"\n"
                    except Exception: pass
                else: txt+=(await loop.run_in_executor(ex,topdf,b))+"\n"
                parts.append((a,n0,len(txt)))
            if not txt: st['nosi']+=1; return
            (OUT/f'{p}.parts.json').write_text(json.dumps(parts))
        t=f.with_suffix('.tmp'); t.write_bytes(gzip.compress(txt.encode('utf-8','replace'),5)); t.rename(f); st['ok']+=1
async def main():
    st=dict(have=0,ok=0,nokeys=0,notxt=0,nosi=0,misspdf=0); sem=asyncio.Semaphore(40 if mode=='main' else 12)
    async with aiohttp.ClientSession(connector=aiohttp.TCPConnector(limit=60)) as s:
        ts=[asyncio.create_task(one(s,sem,p,st)) for p in ids]
        for i in range(10**6):
            await asyncio.sleep(20); print(sum(t.done() for t in ts),len(ts),st,flush=True)
            if all(t.done() for t in ts): break
asyncio.run(main())
