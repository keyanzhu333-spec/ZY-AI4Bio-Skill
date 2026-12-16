"""Shared file, manifest and network helpers. Inputs are never modified."""
import csv, json, datetime, hashlib, time, re, math
from pathlib import Path
from collections import defaultdict, Counter

def now():
    return datetime.datetime.now().astimezone().isoformat(timespec="seconds")

def digest(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def put(p, s):
    Path(p).write_text(s,encoding="utf-8")

def save(p,obj):
    put(p,json.dumps(obj,indent=2,ensure_ascii=False,allow_nan=False))

def table(p,rows,fields):
    with Path(p).open("w",encoding="utf-8-sig",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter="\t" if Path(p).suffix==".tsv" else ",",extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

def read(p,required=(),skip_header=False):
    path=Path(p)
    with path.open(encoding="utf-8-sig",newline="") as f:
        r=csv.reader(f,delimiter="\t" if path.suffix in (".tsv",".txt") else ",")
        for v in r:
            head=[s.strip() for s in v]
            if set(required)<=set(head) and head:break
            if not skip_header:raise ValueError(f"{path.name} 缺列 {set(required)-set(head)}")
        else:raise ValueError(f"{path.name} 找不到表头 {required}")
        if len(set(head))!=len(head):raise ValueError(f"{path.name} 表头重复")
        for row in r:
            if not any(s.strip() for s in row) or (skip_header and row[0].strip().startswith("Copyright")):continue
            if len(row)!=len(head):raise ValueError(f"{path.name} 第 {r.line_num} 行列数不符")
            yield dict(zip(head,map(str.strip,row)),_line=r.line_num)

def names(p,items):
    put(p,"".join(x+"\n" for x in sorted(set(items))))

def num(x,lo=None,hi=None):
    n=float(x)
    if not math.isfinite(n) or (lo is not None and n<lo) or (hi is not None and n>hi):
        raise ValueError(f"数值越界 {x}")
    return n

class Run:
    def __init__(self,config,out,online=False,cache=None):
        config=Path(config).resolve()
        self.root=config.parent
        self.out=Path(out).resolve()
        self.out.mkdir(parents=True,exist_ok=False)
        self.dirs=[self.out/s for s in "00_logs 01_compounds 02_drug_targets 03_standardized 04_disease 05_intersection 06_network 07_enrichment 08_reports 09_figures".split()]
        for d in self.dirs:d.mkdir()
        self.log=self.dirs[0]
        self.api=self.log/"api";self.api.mkdir()
        self.online=online
        self.cache=Path(cache).resolve() if cache else None
        self.sources=[];self.counts=[]
        self.cfg=json.loads(config.read_text(encoding="utf-8-sig"))
        self.record(config,"config")
        self.status("RUNNING")
    def status(self,s,reason=""):
        save(self.log/"status.json",dict(status=s,time=now(),detail=reason))
        with (self.log/"run.log").open("a",encoding="utf-8") as f:f.write(f"{now()} {s} {reason}\n")
        table(self.log/"00_source_manifest.csv",self.sources,["file","source","time","sha256","release"])
        table(self.log/"00_count_log.csv",self.counts,["stage","count","unit"])
    def count(self,s,n,unit="genes"):
        self.counts.append(dict(stage=s,count=n,unit=unit))
    def record(self,p,src,stamp="",rel=""):
        self.sources.append(dict(file=p.name,source=str(src),time=stamp,sha256=digest(p),release=rel))
        return p
    def local(self,name):
        p=(self.root/name).resolve()
        if not p.is_file():raise FileNotFoundError(p)
        return self.record(p,name)
    def get(self,name,url,**params):
        import requests
        if not re.fullmatch(r"[a-zA-Z0-9_.-]+",name) or name in (".",".."):raise ValueError(name)
        req=requests.Request("GET",url,params=params).prepare().url
        p=self.api/name
        if p.exists():raise ValueError("重复缓存名 "+name)
        for source in ([self.cache/name] if self.cache else []):
            meta=source.with_name(name+".meta")
            if source.exists() and meta.exists():
                info=json.loads(meta.read_text(encoding="utf-8-sig"))
                if info["url"]==req and info["sha256"]==digest(source):
                    p.write_bytes(source.read_bytes())
                    save(self.api/(name+".meta"),info)
                    return self.record(p,req,info.get("retrieved",""),info.get("release",""))
        if not self.online:raise RuntimeError("未命中离线缓存，请核对本地输入或按需开启 --online: "+name)
        for i in range(3):
            try:
                if 'string-db.org' in url:time.sleep(1)
                r=requests.get(req,timeout=(10,60))
                r.raise_for_status()
                if not r.content or b'<html' in r.content[:300].lower():raise ValueError("响应为空或HTML")
                if name.endswith(".json"):r.json()
                p.write_bytes(r.content)
                break
            except requests.RequestException as err:
                if i==2 or (err.response is not None and err.response.status_code in (400,401,403,404)):raise
                time.sleep(2**(i+1))
        info=dict(url=req,retrieved=now(),sha256=digest(p),release=r.headers.get("x-uniprot-release",""))
        save(self.api/(name+".meta"),info)
        return self.record(p,req,info["retrieved"],info["release"])
