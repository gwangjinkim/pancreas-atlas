"""Audit bulk pancreatic specificity against a separate scRNA-seq atlas.
Run python analysis.py with Python 3.11+ and NumPy installed.
"""
from pathlib import Path
import csv, hashlib, io, json, pickletools, subprocess, zipfile
import numpy as np

ROOT = Path(__file__).resolve().parent
cache = ROOT / 'data'
cache.mkdir(exist_ok=True)
manifest = json.loads((ROOT / "manifest.json").read_text())

def fetch(name):
    path = cache / name
    def valid(p):
        return p.exists() and hashlib.sha256(p.read_bytes()).hexdigest() == manifest["sha256"][name]
    if not valid(path):
        tmp = path.with_suffix(".part")
        part = ['-r','12618888-74903687'] if name=='vectors.bin' else (['-r','18928408-112355607'] if name=='wide.bin' else [])
        subprocess.run(["curl","-fsSL","--retry","2","--max-time","360",*part,manifest["urls"][name],"-o",str(tmp)],check=True)
        if not valid(tmp):
            raise ValueError(f"{name}: unexpected SHA256. Check for an atlas release change or an ignored range request.")
        tmp.replace(path)
    return path

def atlas(name):
    with zipfile.ZipFile(fetch(name)) as z, z.open(z.namelist()[0]) as fp:
        rows=csv.reader(io.TextIOWrapper(fp, encoding="utf-8-sig"),delimiter="\t")
        next(rows)
        d={}
        for gene,symbol,group,*vals in rows:
            if gene not in d:
                d[gene]=[symbol,{}]
            d[gene][1][group]=float(vals[-1])
        return d

def tokens():
    # Parse plain strings and integers without unpickling executable objects.
    result={}
    for op,x,pos in pickletools.genops(fetch('tokens.bin').read_bytes()):
        if op.name=='SHORT_BINUNICODE':
            key=x
        elif op.name in ('BININT1','BININT2'):
            result[key]=x
        elif op.name not in {'PROTO','FRAME','EMPTY_DICT','MEMOIZE','MARK','SETITEMS','STOP'}:
            raise ValueError(op.name)
    assert len(result)==20275 and len(set(result.values()))==20275
    return result

def vector_score(token_map,by_name,genes,wide=False):
    X=np.fromfile(fetch('wide.bin' if wide else 'vectors.bin'),dtype='<f4').reshape(20275,1152 if wide else 768).astype('float64')
    X/=np.linalg.norm(X,axis=1,keepdims=True)
    pos='INS GCG SST PPY IAPP PCSK1 ISL1 PAX6'.split()
    neg='PRSS1 PRSS2 CPA1 PNLIP AMY2A CELA3A CTRB1 CTRB2'.split()
    indexes=lambda names:[token_map[by_name[a]] for a in names if a in by_name and by_name[a] in token_map]
    assert all(len(indexes([a]))==1 for a in pos+neg)
    assert np.isfinite(X).all()
    mat=X[[token_map[g] for g in genes]]
    P=mat@X[indexes(pos)].T
    Q=mat@X[indexes(neg)].T
    score=P.mean(1)-Q.mean(1)
    return score,pos+neg,P,Q

def spec(v):
    ref=max(val for key,val in v.items() if key!='pancreas')
    return v['pancreas'], (v['pancreas']+1)/(ref+1)

def run():
    token_map=tokens()
    hpa,sc,gtex=[atlas(f'rna_{k}.tsv.zip') for k in ('tissue_hpa','single_cell_type','tissue_gtex')]
    previous=atlas("legacy.zip")
    print(len(hpa),len(gtex),len(sc))
    name={g:s for g,(s,v) in hpa.items()}
    keys=sorted(set(hpa)&set(sc)&set(gtex)&set(token_map))
    score,anchors,P,Q=vector_score(token_map,{s:g for g,s in name.items()},keys)
    big,_,_,_=vector_score(token_map,{s:g for g,s in name.items()},keys,wide=True)
    # Same seed sets, but represent genes by tissue profiles instead.
    extras=sorted(t for t in next(v for sym,v in gtex.values() if len(v)==28) if t!='pancreas')
    def profile(k):
        a=np.log1p([gtex[k][1][t] for t in extras])
        a-=a.mean()
        return a/max(np.linalg.norm(a),1.e-15)
    lookup={name[k]:k for k in keys}
    Z=np.stack([profile(k) for k in map(lookup.get,anchors)])
    raw=[]
    tissues=sorted(next(v for sym,v in gtex.values() if len(v)==28))
    for i,k in enumerate(keys):
        if 'pancreas' not in gtex[k][1] or name[k] in anchors:continue
        if len(gtex[k][1])!=28 or len(hpa[k][1])!=40:continue
        h,hs=spec(hpa[k][1])
        gt,gs=spec(gtex[k][1])
        islet,acinar,duct=[sc[k][1]['pancreatic '+t+' cells'] for t in ['islet','acinar','duct']]
        if h<1 or gt<1:continue
        rho=Z@profile(k)
        pit=gtex[k][1]['pituitary gland']
        sal=gtex[k][1]['salivary gland']
        raw.append([name[k],k,h,hs,gt,gs,islet,acinar,duct,score[i],pit,sal,(pit+1)/(sal+1),
                    rho[:8].mean()-rho[8:].mean(),i,[gtex[k][1][t] for t in tissues]])
        raw[-1].append(round(float(big[i]),10))
    print('detected',len(raw))
    return raw,P,Q,previous


METHODS=['HPA','GTEx','Geneformer','Gland ratio','Bulk neighbours','Geneformer 316M']
KEYS=[3,5,9,12,13,16]

def hit(x,ratio=2,floor=10):
    return x[6]>=floor and x[6]>=ratio*max(x[7],x[8])

def evaluate(x,key,ratio=2,floor=10):
    ordered=sorted(x,key=lambda v:(-v[key],v[1]))
    yes=[int(hit(v,ratio,floor)) for v in ordered]
    high=[int(v[7]>=10 and v[7]>=2*max(v[6],v[8])) for v in ordered]
    n=sum(yes)
    # Average precision grouped at tied scores.
    tp=ap=0
    import itertools
    count=0
    for _,group in itertools.groupby(range(len(yes)),lambda i:ordered[i][key]):
        group=list(group)
        count+=len(group)
        matched=sum(yes[k] for k in group)
        tp+=matched
        ap+=matched*tp/count
    return dict(N=len(x),islet=n,hits=[sum(yes[:j]) for j in (10,25,50,100)],
                acinar25=sum(high[:25]),AP=round(ap/n,5) if n else None)

if __name__=="__main__":
    rows,P,Q,previous=run()
    out=ROOT/'results'
    out.mkdir(exist_ok=True)
    stats={}
    union=set()
    for c in [3,5]:
        pool=[v for v in rows if v[c]>=1]
        union.update(v[1] for v in pool)
        series='HPA' if c==3 else 'GTEx'
        for ratio,floor in [(2,10),(2,1),(5,10),(2,50)]:
            label=f'{series}-{ratio}-{floor}'
            stats[label]={method:evaluate(pool,key,ratio,floor) for method,key in zip(METHODS,KEYS)}
            if floor==10 and ratio==2:print(label,stats[label])
    sample=[v for v in rows if v[1] in union]
    for v in sample:
        # Keep raw scores for ranking. Round only exported cosines.
        v[9]=round(float(v[9]),10)
        v[13]=round(float(v[13]),10)
    ablate=[]
    for j in range(16):
        for v in sample:
            i=v[14]
            e=P[i] if j>=8 else np.delete(P[i],j)
            f=Q[i] if j<8 else np.delete(Q[i],j-8)
            v.append(float(e.mean()-f.mean()))
        ablate.append(evaluate([v for v in sample if v[3]>=1],-1)['hits'][1])
        for v in sample:v.pop()
    # Freeze ranks, then change only the cell reference.
    legacy=[]
    for v in sample:
        if v[1] not in previous:continue
        old=previous[v[1]][1]
        keys=['Pancreatic endocrine cells','Exocrine glandular cells','Ductal cells']
        if not all(t in old for t in keys):continue
        values=[old[t] for t in keys]
        legacy.append(v[:6]+values+v[9:17])
        v.extend(values)
    for c in [3,5]:
        pool=[v for v in legacy if v[c]>=1]
        label=('HPA' if c==3 else 'GTEx')+'-legacy'
        stats[label]={method:evaluate(pool,key) for method,key in zip(METHODS,KEYS)}
        print(label,len(pool),[v['hits'][1] for v in stats[label].values()])
    print('Leave one anchor out:',ablate)
    stats['leave_one_seed_out_hits25']=ablate
    stats['eligible']=len(rows)
    stats['union']=len(sample)
    (out/'checks.json').write_text(json.dumps(stats,indent=2)+'\n')
    with (out/'genes.csv').open('w',newline='') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow("symbol ensembl hpa_pancreas hpa_ratio gtex_pancreas gtex_ratio islet acinar duct geneformer pituitary salivary gland_ratio bulk_cosine geneformer316 legacy_endocrine legacy_exocrine legacy_duct".split())
        writer.writerows(v[:14]+v[16:] for v in sample)
    payload=json.dumps([v[:14]+v[16:] for v in sample],separators=(',',':'),allow_nan=False)
    (ROOT/'docs'/'profiles.js').write_text('window.pancreasRows='+payload+';\n')
