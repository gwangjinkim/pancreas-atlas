"""Validate all offline explorer data, rankings and default results with only Python."""
import csv, json, math
from pathlib import Path
root=Path(__file__).parent
checks=json.loads((root/'results/checks.json').read_text())
raw=(root/'docs/profiles.js').read_text()
assert raw.startswith('window.pancreasRows=')
data=json.loads(raw.strip().split('=',1)[1].rstrip(';'))
with (root/'results/genes.csv').open() as f:
    rows=list(csv.reader(f))[1:]
assert [[*r[:2],*map(float,r[2:])] for r in rows]==data
assert len(data)==len(set(v[1] for v in data))==checks['union']
assert all(len(v)==18 and all(map(math.isfinite,v[2:])) for v in data)
for v in data:
    assert math.isclose((v[10]+1)/(v[11]+1),v[12])
    assert min(v[2],v[4])>=1 and max(v[3],v[5])>=1
for source,column in [('HPA',3),('GTEx',5)]:
    group=[v for v in data if v[column]>=1]
    for key,offset,ratio,floor in [('2-10',6,2,10),('2-1',6,2,1),('5-10',6,5,10),('2-50',6,2,50),('legacy',15,2,10)]:
        results=checks[source+'-'+key]
        for (ranker,stats),j in zip(results.items(),[3,5,9,12,13,14],strict=True):
            ordered=sorted(group,key=lambda v:(-v[j],v[1]))
            labels=[v[offset]>=floor and v[offset]>=ratio*max(v[offset+1:offset+3]) for v in ordered]
            assert len(ordered)==stats['N'] and sum(labels)==stats['islet']
            assert [sum(labels[:n]) for n in (10,25,50,100)]==stats['hits'],(source,key,ranker)
            precision=0.
            for score in {row[j] for row,y in zip(ordered,labels) if y}:
                chosen=[y for row,y in zip(ordered,labels) if row[j]>=score]
                tied=sum(row[j]==score and y for row,y in zip(ordered,labels))
                precision+=tied*sum(chosen)/len(chosen)
            assert abs(precision/sum(labels)-stats['AP'])<0.00001
assert [v['hits'][1] for v in checks['HPA-2-10'].values()][:5]==[0,0,3,6,4]
print('OK: CSV, web payload, 60 rankings, 240 cutoffs and average precision.')
