"""Check replay and compare scores on windows absent from training."""
from pathlib import Path
from collections import defaultdict
from statistics import mean
import json
def read(path):
    return [json.loads(s) for s in Path(path).read_text(encoding="utf-8-sig").splitlines()]
runs={(r["name"],r["length"],r["seed"],r["kind"]):r for r in read("runs.jsonl")}
d=defaultdict(dict)
groups=defaultdict(list)
dev=[]
for row in read("novel.jsonl"):
    k=row["kind"]
    n,T,seed=row["name"],row["T"],row["seed"]
    old=runs[n,T,seed,k]
    assert row["sha256"]==old["sha256"] and row["n"]==2048-old["repeats"]
    assert len(row["val"])==6
    dev.extend(abs(s[2]-v) for s,v in zip(old["hist"],row["val"]))
    d[n,T,seed][k]=row["test"]
    groups[n,T,k].append(row["test"])
assert len(d)==12 and all(len(v)==4 for v in d.values()) and len(dev)==288
print("maximum absolute validation difference",max(dev))
for k in ["global","fours","chain","two"]:
    print(k,*("%.5f"%mean(groups[n,T,k]) for n in ["pg2009.txt","pg25852.txt"] for T in [8,16]))
    if k!="global":
        a=[v[k]-v["global"] for v in d.values()]
        print("wins",sum(x<0 for x in a),"range %.6f %.6f"%(min(a),max(a)))
