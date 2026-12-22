"""Mechanical reanalysis. No PyTorch or third-party dependencies."""
import json, sys
from statistics import mean, median
from pathlib import Path
from collections import defaultdict

def summarize(files):
    rows = [json.loads(l) for path in files for l in Path(path).read_text(encoding="utf-8-sig").splitlines()]
    print("trainings", len(rows))
    table = defaultdict(list)
    for r in rows:
        assert abs(min(r["hist"], key=lambda s:s[2])[3]-r["test"])<1e-5
        assert len(r["hist"])==6 and r["hist"][-1][0]==600
        table[r["name"],r["length"],r["seed"]].append(r)
    ag = defaultdict(list)
    for (name,T,seed), block in table.items():
        assert len({r["kind"] for r in block})==len(block)==9
        assert len({(r["sha256"],r["repeats"]) for r in block})==1
        # Compare last observed validation-selected scores under the smallest
        # full-run training budget in this cell. Wall clock includes updates only.
        budget=min(r["hist"][-1][1] for r in block)
        for r in block:
            within=[s for s in r["hist"] if s[1]<=budget]
            r["limited"]=min(within,key=lambda s:s[2])[3] if within else None
            ag[name,T,r["kind"]].append(r)
    assert len(rows)==216
    for name in ["copy","style","pg2009.txt","pg25852.txt"]:
        for T in (8,16):
            print(name,T,"repeats",ag[name,T,"single"][0]["repeats"])
            print("kind params avg bits  min  max  time-matched(bits,n) update(s) us1 us64 all-pairs all-same")
            for kind in "single independent global pairs fours tt edge chain two".split():
                rs=sorted(ag[name,T,kind],key=lambda r:r["seed"])
                assert [r["seed"] for r in rs]==[37,83,107]
                scores=[r["test"] for r in rs]
                time=[r["limited"] for r in rs if r["limited"] is not None]
                parts=[mean(scores),min(scores),max(scores),mean(time) if time else float("nan")]
                print("%-11s %7d"%(kind,rs[0]["params"]),
                      " ".join("%.4f"%v for v in parts),len(time),
                      "%.3f"%median(r["hist"][-1][1] for r in rs),
                      *(round(median(r["us"][i] for r in rs),1) for i in (0,1)),
                      *([round(mean(r["consistent"][i] for r in rs),4) for i in (0,1)]
                        if rs[0]["consistent"] else []))
    for kind in "single independent pairs fours tt edge chain two".split():
        diff=[]
        for (name,T,seed),block in sorted(table.items()):
            if not name.endswith(".txt"): continue
            z={r["kind"]:r for r in block}
            diff.append(z[kind]["test"]-z["global"]["test"])
        print(kind,"minus global (text, in name/length/seed order)",
              " ".join("%+.4f"%d for d in diff), "wins",sum(x<0 for x in diff))
if __name__=="__main__":
    summarize(sys.argv[1:] or ["runs.jsonl","edges.jsonl"])
