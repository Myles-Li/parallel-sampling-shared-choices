"""Rerun the main contrasts on the same weights, excluding exact train windows."""
import sys,json
from pathlib import Path
import bench
from bench import t

if __name__=="__main__":
    root=Path(sys.argv[1])
    for name in ["pg2009.txt","pg25852.txt"]:
        for T in [8,16]:
            V,tr,va,te,sha=bench.dataset(name,T,root)
            buf=tr[:,0].numpy().tobytes()+tr[-1,1:].numpy().tobytes()
            ok=t.tensor([x.byte().numpy().tobytes() not in buf for x in te])
            for seed in [37,83,107]:
                for k in ["global","fours","chain","two"]:
                    z=bench.fit((V,tr,va,te[ok],sha),seed,k,600)
                    print(json.dumps(dict(name=name,T=T,seed=seed,kind=k,sha256=sha,
                                      n=int(ok.sum()),test=z["test"],val=[s[2] for s in z["hist"]])),flush=True)
