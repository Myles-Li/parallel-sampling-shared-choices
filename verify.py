"""Check distribution contents, main examples and numerical transcriptions."""
from pathlib import Path
from hashlib import sha256
import subprocess, sys, json, math, statistics, re, random
from decision import local_sample

def integrity():
    for line in Path("SHA256SUMS").read_text().splitlines():
        digest,name=line.split("  ",1)
        assert sha256(Path(name).read_bytes()).hexdigest()==digest, name
    lean=Path("Choices.lean").read_text(encoding="utf8")
    assert not re.search(r"\b(sorry|admit|axiom|unsafe|sorryAx|native_decide)\b",lean)
    log=Path("axioms.txt").read_text()
    assert log.count("depends on axioms")==31==lean.count("#print axioms")
    for names in re.findall(r"\[(.*?)\]",log):
        assert set(names.split(", "))<={"propext","Classical.choice","Quot.sound"}
    print("integrity and static Lean checks OK (run Lean separately)")

def tables():
    data=[json.loads(l) for file in ["runs.jsonl","edges.jsonl"]
          for l in Path(file).read_text().splitlines()]
    manuscript=Path("paper.tex").read_text(encoding="utf8")
    assert not re.search("[\u4e00-\u9fff]|Anonymous|author:",manuscript)
    assert r"\author{}" in manuscript and "pdfauthor={}" in manuscript
    assert r"\usepackage[preprint]{jmlr2e}" in manuscript
    assert all(r"\label{th:%d}" % n in manuscript for n in (1,2,3,4))
    legacy=Path("paper.typ").read_text(encoding="utf8")
    assert set(re.findall(r'#link\("([^"]+)"',legacy))==set(re.findall(r'\\href\{([^}]+)\}',manuscript))
    def group(k,name,T):
        g=[x for x in data if x["kind"]==k and x["name"]==name and x["length"]==T]
        assert len(g)==3
        return g
    avg=statistics.mean
    def check_row(row):
        assert " & ".join(row).replace("%",r"\%")+r" \\" in manuscript,row
        assert ",".join("["+x+"]" for x in row) in legacy,row
    for name,k in zip(["Single","Independent","Global","Pairs","Fours","TT","Edge","Chain","Two stages"],
                       "single independent global pairs fours tt edge chain two".split()):
        p=group(k,"pg2009.txt",16)[0]["params"]
        row=[name,f"{p:,}"]+["%.3f"%avg(x["test"] for x in group(k,src,T))
                          for src in ["pg2009.txt","pg25852.txt"] for T in [8,16]]
        check_row(row)
        if k in ["global","pairs","fours","edge"]:
            row=[name]
            for i,src in enumerate(["copy","style"]):
                g=group(k,src,16)
                row.extend(["%.3f"%avg(x["test"] for x in g),
                            "%.1f%%"%(100*avg(x["consistent"][i] for x in g))])
            check_row(row)
    print("all 13 paper data rows recomputed")

def replay(file,expected):
    output=subprocess.check_output([sys.executable,"-B",file],text=True)
    assert output.splitlines()==Path(expected).read_text().splitlines(),file
    print(file,"matches",expected)

if __name__=="__main__":
    integrity()
    tables()
    for file,expected in [("finite.py","finite.txt"),("summary.py","table.txt"),
                          ("novel_summary.py","novel.txt")]:
        replay(file,expected)
    rng=random.Random(5)
    for n in range(1,55):
        for r in range(1,9):
            x=local_sample(n,r,.2,rng)
            assert len(x)==n and set(x)<={-1,1}
    print("432 sampler boundary cases OK")
    if "--numerical" in sys.argv:
        replay("check.py","results.txt")
        replay("local.py","local.txt")
