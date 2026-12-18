import json
from pathlib import Path
import statistics as st
import sys

root = Path(sys.argv[1])
names = [a["file"] for a in json.loads((root/"inputs.json").read_bytes())]
def readings(phase):
    return {(a["file"],a["round"],a["side"]): a for a in map(json.loads,(root/(phase+".jsonl")).read_bytes().splitlines())}

counts, times = readings("counts"), readings("times")
table = {}
missing = []
for f in names:
    try:
        c = [counts[f, 0, j] for j in range(2)]
        t = [[times[f, i, j] for i in range(4)] for j in range(2)]
    except KeyError as key:
        missing.append(key.args[0])
        continue
    stable = len({(a["status"],a["sha256"]) for a in c+t[0]+t[1]}) == 1
    medians = [st.median(d["ns"] for d in block)*1e-6 for block in t]
    table[f] = dict(same=stable, status=c[0]["status"], evidence=c[0].get("has_evidence",False),
                    stages=c[0]["stages"], faces=c[0].get("faces"), plates=c[0].get("plates"),
                    calls=[r["projections"] for r in c], work=[r["work"] for r in c],
                    ms=medians, paired_ok=sum(a["sha256"]==b["sha256"] for a,b in zip(*t)),
                    faster=sum(a["ns"]>b["ns"] for a,b in zip(*t)))
def group(files):
    records = [table[f] for f in files]
    stats = dict(n=len(files), same=sum(r["same"] for r in records),
                 success=sum(r["status"]=="ok" for r in records),
                 evidence=sum(r["evidence"] for r in records),
                 ran_plates=sum(r["stages"]>0 for r in records),
                 had_calls=sum(r["calls"][0]>0 for r in records),
                 reported_plates=sum((r["plates"] or 0)>0 for r in records),
                 faster=sum(r["ms"][0]>r["ms"][1] for r in records))
    for k in ("calls","work","ms"):
        data = [r[k] for r in records]
        a,b = totals = [sum(p[j] for p in data) for j in range(2)]
        stats[k] = dict(totals=totals, saving_pct=100*(1-b/a) if a else None,
                        down=sum(x>y for x,y in data), same=sum(x==y for x,y in data), up=sum(x<y for x,y in data))
    stats["complete_pass_s"] = [[sum(times[f,i,j]["ns"] for f in files)*1e-9 for j in range(2)] for i in range(4)]
    return stats

savings = [f for f,r in table.items() if r["calls"][0]>r["calls"][1]]
out = dict(all=group(list(table)), affected=group(savings), others=group([f for f in table if f not in savings]),
           missing=missing, divergent=[f for f,r in table.items() if not r["same"]])
(root/"summary.json").write_text(json.dumps(out,indent=2))
(root/"table.json").write_text(json.dumps(table,indent=2))
print(json.dumps(out,indent=2))
assert len(counts)==362 and len(times)==1448 and len(table)==181 and not missing
assert not out["divergent"]
