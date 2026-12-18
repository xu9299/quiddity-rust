"""Compare a fixed corpus in balanced pairs. Each call gets a fresh process."""
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess as sp
import time

def digest(b):
    return hashlib.sha256(b).hexdigest()

def inputs(source, corpus):
    manifest = json.loads((source/"tests/fixtures/corpus.json").read_bytes())["files"]
    assert len(manifest) == len({f["sha256"] for f in manifest}) == 181
    for entry in manifest:
        file = (corpus / entry["file"]).resolve()
        assert file.is_relative_to(corpus.resolve())
        raw = file.read_bytes()
        if digest(raw) != entry["sha256"]:
            assert file.suffix == ".gz" and digest(gzip.decompress(raw)) == entry["sha256"], entry
        entry["bytes_sha256"] = digest(raw)
    return manifest

def capture(exe, path, output, side, meter):
    env = dict(os.environ, PL_INPUT=str(path), PL_OUTPUT=str(output), PC_MODE=str(side))
    if meter:
        env["PL_METER"] = "1"
    else:
        env.pop("PL_METER", None)
    output.unlink(missing_ok=True)
    result = sp.run([str(exe), "--exact", "capture", "--nocapture"], env=env, stdout=sp.PIPE, stderr=sp.STDOUT, timeout=1800)
    text = result.stdout.decode(errors="replace")
    match = re.search(r"CALL (ok|err) (\d+) (\d+)", text)
    if result.returncode or not match or not output.is_file():
        raise RuntimeError(text[-1200:])
    data = output.read_bytes()
    state, ns, work = match.groups()
    d = dict(status=state, ns=int(ns), sha256=digest(data), size=len(data))
    if meter:
        stages = re.findall(r"plate_stage (\d+) (\d+)", text)
        d.update(work=int(work), stages=len(stages), projections=sum(int(s[1]) for s in stages))
        if state == "ok":
            payload = json.loads(data)
            d.update(has_evidence=payload.get("evidence") is not None,
                     evidence_error=payload.get("evidence_error") is not None)
            r = payload.get("recognition") or {}
            fp = r.get("fingerprints") or {}
            features = fp.get("features") or []
            d.update(faces=len(fp.get("faces") or []), plates=sum(str(f.get("id","")).startswith("plates/") for f in features))
    return d

def measure(meter):
    root = Path.cwd().resolve()
    destination = root.parent / "evidence"
    corpus = root.parent / "corpus"
    programs = root.parent / "programs"
    manifest = inputs(root, corpus)
    (destination/"inputs.json").write_text(json.dumps(manifest, indent=2))
    cpu = min(os.sched_getaffinity(0))
    os.sched_setaffinity(0, {cpu})
    print("Single logical CPU", cpu, "inputs", len(manifest), flush=True)
    key = "counts" if meter else "times"
    log = destination/(key + ".jsonl")
    existing = {(r["file"], r["round"], r["side"]):r for r in map(json.loads, log.read_bytes().splitlines())} if log.exists() else {}
    failures = []
    with log.open("a", encoding="utf8") as stream:
        for rnd in range(1 if meter else 4):
            start = time.monotonic()
            for i, entry in enumerate(manifest):
                name = entry["file"]
                order = (0, 1) if (rnd+i)%2 == 0 else (1, 0)
                for side in order:
                    if (name, rnd, side) in existing:
                        continue
                    label = "count" if meter else ("base", "candidate")[side]
                    try:
                        record = capture(programs/label, corpus/name, programs/"reply.txt", side, meter)
                    except Exception as err:
                        failures.append([name, rnd, side, str(err)])
                        print("ERROR", failures[-1], flush=True)
                        continue
                    row = dict(file=name, round=rnd, side=side, **record)
                    stream.write(json.dumps(row)+"\n")
                    stream.flush()
                if i%20 == 0 or i+1 == len(manifest):
                    print(key, rnd, i+1, round(time.monotonic()-start,1), flush=True)
            print("Completed", key, rnd, round(time.monotonic()-start,2), flush=True)
    if failures:
        (destination/(key+"-failed.json")).write_text(json.dumps(failures, indent=2))
        raise RuntimeError("Incomplete pairs")

if __name__ == "__main__":
    import sys
    measure(sys.argv[1] == "counts")
