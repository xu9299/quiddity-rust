"""Build two clean releases and a separate counter with the two admission paths."""
import hashlib
import json
import os
from pathlib import Path
import subprocess as sp

root = Path.cwd()
tools = Path(__file__).resolve().parent
evidence = root.parent / "evidence"
programs = root.parent / "programs"
programs.mkdir(exist_ok=True)
versions = dict(base=os.environ["BASE"], candidate=os.environ["CANDIDATE"], count=os.environ["GITHUB_SHA"])

def git(*args):
    return sp.check_output(["git", *args], text=True).strip()

def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

assert git("rev-parse", "HEAD^") == versions["candidate"]
assert git("rev-parse", "HEAD^^") == versions["base"]
assert git("rev-parse", "HEAD^:src/features/plates.rs") == "a4bd791fe561085fd95427baf128cefac15cadb7"
assert git("diff", "--name-only", "HEAD^^", "HEAD^").splitlines() == ["CHANGELOG.md", "src/features/plates.rs"]
assert git("diff", "--name-only", "HEAD^", "HEAD", "--", "src").splitlines() == ["src/features/mod.rs", "src/features/plates.rs"]
assert not git("diff", "--name-only", "HEAD^^", "HEAD", "--", "Cargo.lock", "Cargo.toml", "tests", "crates")
assert git("rev-parse", "HEAD:tests/fixtures/corpus.json") == "45f69f5e69b20de53b583028b9d89c80ed5b77a1"
records = {}
for label, revision in versions.items():
    sp.run(["git", "switch", "--detach", revision], check=True)
    assert git("rev-parse", "HEAD") == revision and not git("status", "--porcelain")
    print("Building", label, revision, flush=True)
    cargo = ["cargo", "build", "--release", "--locked", "-p", "quiddity", "--lib", "--message-format=json-render-diagnostics"]
    build = sp.run(cargo, stdout=sp.PIPE, text=True, check=True)
    libs = {}
    for line in build.stdout.splitlines():
        item = json.loads(line)
        if item["reason"] != "compiler-artifact":
            continue
        name = item["target"]["name"]
        if name in ("haecceity", "quiddity"):
            libs[name] = next(Path(f) for f in item["filenames"] if f.endswith(".rlib"))
    exe = programs / label
    rustc = ["rustc", "--edition", "2024", "--test", "-C", "opt-level=3", "-L", "dependency=" + str(libs["haecceity"].parent)]
    for name, path in libs.items():
        rustc += ["--extern", f"{name}={path}"]
    sp.run(rustc + [str(tools / "capture.rs"), "-o", str(exe)], check=True)
    records[label] = dict(commit=revision, tree=git("rev-parse", "HEAD^{tree}"), driver=digest(tools / "capture.rs"), lock=digest("Cargo.lock"), exe=digest(exe), **{k:digest(p) for k,p in libs.items()})
    (evidence / "build.json").write_text(json.dumps(records, indent=2))
assert len({r["quiddity"] for r in records.values()}) == 3
assert len({r["haecceity"] for r in records.values()}) == 1
print(json.dumps(records, indent=2))
