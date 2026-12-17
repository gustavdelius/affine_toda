"""Clean Lean 4.36 verification. Run from the project with dependencies built."""
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_COMPLETED
from graphlib import TopologicalSorter
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
from time import perf_counter

ROOT = Path(__file__).resolve().parent
os.chdir(ROOT)
AUDITS = {"LeeYang": "Audit", "TodaClassical": "AuditClassical",
          "TodaExact": "AuditExact", "TodaMatrices": "AuditMatrices",
          "TodaSpectral": "AuditSpectral", "TodaAnalysis": "AuditAnalysis", "TodaProof": "AuditProof", "TodaFluctuation": "AuditFluctuation", "TodaResolvent": "AuditResolvent", "TodaContinuum": "AuditContinuum", "TodaNet": "AuditNet", "TodaDet": "AuditDet", "TodaSheet": "AuditSheet", "TodaHeat": "AuditHeat",
          "TodaGeneration": "AuditGeneration", "TodaSchatten": "AuditSchatten", "TodaSector": "AuditSector", "TodaChannel": "AuditChannel", "TodaWell": "AuditWell", "TodaFredholm": "AuditFredholm", "TodaMultiplicity": "AuditMultiplicity", "TodaProduct": "AuditProduct"}
RECORDS = {"LeeYang": "audit.txt", "TodaClassical": "audit-classical.txt"}
EXACT_HASH = "1a72e9f84db26061220ae2464bd0564420841e09eda1cc6fb4e184eec969c951"
MATRICES_HASH = "c9513f1716bcd4c78a333f6e2d0e65a8ff25d7b757b2451af5f567acd71b591c"
SPECTRAL_HASH = "28e76a689ae810007d8fb6088d98bf9eb2aa2bab570a9d284c408cff4f1665f2"
ANALYSIS_HASH = "ce2399c7928dc3eaf9682f10cb97be4f4bd0c6621e7fa24553333583986881fb"
PROOF_HASH = "f408def4d0a409d6a7b24af1f84aebe965ccfc2b45d5d7278fd3adf37b7f41af"
FLUCTUATION_HASH = "14e382f29aa02ae52ba927fd14283e4b4aeb001c14be6d27ae402746f3ddab16"
RESOLVENT_HASH = "786f1d8e2143c4a864a6d42ac1bcfbaa3e016bdad548a3fa83b7203fc3933104"
CONTINUUM_HASH = "956bff3e59984e538b3ecec2f1a4b0c01146fb4f521275424563d9cb0d975fd1"
NET_HASH = "bd72de268c63df79216dd62bfa9a36500dff6a101794a468a54044e25d6fbc19"
DET_HASH = "69e364725b72ec2eb706c63f3160aeda5a555df7c29fff5455578658e6a845d6"
SHEET_HASH = "cb5a993f1ddb164c3af5f58f039b58bfef3d76b609b652a459dc1f28ab286be6"
HEAT_HASH = "1248d21c4d9f2f22ca3dd8bf063ab44fcc5888a2c508c4022e0450228dccfc9e"
GENERATION_HASH = "26c59d27a758891fb337beea5f21fb07e51d20e3b1c6a19de8331144afaa193e"
SCHATTEN_HASH = "8d4dd8c3561028025d95246045f1e1e350a992227e4fdba63638dacf0b5724f6"
SECTOR_HASH = "4a648ff1b62325a75c510f458483f8cceb8e4f6f4f5db9706cc5f8639013431b"
CHANNEL_HASH = "8f3c361e99a69eb5fc7dfb7df6e37937797fd7851a86fd80f3980d8f967c85f9"
WELL_HASH = "a89819e0675d9572e4e5e3a8107a516223dcdbb4989fcc421803d43d33e3ab37"
FREDHOLM_HASH = "0b7f810bde06c086d7b6307bf9188ad0e1287ca7d7c172c34794cff230a3e67f"
MULTIPLICITY_HASH = "232cd798b80b5d0cc911aaecec818be420ba0dd5cc1657dd940970996f6a3d5f"
PRODUCT_HASH = "364da92a43cf0787f96611bc035284209fc9043c0469808230403afadde53c84"
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
OPTIONS = ["lean", "-j1", "-DautoImplicit=false", "-DwarningAsError=true"]


def run(*cmd):
    result = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if result.returncode:
        print(result.stdout)
        raise SystemExit(f"FAIL {' '.join(map(str, cmd))}")
    return result.stdout


def compile_module(name, path, tmp):
    target = tmp / path.with_suffix(".olean")
    target.parent.mkdir(exist_ok=True)
    cmd = [*OPTIONS, "-o", target, path]
    start = perf_counter()
    stats = ""
    if sys.platform == "linux" and name in {"TodaMatrices.SixBraid", "TodaMatrices.SixJimbo"}:
        with tempfile.TemporaryFile() as out:
            with subprocess.Popen(cmd, stdout=out, stderr=subprocess.STDOUT) as proc:
                _, status, usage = os.wait4(proc.pid, 0)
                proc.returncode = os.waitstatus_to_exitcode(status)
                if proc.returncode:
                    out.seek(0)
                    print(out.read().decode())
                    raise SystemExit("FAIL " + name)
        stats = f", peak RSS {usage.ru_maxrss} KiB, {path.stat().st_size} source bytes"
    else:
        run(*cmd)
    print(f"PASS {name} ({perf_counter() - start:.2f}s{stats})", flush=True)


def clean_build(files, tmp):
    # Only dependencies and sources compiled in this run may supply imports.
    graph = TopologicalSorter()
    for name, path in files.items():
        imports = re.findall(r"^(?:public )?import ([\w.]+)", path.read_text(), re.M)
        graph.add(name, *(m for m in imports if m in files))
    graph.prepare()
    pending = {}
    count = min(8, max(1, int(os.environ.get("LEAN_NUM_THREADS", "3"))))
    with ThreadPoolExecutor(max_workers=count) as pool:
        while graph.is_active():
            for name in graph.get_ready():
                job = pool.submit(compile_module, name, files[name], tmp)
                pending[job] = name
            for job in wait(pending, return_when=FIRST_COMPLETED).done:
                job.result()
                graph.done(pending.pop(job))


def check_audit(group, audit, files):
    names = set()
    for name, path in files.items():
        if name.split(".")[0] != group:
            continue
        src = path.read_text()
        thms = re.findall(r"^theorem ([\w.]+)", src, re.M)
        if not thms:
            continue
        if group == "LeeYang":
            ns = "Toda.LeeYang" + (".Particle" if path.stem == "Particle" else "")
        else:
            [ns] = re.findall(r"^namespace (Toda\.\w+)$", src, re.M)
        names.update(ns + "." + thm for thm in thms)
    out = run(*OPTIONS, audit + ".lean")
    rows = re.findall(r"^'([^']+)' depends on axioms: \[([^\]]*)\]$", out, re.M)
    rows.extend((name, "") for name in re.findall(
        r"^'([^']+)' does not depend on any axioms$", out, re.M))
    if (not names or {name for name, _ in rows} != names or len(rows) != len(names)
            or any(set(deps.split(", ")) - ALLOWED - {""} for _, deps in rows)
            or (group in RECORDS and out != Path(RECORDS[group]).read_text())
            or (group == "TodaExact" and sha256(out.encode()).hexdigest() != EXACT_HASH)
            or (group == "TodaMatrices" and sha256(out.encode()).hexdigest() != MATRICES_HASH)
            or (group == "TodaSpectral" and sha256(out.encode()).hexdigest() != SPECTRAL_HASH)
            or (group == "TodaAnalysis" and sha256(out.encode()).hexdigest() != ANALYSIS_HASH)
            or (group == "TodaProof" and sha256(out.encode()).hexdigest() != PROOF_HASH)
            or (group == "TodaFluctuation" and sha256(out.encode()).hexdigest() != FLUCTUATION_HASH)
            or (group == "TodaResolvent" and sha256(out.encode()).hexdigest() != RESOLVENT_HASH)
            or (group == "TodaContinuum" and sha256(out.encode()).hexdigest() != CONTINUUM_HASH)
            or (group == "TodaNet" and sha256(out.encode()).hexdigest() != NET_HASH)
            or (group == "TodaDet" and sha256(out.encode()).hexdigest() != DET_HASH)
            or (group == "TodaSheet" and sha256(out.encode()).hexdigest() != SHEET_HASH)
            or (group == "TodaHeat" and sha256(out.encode()).hexdigest() != HEAT_HASH)
            or (group == "TodaGeneration" and sha256(out.encode()).hexdigest() != GENERATION_HASH)
            or (group == "TodaSchatten" and sha256(out.encode()).hexdigest() != SCHATTEN_HASH)
            or (group == "TodaSector" and sha256(out.encode()).hexdigest() != SECTOR_HASH)
            or (group == "TodaChannel" and sha256(out.encode()).hexdigest() != CHANNEL_HASH)
            or (group == "TodaWell" and sha256(out.encode()).hexdigest() != WELL_HASH)
            or (group == "TodaFredholm" and sha256(out.encode()).hexdigest() != FREDHOLM_HASH)
            or (group == "TodaMultiplicity" and sha256(out.encode()).hexdigest() != MULTIPLICITY_HASH)
            or (group == "TodaProduct" and sha256(out.encode()).hexdigest() != PRODUCT_HASH)):
        print(out)
        raise SystemExit("FAIL axiom audit " + group)
    if group == "TodaProduct":
        print(out, end="")
    print("PASS", group, len(rows), "theorems, audit coverage and axiom allowlist")


def verify():
    version = run("lean", "--version")
    if "version 4.36.0," not in version:
        raise SystemExit("FAIL " + version)
    print("PASS", version.strip())
    packages = Path(sys.argv[1] if len(sys.argv) > 1 else ".lake/packages").resolve()
    paths = []
    for pkg in json.loads(Path("lake-manifest.json").read_text())["packages"]:
        directory = packages / pkg["name"]
        rev = run("git", "-C", directory, "rev-parse", "HEAD").strip()
        if rev != pkg["rev"]:
            raise SystemExit(f"FAIL {pkg['name']} revision {rev}")
        paths.append(str(directory / ".lake/build/lib/lean"))
    print("PASS", len(paths), "pinned dependencies")
    files = {group: Path(group + ".lean") for group in AUDITS}
    for group in AUDITS:
        for path in sorted(Path(group).glob("*.lean")):
            files[group + "." + path.stem] = path
    with tempfile.TemporaryDirectory(dir=ROOT) as tmp:
        os.environ["LEAN_PATH"] = os.pathsep.join([tmp, *paths])
        clean_build(files, Path(tmp))
        for group, audit in AUDITS.items():
            check_audit(group, audit, files)
        print(run(*OPTIONS, "AuditSize.lean").strip())


if __name__ == "__main__":
    verify()
