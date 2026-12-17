"""Check the Lean citations in Parts I–VIII and rebuild the formal proofs."""
import argparse
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT / "lean/affine_toda"
TOKEN = re.compile(r"`(Toda\.[\w.]+|lean/affine_toda/[^`]+\.lean)`")


def citations():
    # The small static check also runs on machines without Lean or Lake.
    audited = {}
    for report in PROJECT.glob("audit*.txt"):
        for name in re.findall(r"^'([^']+)' (?:depends on|does not depend on)", report.read_text(), re.M):
            if name in audited:
                raise ValueError(f"duplicate audit entry {name}")
            audited[name] = report
    source = {}
    for path in PROJECT.glob("*/*.lean"):
        text = path.read_text()
        ns = ".".join(re.findall(r"^namespace (\S+)", text, re.M))
        for thm in re.findall(r"^theorem ([\w.]+)", text, re.M):
            name = ns + "." + thm
            if name in source:
                raise ValueError(f"duplicate theorem {name}")
            source[name] = path.relative_to(ROOT).as_posix()
    if not source or source.keys() != audited.keys():
        raise ValueError(f"theorems and reports differ {source.keys() ^ audited.keys()}")

    count = 0
    for path in sorted(ROOT.glob("part[1-8]-*/*.qmd")):
        for number, line in enumerate(path.read_text().splitlines(), 1):
            where = f"{path.name}:{number}"
            pending = []
            found = False
            for token in TOKEN.findall(line):
                if token.startswith("Toda."):
                    pending.append(token)
                    continue
                if not (ROOT / token).is_file():
                    raise ValueError(f"{where} missing {token}")
                for name in pending:
                    if source.get(name) != token:
                        raise ValueError(f"{where} {name} belongs in {source.get(name)}, cited in {token}")
                    count += 1
                    found = True
                pending.clear()
            if pending or (line.startswith("**Formal proof.**") and not found and
                           line != "**Formal proof.** None."):
                raise ValueError(f"{where} missing theorem or source file")
    if not count:
        raise ValueError("no Lean citations found")
    print(f"PASS {count} theorem citations in Parts I–VIII, {len(source)} audited declarations", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--links-only", action="store_true", help="check citations without compiling Lean")
    args = parser.parse_args()
    try:
        citations()
    except (OSError, ValueError) as error:
        sys.exit(f"FAIL {error}")
    if not args.links_only:
        sys.exit(subprocess.call([sys.executable, "-u", "verify.py"], cwd=PROJECT))


if __name__ == "__main__":
    main()
