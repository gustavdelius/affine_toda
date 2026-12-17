#!/bin/bash
# Run Mathlib on the compute node's SSD, staging only archives through Lustre.
set -euo pipefail
umask 077
base="$HOME/scratch/affine-toda-lean"
snapshot=$PWD
slot="$base/ssd/$1"
shift
mkdir -p "$slot"
export LEAN_NUM_THREADS="${SLURM_CPUS_PER_TASK:?}" GIT_TERMINAL_PROMPT=0
echo "Job $SLURM_JOB_ID on $(hostname) with $LEAN_NUM_THREADS CPUs in $snapshot"
date -u
work=$(mktemp -d "${TMPDIR:-/tmp}/toda-$SLURM_JOB_ID.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
export XDG_CACHE_HOME="$work/cache" MATHLIB_CACHE_DIR="$work/cache/mathlib"
# Mathlib's static curl defaults to a different distribution's CA path.
export CURL_CA_BUNDLE=/etc/pki/tls/certs/ca-bundle.crt
export SSL_CERT_FILE="$CURL_CA_BUNDLE"
v=$(sed -n 's|^leanprover/lean4:v||p' lean-toolchain)
name="lean-$v-linux.tar.zst"
archive="$base/ssd/$name"
if [[ ! -s $archive ]]; then
    curl --fail --location --silent --show-error --retry 2 --max-time 300 \
        "https://releases.lean-lang.org/lean4/v$v/$name" -o "$work/$name"
    if [[ $v == 4.35.0 ]]; then
        hash=7289597a44543246c9227b8cae501767e095ce17f6d448b95fc4a8dc97268f6d
    elif [[ $v == 4.36.0 ]]; then
        hash=2b7ab1ed8b92d2e6abfaf41344823b510064dbc9c0260cac73eb496ab2dea6eb
    else
        hash=$(curl -fsSL "https://api.github.com/repos/leanprover/lean4/releases/tags/v$v" |
            python3 -c 'import json,sys; print(next(a["digest"].split(":")[1] for a in json.load(sys.stdin)["assets"] if a["name"] == sys.argv[1]))' "$name")
    fi
    echo "$hash  $work/$name" | sha256sum -c -
    cp "$work/$name" "$archive.$SLURM_JOB_ID"
    mv "$archive.$SLURM_JOB_ID" "$archive"
fi
mkdir "$work/toolchain" "$work/project"
zstd -qdc "$archive" | tar xf - --strip-components=1 -C "$work/toolchain"
export PATH="$work/toolchain/bin:$PATH"
lean --version
lake --version
cp -R . "$work/project/"
cd "$work/project"
mkdir -p .lake
if [[ -s $slot/deps.zst ]]; then
    echo 'Restoring dependency archive'
    zstd -qdc "$slot/deps.zst" | tar xf -
fi
if [[ -s mathlib-imports ]] && ! cmp -s mathlib-imports .lake/saved-imports; then
    # Bundled Clang requires newer glibc than Viking. Link the Lean-generated
    # C for the cache tool against the official Lean libraries with system GCC.
    lake build +Cache.Main:c
    # Tau Ceti adds transitive Mathlib imports beyond the project's own.
    python3 - <<'PY' > "$work/roots"
from pathlib import Path
import re
todo = Path("mathlib-imports").read_text().splitlines()
seen = set()
while todo:
    name = todo.pop()
    if name in seen:
        continue
    seen.add(name)
    if name.startswith("TauCeti."):
        path = Path(".lake/packages/TauCeti", *name.split(".")).with_suffix(".lean")
        todo.extend(re.findall(r"(?m)^[ \t]*(?:(?:public|meta) +)*import +(?:all +)?((?:Mathlib|TauCeti)[.\w]*)", path.read_text()))
    elif name.startswith("Mathlib"):
        print(name)
PY
    mapfile -t imports < "$work/roots"
    lib="$work/toolchain/lib/lean"
    mapfile -d '' sources < <(find .lake/packages/mathlib/.lake/build/ir/Cache -name '*.c' ! -name Test.c -print0)
    gcc -O0 -I"$work/toolchain/include" "${sources[@]}" \
        .lake/packages/batteries/.lake/build/ir/Batteries/Tactic/OpenPrivate.c \
        -L"$lib" -Wl,-rpath,"$lib" -lLake_shared -lleanshared -lleanshared_1 \
        -lleanshared_2 -lInit_shared -o "$work/cache-tool"
    lake env "$work/cache-tool" get "${imports[@]}"
    mapfile -t tau < <(sed -n 's/^TauCeti\./+TauCeti./p' mathlib-imports)
    if (( ${#tau[@]} )); then lake build "${tau[@]}"; fi
    cp mathlib-imports .lake/saved-imports
    tar cf - .lake/packages .lake/config .lake/saved-imports | zstd -q -1 -T2 > "$slot/deps.$SLURM_JOB_ID"
    mv "$slot/deps.$SLURM_JOB_ID" "$slot/deps.zst"
fi
# Lake checks changed sources. Guard against deleted modules that could
# otherwise still be importable through an old .olean.
previous="$slot/project-$(sha256sum lakefile.toml | cut -c1-16).zst"
if [[ -s $previous ]]; then
    echo 'Restoring project artifacts'
    zstd -qdc "$previous" | tar xf -
    while IFS= read -r -d '' obj; do
        src=${obj#.lake/build/lib/lean/}
        if [[ ! -f ${src%.olean}.lean ]]; then
            echo 'Module removed or moved, starting a clean project build'
            mv .lake/build "$work/unused"
            break
        fi
    done < <(find .lake/build/lib/lean -name '*.olean' -print0)
fi
if [[ -s check-file ]]; then
    echo "Checking $(cat check-file)"
    time lake lean "$(cat check-file)" -- -DwarningAsError=true
    exit 0
fi
targets=()
audits=()
for arg in "$@"; do
    if [[ $arg = Audit*.lean ]]; then audits+=("$arg"); else targets+=("$arg"); fi
done
date -u
time lake --no-ansi build "${targets[@]}"
[[ -d .lake/build ]] && tar cf - .lake/build | zstd -q -1 -T2 > "$slot/artifacts.$SLURM_JOB_ID"
[[ ! -f "$slot/artifacts.$SLURM_JOB_ID" ]] || mv "$slot/artifacts.$SLURM_JOB_ID" "$previous"
for file in "${audits[@]}"; do
    echo "Checking $file"
    lake env lean -DwarningAsError=true "$file" | tee "$VIKING_OUT/$file.log"
    if grep -Fq 'sorryAx' "$VIKING_OUT/$file.log"; then exit 1; fi
done
date -u
