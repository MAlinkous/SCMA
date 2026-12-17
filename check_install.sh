#!/usr/bin/env bash
# Keep this file at the SCMA project root, next to src/.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1

root=$(CDPATH= cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
src="$root/src"
if [[ ! -d "$src" ]]; then
    printf '[FAIL] Missing %s. Keep check_install.sh in the project root, next to src/.\n' "$src" >&2
    exit 1
fi
printf 'SCMA source directory: %s\n' "$src"

check() {
    local output
    if ! command -v "$1" >/dev/null 2>&1; then
        printf '[FAIL] %s is missing from PATH. Check the active environment.\n' "$1" >&2
        return 1
    fi
    if ! output=$("$@" 2>&1); then
        printf '[FAIL] %s\n%s\n' "$*" "$output" >&2
        return 1
    fi
    printf '[OK] %s\n' "$*"
}

check python --version
check STAR --version
check gzip --version
check zcat --version
check cutadapt --version
check java -version
check bbduk.sh --help
check fastp --version
check prinseq++ -v
check kraken2 --version

python - "$src" <<'PY'
import sys
from importlib import import_module
from importlib.metadata import version
from pathlib import Path

src = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(src))
print(f"Python executable: {sys.executable}")
for name in ("pandas", "numpy", "scipy", "scanpy", "anndata", "h5py"):
    import_module(name)
    print(f"[OK] {name} {version(name)}")

modules = ("readParaFile", "starRun", "qc", "reshapeFQ", "kraken2", "extractMicrobialReads", "kreport2mpa", "genus_count", "write_results")
for name in (*modules, "SCMA", "kmer_filter", "scma_decon"):
    path = src / f"{name}.py"
    if not path.is_file():
        raise SystemExit(f"[FAIL] Missing {path}")
for name in modules:
    import_module(name)
print("[OK] SCMA modules")
PY

for script in SCMA.py kmer_filter.py scma_decon.py; do
    check python "$src/$script" --help
done
printf 'SCMA installation check passed.\n'
