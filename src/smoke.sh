#!/usr/bin/env bash
set -euo pipefail
exe="$(realpath "$1")"
cfg="$(realpath "$2")"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
for case in small gaussian misspecified local adaptive; do
  mkdir "$tmp/$case"
  (cd "$tmp/$case"; "$exe" "$cfg/$case.in" > run.log 2>&1 || { cat run.log; exit 1; })
done
python3 - "$tmp" <<'PY'
import csv, math, pathlib, sys
root = pathlib.Path(sys.argv[1])
expected = {
    "small": [10,11,12,13,21,22,23,0],
    "gaussian": [10,11,12,13,21,22,23,0],
    "misspecified": [10,11,12,13,21,22,23,0],
    "local": [11,13,21,23],
    "adaptive": [13,23],
}
for name, modes in expected.items():
    d = root/name
    rows = list(csv.DictReader((d/"diagnostics.csv").open()))
    actual = [int(r["mode"]) for r in rows if int(r["mode"]) >= 0]
    assert actual == modes, (name, actual)
    assert len({r["case"] for r in rows}) == len(rows)
    for r in rows:
        for k,v in r.items():
            if k not in {"case","covariance_used"}:
                assert math.isfinite(float(v)), (name,k,v)
    residuals = list(csv.DictReader((d/"residuals.csv").open()))
    nc=len(modes)+3
    assert len(residuals)==nc*(nc+1)//2
    assert all(abs(float(r["mean_rms"]))<1e-12 and abs(float(r["std_rms"]))<1e-12
               for r in residuals if r["case_a"]==r["case_b"])
    assert (d/"experiment_used.in").exists()
    if name=="small":
        assert (d/"ensemble_21.dat").exists()
        assert (d/"observations.dat").exists()
        lines=(d/"solutions.dat").read_text().splitlines()
        s=next(i for i,l in enumerate(lines) if 'T="Std Dev"' in l)
        vals=[float(x) for l in lines[s+1:] for x in l.split()]
        # Grid indices, truth spread, first-guess spread, prior spread.
        assert len(vals)==64*(nc+1)
        assert max(abs(v-1.0) for v in vals[3*64:4*64])<1e-12
    else:
        assert not (d/"solutions.dat").exists()
    if name=="gaussian":
        assert rows[2]["case"]=="10_diag"
        assert rows[2]["covariance_used"]=="sampled_diagonal_only"
    if name=="misspecified":
        assert rows[2]["covariance_used"]=="prescribed_diagonal"
# Matched and misspecified covariance experiments must have the same
# realized truth, prior and observations (including the actual prior spread).
g=list(csv.DictReader((root/"gaussian"/"diagnostics.csv").open()))
m=list(csv.DictReader((root/"misspecified"/"diagnostics.csv").open()))
assert g[:2]==m[:2], "covariance configuration changed the prior or observations"
print("PASS: 5 configurable experiment smoke tests")
PY
