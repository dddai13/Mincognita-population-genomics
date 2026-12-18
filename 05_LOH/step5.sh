ID="$1"

python - "${ID}.controls.regions.bed.gz" <<'PY'
import gzip
import statistics
import sys

with gzip.open(sys.argv[1], "rt") as f:
    depths = sorted(float(line.split()[-1]) for line in f if line.strip())

if not depths:
    raise SystemExit("The input file contains no depth records")

print("Number of control genes:", len(depths))
print("Number of genes with zero depth:", sum(x == 0 for x in depths))
print("Median depth D:", statistics.median(depths))

for p in (10, 25, 75, 90):
    print(f"P{p}:", depths[int((len(depths)-1)*p/100)])
PY
