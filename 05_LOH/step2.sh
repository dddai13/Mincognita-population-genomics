ID=$1
python - ${ID}_MiB.collinearity MiB.bed ${ID}.bed \
    > ${ID}.resolved_controls.bed <<'PY'
import sys
from collections import defaultdict

collinearity, ref_bed, query_bed = sys.argv[1:]

def read_bed(path):
    records = {}
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            a = line.split()
            records[a[3]] = a[:4]
    return records

ref = read_bed(ref_bed)
query = read_bed(query_bed)

ref_to_query = defaultdict(set)
query_to_ref = defaultdict(set)

with open(collinearity) as f:
    for line in f:
        if not line.strip() or line.lstrip().startswith("#"):
            continue

        a = line.split(":", 1)[-1].split()
        if len(a) < 2:
            continue

        g1, g2 = a[:2]

        if g1 in ref and g2 in query:
            r, q = g1, g2
        elif g2 in ref and g1 in query:
            r, q = g2, g1
        else:
            continue

        ref_to_query[r].add(q)
        query_to_ref[q].add(r)

selected = set()
groups = 0

for r, queries in ref_to_query.items():
    if len(queries) != 3:
        continue

    if not all(len(query_to_ref[q]) == 1 for q in queries):
        continue

    selected.update(queries)
    groups += 1

for q in sorted(
    selected,
    key=lambda x: (query[x][0], int(query[x][1]), x)
):
    print("\t".join(query[q]))

print(
    f"保留 {groups} 个1:3对应组，{len(selected)} 个VW6基因",
    file=sys.stderr
)
PY
