"""reduce_fimo_tsv.py -- reduce a full FIMO tsv to motif_id, sequence_name, start, stop, p-value (gzip), the format of the pool scan batches.
usage (WSL, stdlib only): python3 reduce_fimo_tsv.py <fimo.tsv> <out.tsv.gz>"""
import gzip, sys
n = 0
with open(sys.argv[1]) as f, gzip.open(sys.argv[2], "wt", compresslevel=1) as o:
    for line in f:
        if line.startswith("#") or line.startswith("motif_id") or not line.strip():
            continue
        c = line.rstrip("\n").split("\t")
        if len(c) < 8 or not c[3].isdigit():
            continue
        o.write("\t".join((c[0], c[2], c[3], c[4], c[7])) + "\n"); n += 1
print(n, "hits written")
