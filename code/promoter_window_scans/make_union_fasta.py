"""Cuts the merged promoter windows (union_windows_pad25.bed, made by export_windows.R, UCSC chromosome names) out of the Ensembl primary assembly
(not repeat-masked, 194 sequences), the same genome that was scanned in step 2.
Sequence name = <ucsc chromosome>|<start of the window, 0-based>, so that a FIMO hit can be placed on the genome again.
Windows on alt/fix patches have no counterpart in the primary assembly and get no hits (as in the scan of step 2).
usage: python make_union_fasta.py <Homo_sapiens.GRCh38.dna.primary_assembly.fa> <union_windows_pad25.bed> <union_pad.fa>"""
import re, sys

fa, bed, out = sys.argv[1:4]

seq, name = {}, None
for line in open(fa):
    if line[0] == ">":
        name = line[1:].split()[0]
        seq[name] = []
    else:
        seq[name].append(line.strip())
seq = {k: "".join(v) for k, v in seq.items()}


def ensembl_name(ucsc):
    c = ucsc[3:]
    if c in {str(i) for i in range(1, 23)} | {"X", "Y"}:
        return c
    if c == "M":
        return "MT"
    if c.endswith("_alt") or c.endswith("_fix"):
        return None
    m = re.match(r"(?:\w+?_)?([A-Z]+\d+)v(\d+)", c)          # chrUn_GL000195v1 -> GL000195.1
    return f"{m.group(1)}.{m.group(2)}" if m else None


written = skipped = 0
with open(out, "w") as o:
    for line in open(bed):
        chrom, start, end = line.split()[:3]
        key = ensembl_name(chrom)
        if key is None or key not in seq:
            skipped += 1
            continue
        o.write(f">{chrom}|{start}\n{seq[key][int(start):int(end)]}\n")
        written += 1
print("windows written", written, "skipped (alt/fix or missing)", skipped)
