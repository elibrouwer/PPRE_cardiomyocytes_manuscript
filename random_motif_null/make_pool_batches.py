"""make_pool_batches.py -- write the pool motifs used by the random sets (rand42_sets_pairs.tsv) as small MEME batch files for one FIMO scan each.
Every random set is a combination of pool motifs; scanning each pool motif once and combining the stored hits gives exactly the hits of a scan of the whole set (FIMO scores each motif independently).
usage: make_pool_batches.py <pairs.tsv> <pool_meme> <outdir> [motifs_per_batch=6]"""
import re, sys, os
pairs, pool_f, out = sys.argv[1], sys.argv[2], sys.argv[3]
per = int(sys.argv[4]) if len(sys.argv) > 4 else 6
used = []
for l in open(pairs).read().splitlines()[1:]:
    m = l.split("\t")[5]
    if m not in used: used.append(m)
src = open(pool_f).read()
head, *mots = re.split(r"\n(?=MOTIF )", src)
by = {m.split("\n")[0].split()[1]: m for m in mots}
os.makedirs(out, exist_ok=True)
nb = 0
for i in range(0, len(used), per):
    nb += 1
    open(os.path.join(out, f"pool_batch{nb:03d}.meme"), "w", newline="\n").write(head.rstrip("\n") + "\n\n" + "\n".join(by[m].rstrip("\n") + "\n" for m in used[i:i + per]))
open(os.path.join(out, "pool_motifs_used.txt"), "w", newline="\n").write("\n".join(used) + "\n")
print(len(used), "pool motifs in", nb, "batches")
