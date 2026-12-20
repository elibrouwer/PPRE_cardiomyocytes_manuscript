#!/usr/bin/env python3
"""100 column-permuted copies of the 42 real motifs (the same rule as the 5 permuted copies of step 6: the columns of every motif are put in a random order, new seeds).
The base composition of every motif stays the same, only the order of the positions is lost.
usage: python make_shuffles.py <real.meme> <output folder>      -> s001.meme ... s100.meme"""
import sys, os, re, random

src, out = sys.argv[1:3]
os.makedirs(out, exist_ok=True)
head = "MEME version 4\n\nALPHABET= ACGT\n\nstrands: + -\n\nBackground letter frequencies\nA 0.25 C 0.25 G 0.25 T 0.25\n"

motifs = []
for m in re.split(r"\n(?=MOTIF )", open(src).read())[1:]:
    lines = m.rstrip("\n").split("\n")
    rows = [l for l in lines[2:] if re.match(r"^\s*[0-9.]", l)]          # the rows of the probability matrix (one per position)
    motifs.append((lines[0].split()[1], lines[1], rows))
print(len(motifs), "motifs")

for k in range(1, 101):
    rng = random.Random(20261214 * 1000 + k)
    with open(os.path.join(out, "s%03d.meme" % k), "w") as fh:
        fh.write(head)
        for motif_id, header, rows in motifs:
            order = list(range(len(rows)))
            for _ in range(100):                                          # draw again if the order did not change
                rng.shuffle(order)
                if order != sorted(order):
                    break
            fh.write("\nMOTIF %s__S%03d\n%s\n%s\n" % (motif_id, k, header, "\n".join(rows[i] for i in order)))
print("written")
