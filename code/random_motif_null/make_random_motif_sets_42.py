#!/usr/bin/env python3
"""make_random_motif_sets.py -- random non-PPAR motif sets for a specificity null of the PPRE score.

Idea: the PPRE score is a count of predicted PPAR::RXR sites per promoter. If a score built in the same way from motifs of OTHER transcription
factors gives the same slopes in the snRNA-seq tests, the slopes are not specific to PPAR::RXR sites. The column-permuted PWMs used so far are not neutral
(they can create GC-rich patterns); real motifs of other factors, matched on width, information content and GC content, are a fairer comparison.

For each of K sets, every one of the 30 PPAR/RXR PWMs (the file used for the earlier control scans) is paired with one HOCOMOCO v11 human motif that
  - is not from a nuclear receptor (name list) and does not contain an AGGTCA-like half-site (best placement probability >= 0.02 is excluded),
  - has a width within +-2 of the PPAR/RXR motif, mean information content within +-20% and GC content within +-0.08,
  - is used at most once per set (the same pool motif may appear in different sets).
Output: rand_set01.meme ... rand_setKK.meme (motif ids <HOCOMOCO id>__RKK) and rand42_sets_pairs.tsv (which pool motif replaced which PPAR/RXR motif).
usage: make_random_motif_sets.py [K=200] [outdir=.] [ppar_meme=PPAR_RXR_30motifs_merged.meme] [pool_meme=HOCOMOCOv11_full_HUMAN_mono_meme_format.meme]"""
import math, os, random, re, sys

K = int(sys.argv[1]) if len(sys.argv) > 1 else 200
out = sys.argv[2] if len(sys.argv) > 2 else "."
ppar_f = sys.argv[3] if len(sys.argv) > 3 else "PPAR_RXR_30motifs_merged.meme"
pool_f = sys.argv[4] if len(sys.argv) > 4 else "HOCOMOCOv11_full_HUMAN_mono_meme_format.meme"
NR = re.compile(r"^(AR|ESR[12]|ESRR[ABG]|GCR|MCR|PRGR|NR\d\w+|HNF4[AG]|NDF\d?|PPAR[ADG]|RAR[ABG]|ROR[ABG]|RXR[ABG]|THA|THB|VDR|COT[12]|ERR\d|NUR\w*|SF1|LRH1|FXR|LXR\w*|NGFIB|NR\w+)_HUMAN", re.I)


def parse(path):
    src = open(path).read()
    head, *mots = re.split(r"\n(?=MOTIF )", src)
    res = []
    for m in mots:
        lines = m.rstrip("\n").split("\n")
        name = lines[0].split()[1]
        hdr = lines[1]
        rows = [[float(x) for x in l.split()] for l in lines[2:] if l.strip() and re.match(r"^\s*[0-9.]", l)]
        res.append({"name": name, "hdr": hdr, "rows": rows})
    return head, res


def ic(rows):
    return sum(2 + sum(p * math.log2(p) for p in r if p > 0) for r in rows) / len(rows)


def gc(rows):
    return sum(r[1] + r[2] for r in rows) / len(rows)


def halfsite(rows):                              # best placement probability of AGGTCA on either strand
    best = 0.0
    idx = {"A": 0, "C": 1, "G": 2, "T": 3}
    for word in ("AGGTCA", "TGACCT"):
        for s in range(len(rows) - 5):
            p = 1.0
            for j, b in enumerate(word):
                p *= rows[s + j][idx[b]]
            best = max(best, p)
    return best


head, ppar = parse(ppar_f)
_, pool = parse(pool_f)
pool = [m for m in pool if not NR.match(m["name"]) and halfsite(m["rows"]) < 0.02]
for m in ppar + pool:
    m["w"], m["ic"], m["gc"] = len(m["rows"]), ic(m["rows"]), gc(m["rows"])
print(f"{len(ppar)} PPAR/RXR motifs; pool of {len(pool)} non-nuclear-receptor motifs without an AGGTCA half-site")
os.makedirs(out, exist_ok=True)
pairs = ["set\tppar_motif\tppar_width\tppar_IC\tppar_GC\tpool_motif\tpool_width\tpool_IC\tpool_GC"]
for k in range(1, K + 1):
    rng = random.Random(20261124 * 1000 + k)
    used, lines = set(), [head.rstrip("\n"), ""]
    for a in rng.sample(ppar, len(ppar)):
        cand = [m for m in pool if m["name"] not in used and abs(m["w"] - a["w"]) <= 2 and abs(m["ic"] - a["ic"]) <= 0.2 * a["ic"] and abs(m["gc"] - a["gc"]) <= 0.08]
        if not cand:                             # relax: nearest by a combined distance
            cand = sorted((m for m in pool if m["name"] not in used), key=lambda m: abs(m["w"] - a["w"]) / 4 + abs(m["ic"] - a["ic"]) / a["ic"] + abs(m["gc"] - a["gc"]) / 0.08)[:5]
        b = rng.choice(cand)
        used.add(b["name"])
        pairs.append(f"{k}\t{a['name']}\t{a['w']}\t{a['ic']:.2f}\t{a['gc']:.2f}\t{b['name']}\t{b['w']}\t{b['ic']:.2f}\t{b['gc']:.2f}")
        nsites = re.search(r"nsites=\s*(\d+)", b["hdr"])
        lines += [f"MOTIF {b['name']}__R{k:03d} ", f"letter-probability matrix: alength= 4 w= {b['w']} nsites= {nsites.group(1) if nsites else 100} E= 0"]
        lines += ["  ".join(f"{x:.6f}" for x in r) for r in b["rows"]] + [""]
    open(os.path.join(out, f"rand42_set{k:03d}.meme"), "w").write("\n".join(lines) + "\n")
open(os.path.join(out, "rand42_sets_pairs.tsv"), "w").write("\n".join(pairs) + "\n")
print(f"wrote {K} sets of {len(ppar)} motifs to {out}")
