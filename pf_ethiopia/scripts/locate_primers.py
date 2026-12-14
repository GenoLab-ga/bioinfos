#!/usr/bin/env python3
"""Localise les amorces PfSMARRTer sur Pf3D7 (recherche exacte) et écrit le BED des amplicons."""
import gzip, sys

def revcomp(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]

def read_fasta(path):
    seqs, name, buf = {}, None, []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name: seqs[name] = "".join(buf).upper()
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    seqs[name] = "".join(buf).upper()
    return seqs

def find_all(seq, pat):
    i = seq.find(pat)
    while i != -1:
        yield i
        i = seq.find(pat, i + 1)

def hits(genome, primer):
    """Retourne [(chrom, start, end, strand)] ; strand '-' = revcomp trouvé sur le brin +."""
    out = []
    for chrom, seq in genome.items():
        out += [(chrom, i, i + len(primer), "+") for i in find_all(seq, primer)]
        rc = revcomp(primer)
        out += [(chrom, i, i + len(rc), "-") for i in find_all(seq, rc)]
    return out

genome = read_fasta(sys.argv[1])
bed = open(sys.argv[3], "w")
for line in open(sys.argv[2]):
    name, f, r = line.rstrip("\n").split("\t")
    hf, hr = hits(genome, f), hits(genome, r)
    pairs = [(a, b) for a in hf for b in hr
             if a[0] == b[0] and a[3] != b[3]
             and 0 < abs(max(a[1], b[1]) - min(a[2], b[2])) + (a[2]-a[1]) + (b[2]-b[1]) < 1000]
    if len(pairs) != 1:
        print(f"[WARN] {name}: {len(hf)} hit(s) F, {len(hr)} hit(s) R, {len(pairs)} paire(s)", file=sys.stderr)
        continue
    a, b = pairs[0]
    start, end = min(a[1], b[1]), max(a[2], b[2])
    bed.write(f"{a[0]}\t{start}\t{end}\t{name}\t{end-start}\t{a[3]}\n")
    print(f"{name}\t{a[0]}:{start+1}-{end}\t{end-start} bp")
