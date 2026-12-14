#!/usr/bin/env python3
"""Localise les codons de résistance sur Pf3D7 et vérifie l'acide aminé de référence.

Sortie : ref/codons.tsv (gène, position aa, aa de référence, chromosome, 3 positions
génomiques dans l'ordre du codon, amplicon(s) couvrant le codon entier).
"""
import gzip

GENES = {  # gène : identifiant PF3D7
    "K13": "PF3D7_1343700", "CRT": "PF3D7_0709000", "MDR1": "PF3D7_0523000",
    "DHFR": "PF3D7_0417200", "DHPS": "PF3D7_0810800",
}
# gène : {position aa: aa de référence attendu chez 3D7}
CODONS = {
    "K13": {441: "P", 446: "F", 458: "N", 469: "C", 476: "M", 493: "Y", 539: "R",
            543: "I", 553: "P", 561: "R", 574: "P", 580: "C", 622: "R", 675: "A"},
    "CRT": {76: "K"},
    "MDR1": {86: "N", 184: "Y", 1246: "D"},
    "DHFR": {51: "N", 59: "C", 108: "S", 164: "I"},
    "DHPS": {437: "A", 540: "K", 581: "A", 613: "A"},
}
TABLE = {}
bases = "TCAG"
aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for i, a in enumerate(aas):
    TABLE[bases[i // 16] + bases[(i // 4) % 4] + bases[i % 4]] = a
COMP = str.maketrans("ACGT", "TGCA")

# Génome (chromosomes nécessaires seulement)
genome, nom, buf = {}, None, []
for ligne in open("ref/Pf3D7.fna"):
    if ligne.startswith(">"):
        if nom: genome[nom] = "".join(buf).upper()
        nom, buf = ligne[1:].split()[0], []
    else:
        buf.append(ligne.strip())
genome[nom] = "".join(buf).upper()

# Amplicons (BED, 0-based)
amplicons = [l.split("\t") for l in open("ref/pfsmarrter_amplicons.bed")]

# CDS depuis le GFF
cds = {g: [] for g in GENES}
with gzip.open("ref/Pf3D7.gff.gz", "rt") as f:
    for l in f:
        c = l.rstrip("\n").split("\t")
        if len(c) > 8 and c[2] == "CDS":
            for g, pid in GENES.items():
                if pid in c[8]:
                    cds[g].append((c[0], int(c[3]), int(c[4]), c[6]))

with open("ref/codons.tsv", "w") as out:
    out.write("gene\taa_pos\taa_ref\tchrom\tpos1\tpos2\tpos3\tstrand\tamplicons\n")
    for g, exons in cds.items():
        chrom, strand = exons[0][0], exons[0][3]
        exons.sort(key=lambda e: e[1])
        positions = [p for (_, s, e, _) in exons for p in range(s, e + 1)]  # 1-based
        if strand == "-":
            positions = positions[::-1]
        seq = "".join(genome[chrom][p - 1] for p in positions)
        if strand == "-":
            seq = seq.translate(COMP)
        prot = "".join(TABLE.get(seq[i:i + 3], "X") for i in range(0, len(seq) - 2, 3))
        print(f"{g}: {len(exons)} exons, {len(seq)} pb, {len(prot) - 1} aa, début {prot[:5]}, fin {prot[-1]}")
        for aa_pos, attendu in CODONS[g].items():
            p3 = positions[3 * (aa_pos - 1): 3 * aa_pos]
            ref = prot[aa_pos - 1]
            lo, hi = min(p3), max(p3)
            couv = [a[3] for a in amplicons if a[0] == chrom and int(a[1]) < lo and hi <= int(a[2])]
            marque = "OK" if ref == attendu else f"ERREUR (attendu {attendu})"
            print(f"  {g} {attendu}{aa_pos}: ref={ref} {marque}  amplicons: {','.join(couv) or 'AUCUN'}")
            out.write(f"{g}\t{aa_pos}\t{ref}\t{chrom}\t{p3[0]}\t{p3[1]}\t{p3[2]}\t{strand}\t{','.join(couv)}\n")
