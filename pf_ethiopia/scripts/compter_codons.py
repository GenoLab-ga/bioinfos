#!/usr/bin/env python3
"""Compte les codons observés à chaque position de résistance, pour chaque échantillon.

Usage : compter_codons.py liste_runs.txt sortie.tsv
Chaque fragment (nom de read) est compté une seule fois par codon.
"""
import sys
import pysam

QUAL_MIN = 20

# Table génétique
bases = "TCAG"
aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
TABLE = {}
for i, a in enumerate(aas):
    TABLE[bases[i // 16] + bases[(i // 4) % 4] + bases[i % 4]] = a
COMP = str.maketrans("ACGT", "TGCA")

# Codons à compter (ref/codons.tsv)
codons = []
for ligne in list(open("ref/codons.tsv"))[1:]:
    gene, aa_pos, aa_ref, chrom, p1, p2, p3, brin, amp = ligne.rstrip("\n").split("\t")
    codons.append((gene, int(aa_pos), chrom, [int(p1), int(p2), int(p3)], brin))

sortie = open(sys.argv[2], "w")
sortie.write("run\tgene\taa_pos\tcodon\taa\tn_fragments\n")

for run in [l.strip() for l in open(sys.argv[1]) if l.strip()]:
    bam = pysam.AlignmentFile(f"aln/{run}.bam", "rb")
    for gene, aa_pos, chrom, positions, brin in codons:
        vus = set()          # fragments déjà comptés
        compte = {}
        debut, fin = min(positions), max(positions)
        for read in bam.fetch(chrom, debut - 1, fin):
            if read.query_name in vus or read.is_secondary or read.is_supplementary:
                continue
            # Position génomique (0-based) -> indice dans le read
            carte = {rp: qp for qp, rp in read.get_aligned_pairs() if qp is not None and rp is not None}
            if not all((p - 1) in carte for p in positions):
                continue     # le read ne couvre pas les 3 bases du codon
            qp = [carte[p - 1] for p in positions]
            if min(read.query_qualities[i] for i in qp) < QUAL_MIN:
                continue
            codon = "".join(read.query_sequence[i] for i in qp)   # dans l'ordre pos1,pos2,pos3
            if brin == "-":
                codon = codon.translate(COMP)                     # pos1 est le 1er nt du codon (déjà ordonné)
            vus.add(read.query_name)
            compte[codon] = compte.get(codon, 0) + 1
        for codon, n in sorted(compte.items(), key=lambda x: -x[1]):
            sortie.write(f"{run}\t{gene}\t{aa_pos}\t{codon}\t{TABLE.get(codon, 'X')}\t{n}\n")
    bam.close()
    print("OK", run, flush=True)
sortie.close()
