#!/usr/bin/env python3
"""
Make the test reference with planted variants: the E. coli ATCC 10798 reference (GCA_002087985.1)
with four substitutions, a 2 bp insertion and a 1 bp deletion in the target window of the test data
(NARG01000009.1:109900-110700). The test reads are of the same strain as the reference, so they
carry no variants of their own; against this reference every read shows the planted changes, and
variant calling has real calls to make (issue #11).

An insertion into the reference is a deletion in the reads and a deletion from it an insertion in
the reads. The indels are placed after the substitutions, so the substitutions keep their
coordinates, and on bases that cannot be shifted left, so every caller reports them at the same
position. The expected calls, in the coordinates of the new reference, are printed.

Usage: make_planted_variant_reference.py <original.fna.gz> <out.fna.gz>
"""

import gzip
import sys

CONTIG = "NARG01000009.1"
SUBSTITUTIONS = [110000, 110150, 110300, 110450]  # 1-based
INSERTION_AFTER = 110500  # 1-based; two bases are inserted after this base
DELETION_FROM = 110600  # 1-based, original coordinates: the first base from here not in a homopolymer
COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}
TRANSITION = {"A": "G", "G": "A", "C": "T", "T": "C"}


def read_fasta(path):
    names, seqs = [], {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                names.append(line[1:])
                seqs[names[-1]] = []
            else:
                seqs[names[-1]].append(line)
    return names, {n: "".join(s) for n, s in seqs.items()}


def main():
    names, seqs = read_fasta(sys.argv[1])
    header = next(n for n in names if n.split()[0] == CONTIG)
    s = list(seqs[header])

    expected = []  # (POS, REF, ALT) of the calls: REF from the new reference, ALT what the reads carry
    for i, pos in enumerate(SUBSTITUTIONS):
        original = s[pos - 1].upper()
        planted = TRANSITION[original] if i % 2 == 0 else COMPLEMENT[original]
        s[pos - 1] = planted
        expected.append((pos, planted, original))

    # the deletion first, so the insertion does not move it; a base that differs from both neighbours
    # makes an insertion in the reads that can not be shifted
    deletion = next(p for p in range(DELETION_FROM, DELETION_FROM + 50) if s[p - 2] != s[p - 1] != s[p])
    removed, anchor = s[deletion - 1].upper(), s[deletion - 2].upper()
    del s[deletion - 1]

    left = s[INSERTION_AFTER - 1].upper()
    right = s[INSERTION_AFTER].upper()
    # a deletion of the inserted bases from the reads can not be shifted when they differ from the
    # bases next to them
    inserted = next(a + b for a in "ACGT" for b in "ACGT" if a != b and a != right and b != left)
    s[INSERTION_AFTER:INSERTION_AFTER] = list(inserted)

    # the reads lack the inserted bases (a deletion) and carry the removed base (an insertion)
    expected.append((INSERTION_AFTER, left + inserted, left))
    expected.append((deletion - 1 + len(inserted), anchor, anchor + removed))
    seqs[header] = "".join(s)

    with gzip.GzipFile(sys.argv[2], "wb", mtime=0) as gz:
        for n in names:
            gz.write(f">{n}\n".encode())
            seq = seqs[n]
            for i in range(0, len(seq), 80):
                gz.write((seq[i : i + 80] + "\n").encode())

    print("expected calls (CHROM POS REF ALT, in the new reference):")
    for pos, ref, alt in expected:
        print(f"{CONTIG}\t{pos}\t{ref}\t{alt}")


if __name__ == "__main__":
    main()
