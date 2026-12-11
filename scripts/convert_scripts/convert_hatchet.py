#!/usr/bin/env python

import sys
from collections import defaultdict
from intervaltree import IntervalTree, Interval
from itertools import chain


"""
Converting HATCHet output format
Take the most aboundant clone as the solution
"""

def main():
    MIN_BLOCK = 1000
    MERGE_SIMILAR = True

    if len(sys.argv) != 2:
        print("Usage: convert_hatchet.py hatchet_bed")
        return 1

    print("#chrom\tstart\tend\tCN1\tCN2")
    chr_index = defaultdict(list)
    for line in open(sys.argv[1], "r"):
        if line.startswith("#"):
            continue
        fields = line.strip().split("\t")
        chrom, start, end = fields[0], int(fields[1]), int(fields[2])

        if end - start < MIN_BLOCK:
            continue

        num_clones = len(fields[6:]) // 2
        clone_freqs = [float(fields[7 + 2 * x]) for x in range(num_clones)]
        best_clone = clone_freqs.index(max(clone_freqs))
        cn1, cn2 = fields[6 + 2 * best_clone].split("|")
        #(cn1_a, cn2_a), frac_a = fields[6].split("|"), float(fields[7])
        #(cn1_b, cn2_b), frac_b = fields[8].split("|"), float(fields[9])
        #cn1 = round(int(cn1_a) * frac_a + int(cn1_b) * frac_b)
        #cn2 = round(int(cn2_a) * frac_a + int(cn2_b) * frac_b)
        #if frac_a > frac_b:
        #    cn1, cn2 = cn1_a, cn2_a
        #else:
        #    cn1, cn2 = cn1_b, cn2_b
        print(f"{chrom}\t{start}\t{end}\t{cn1}\t{cn2}")


if __name__ == "__main__":
    main()
