#!/usr/bin/env python

import sys
from collections import defaultdict
from intervaltree import IntervalTree, Interval
from itertools import chain


"""
Converting HATCHet output format
"""


def main():
    MIN_BLOCK = 1000
    MERGE_SIMILAR = True

    if len(sys.argv) != 2:
        print("Usage: convert_purple.py purple_bed")
        return 1

    print("#chrom\tstart\tend\tCN1\tCN2")
    chr_index = defaultdict(list)
    for line in open(sys.argv[1], "r"):
        if line.startswith("#"):
            continue
        if line.startswith("chrom"):
            continue

        fields = line.strip().split("\t")
        chrom, start, end = fields[0], int(fields[1]), int(fields[2])
        cn1, cn2 = round(float(fields[14])), round(float(fields[15]))

        if chr_index[chrom] and (chr_index[chrom][-1][2] == cn1 and chr_index[chrom][-1][3] == cn2):
            chr_index[chrom][-1] = (chr_index[chrom][-1][0], end, cn1, cn2)
        else:
            chr_index[chrom].append((start, end, cn1, cn2))

    for chrom in chr_index:
        for start, end, cn1, cn2 in chr_index[chrom]:
            print(f"{chrom}\t{start}\t{end}\t{cn1}\t{cn2}")


if __name__ == "__main__":
    main()
