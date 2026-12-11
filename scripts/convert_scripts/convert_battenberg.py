#!/usr/bin/env python

import sys
from collections import defaultdict
from intervaltree import IntervalTree, Interval
from itertools import chain


"""
Converting Battenberg output format
Only considers solution A.
Since Battenberg reports up to two subclonal states, sum those together
"""


def main():
    MIN_DST = 1000
    MIN_BLOCK = 1000
    MERGE_SIMILAR = True

    if len(sys.argv) != 2:
        print("Usage: convert_battenberg.py battenberg_bed")
        return 1

    print("#chrom\tstart\tend\tCN1\tCN2")
    chr_index = defaultdict(list)
    for line in open(sys.argv[1], "r"):
        if line.startswith("#"):
            continue

        fields = line.strip().split("\t")
        if fields[0] == "chr":
            continue
        chrom, start, end = fields[0], int(fields[1]), int(fields[2])

        def _to_float(xx):
            if xx == "NA":
                return 0
            return float(xx)
        nMaj1_A, nMin1_A, frac1_A, nMaj2_A, nMin2_A, frac2_A = map(_to_float, fields[7:13])
        cn1 = round(nMaj1_A * frac1_A + nMaj2_A * frac2_A)
        cn2 = round(nMin1_A * frac1_A + nMin2_A * frac2_A)
        #if fields[7] == 'NA' or fields[8] == 'NA':
        #    continue
        #cn1, cn2 = round(float(fields[7])), round(float(fields[8]))

        if chr_index[chrom] and (chr_index[chrom][-1][2] == cn1 and chr_index[chrom][-1][3] == cn2) and \
                start - chr_index[chrom][-1][1] < MIN_DST:
            chr_index[chrom][-1] = (chr_index[chrom][-1][0], end, cn1, cn2)
        else:
            chr_index[chrom].append((start, end, cn1, cn2))

    for chrom in chr_index:
        for start, end, cn1, cn2 in chr_index[chrom]:
            print(f"{chrom}\t{start}\t{end}\t{cn1}\t{cn2}")


if __name__ == "__main__":
    main()
