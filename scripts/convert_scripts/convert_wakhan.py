#!/usr/bin/env python

import sys
from collections import defaultdict
from intervaltree import IntervalTree, Interval
from itertools import chain


"""
Wakhan outputs two bed files, one for each haplotype
Here we combine it into one and synchronize block boundaries
"""


def parse_wakhan_bed(file):
    chr_index = defaultdict(IntervalTree)
    for line in open(file, "r"):
        if line.startswith("#"):
            continue

        fields = line.strip().split("\t")
        chr_id, start, end, coverage, cn = fields[0], int(fields[1]), int(fields[2]), float(fields[3]), int(float(fields[4]))
        chr_index[chr_id].add(Interval(start, end, (cn, coverage)))

    return chr_index


def main():
    MIN_BLOCK = 1000
    MERGE_SIMILAR = True

    if len(sys.argv) != 3:
        print("Usage: convert_wakhan.py wakhan_bed_1 wakhan_bed_2")
        return 1

    wakhan_hp1, wakhan_hp2 = sys.argv[1], sys.argv[2]

    intervals_hp1 = parse_wakhan_bed(wakhan_hp1)
    intervals_hp2 = parse_wakhan_bed(wakhan_hp2)

    print("#chrom\tstart\tend\tCN1\tCN2\tcov1\tcov2")

    for chrom in intervals_hp1:
        breakpoints = set()
        for interval in chain(intervals_hp1[chrom], intervals_hp2[chrom]):
            breakpoints.add(interval[0])
            breakpoints.add(interval[1])

        sorted_bp = sorted(list(breakpoints))
        new_intervals = []
        for bp_1, bp_2 in zip(sorted_bp[:-1], sorted_bp[1:]):
            if bp_2 - bp_1 < MIN_BLOCK:
                continue

            mid_point = (bp_2 + bp_1) // 2
            if not intervals_hp1[chrom][mid_point] or not intervals_hp2[chrom][mid_point]:
                continue

            old_hp1 = list(intervals_hp1[chrom][mid_point])[0]
            old_hp2 = list(intervals_hp2[chrom][mid_point])[0]
            new_intervals.append((bp_1, bp_2, old_hp1[2][0], old_hp2[2][0], old_hp1[2][1], old_hp2[2][1]))

        if MERGE_SIMILAR:
            merged_intervals = []
            for i in new_intervals:
                if not merged_intervals or merged_intervals[-1][2:4] != i[2:4]:
                    merged_intervals.append(i)
                else:
                    updated_int = (merged_intervals[-1][0], i[1], i[2], i[3],
                                   (i[4] + merged_intervals[-1][4]) // 2, (i[5] + merged_intervals[-1][5]) // 2)
                    merged_intervals[-1] = updated_int

            new_intervals = merged_intervals

        for i in new_intervals:
            print(f"{chrom}\t{i[0]}\t{i[1]}\t{i[2]}\t{i[3]}\t{i[4]}\t{i[5]}")


if __name__ == "__main__":
    main()
