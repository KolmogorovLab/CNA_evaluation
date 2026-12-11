#!/usr/bin/env python3

import os
import sys
import bisect
from collections import namedtuple, defaultdict
import numpy as np
import scipy.stats
import scipy.signal


CnaSegment = namedtuple("CnaSegment", ["chrom", "start", "end", "cn1", "cn2"])
SegmentData = namedtuple("SegmentData", ["chrom", "start", "end", "cn1", "cn2", "cov1", "cov2", "positions"])
HetSnp = namedtuple("HetSnp", ["chrom", "pos", "cov1", "cov2"])
RegTuple = namedtuple("RegTuple", ["slope", "intercept"])


def parse_cna(file):
    print("Parsin CNA profile")
    segments_chr = defaultdict(list)
    for line in open(file, "r"):
        if line.startswith("#"):
            continue

        fields = line.strip().split("\t")
        chrom, start, end, cn1, cn2 = \
                fields[0], int(fields[1]), int(fields[2]), int(fields[3]), int(fields[4])
        segments_chr[chrom].append(CnaSegment(chrom, start, end, cn1, cn2))

    return segments_chr


def parse_snps(file):
    print("Parsing hets coverage")
    hets_chr = defaultdict(list)
    for line in open(file, "r"):
        if line.startswith("#"):
            continue

        fields = line.strip().split("\t")
        hets_chr[fields[0]].append(HetSnp(fields[0], int(fields[1]), int(fields[2]), int(fields[3])))

    for chrom in hets_chr:
        hets_chr[chrom].sort(key=lambda x: x[1])

    return hets_chr


def linreg_model(segment_data_chr):
    #Whole-genome CN linear model
    total_xx = []
    total_yy = []
    centered_vals = []
    for chrom in segment_data_chr:
        for seg in segment_data_chr[chrom]:
            cov_fst = seg.cov1
            cov_snd = seg.cov2
            if (seg.cn1 > seg.cn2) != (np.median(seg.cov1) > np.median(seg.cov2)):
                cov_fst, cov_snd = cov_snd, cov_fst

            total_xx.extend([seg.cn1] * len(seg.cov1) + [seg.cn2] * len(seg.cov2))
            total_yy.extend(cov_fst + cov_snd)

            med1 = np.median(seg.cov1)
            med2 = np.median(seg.cov2)
            centered_vals.extend([x - med1 for x in seg.cov1])
            centered_vals.extend([x - med2 for x in seg.cov2])

    regression = scipy.stats.linregress(total_xx, total_yy)
    std_dev = np.std(centered_vals)

    print("Linear model")
    print(regression)
    cov_examples = [round(i * regression.slope + regression.intercept, 2) for i in range(1, 5)]
    print("CN1\tCN2\tCN3\tCN4")
    print("\t".join(map(str, cov_examples)))
    print("Standard deviation:", std_dev)
    print("")

    return regression


def peak_model(segment_data_chr):
    """
    Estimates CN=1 coverage
    """
    total_xx = []
    #total_yy = []
    for chrom in segment_data_chr:
        for seg in segment_data_chr[chrom]:
            cov_fst = seg.cov1
            cov_snd = seg.cov2
            if (seg.cn1 > seg.cn2) != (np.median(seg.cov1) > np.median(seg.cov2)):
                cov_fst, cov_snd = cov_snd, cov_fst

            if not seg.cn1 == 0:
                total_xx.extend([x / seg.cn1 for x in cov_fst])
            if not seg.cn2 == 0:
                total_xx.extend([x / seg.cn2 for x in cov_snd])

    counts, bins = np.histogram(total_xx, bins=np.arange(0, 500))
    mode_bin_index = np.argmax(counts[5:]) + 5  #skip first 5
    mode_bin_center = (bins[mode_bin_index] + bins[mode_bin_index + 1]) / 2
    #mode_bin_center = bins[mode_bin_index]
    #print(bins[mode_bin_index], bins[mode_bin_index + 1])
    #print(counts[mode_bin_index], counts[mode_bin_index + 1])

    regression = RegTuple(mode_bin_center, 0)

    print("Simple peak model")
    print("Median: ", np.median(total_xx))
    print("Mode: ", mode_bin_center)
    cov_examples = [round(i * regression.slope + regression.intercept, 2) for i in range(1, 5)]
    print("CN1\tCN2\tCN3\tCN4")
    print("\t".join(map(str, cov_examples)))
    print("")

    return regression

def correlate(cna_segments, snp_index):
    print("Computing whole-genome linear model")
    segment_data_chr = defaultdict(list)
    for chrom in cna_segments:
        starts = [x.pos for x in snp_index[chrom]]
        for seg in cna_segments[chrom]:
            if seg.cn1 == 0 and seg.cn2 == 0:   #centromere
                continue

            snp_start = bisect.bisect_left(starts, seg.start)
            snp_end = bisect.bisect_right(starts, seg.end)
            if snp_end - snp_start < 1:
                continue

            hp1_cov = [x.cov1 for x in snp_index[chrom][snp_start:snp_end]]
            hp2_cov = [x.cov2 for x in snp_index[chrom][snp_start:snp_end]]
            positions = [x.pos for x in snp_index[chrom][snp_start:snp_end]]

            #min/maj phasing simulation
            #if np.mean(hp1_cov) < np.mean(hp2_cov):
            #    hp1_cov, hp2_cov = hp2_cov, hp1_cov

            segment_data_chr[chrom].append(SegmentData(chrom, seg.start, seg.end, seg.cn1,
                                                       seg.cn2, hp1_cov, hp2_cov, positions))

    #regression = linreg_model(segment_data_chr)
    regression = peak_model(segment_data_chr)

    return segment_data_chr, regression


"""
def average_by(sequence, bin_size):
    new_vals = []
    for i in range(len(sequence) // bin_size + 1):
        new_vals.append(np.mean(sequence[i * bin_size : (i + 1) * bin_size]))
    return new_vals
"""


def score(segment_data, reg_model, chr_names):
    all_coverage = []
    for chrom in segment_data:
        for seg in segment_data[chrom]:
            all_coverage.extend(seg.cov1)
            all_coverage.extend(seg.cov2)
    median_hp_cov = np.median(all_coverage)

    print(f"Hets model agreement rate")
    print("Median haplotype coverage:", median_hp_cov)
    print("")
    print(f"chr\tnum_segments\tSE\tCE")

    """
    #hets in agreement with coverage (higher-better)
    def matching_score(matched_segments, chrom):
        num_fit = 0
        total_hets = 0
        for (seg_cov, hets_cov, alt_cov, positions) in matched_segments:
            seg_fit = 0
            model = reg_model.slope * seg_cov + reg_model.intercept
            hets_cov = average_by(hets_cov, 50)
            for c in hets_cov:
                if model - reg_model.slope / 2 < c and c < model + reg_model.slope / 2:
                #if model - std_dev / 2 < c and c < model + std_dev / 2:
                    num_fit += 1
                    seg_fit += 1
                    #print("Ye", pos, c, a)
                #else:
                #    print("No", pos, c, a)
            #print(chrom, positions[0], positions[-1] - positions[0], len(positions), seg_cov, seg_fit / len(hets_cov),
            #      np.mean(hets_cov) / reg_model.slope)
            total_hets += len(hets_cov)

        return num_fit / total_hets
    """

    #distance from model mean (lower-better)
    def matching_score(matched_segments, chrom):
        all_distances = []
        for (seg_cov, hets_cov, alt_cov, positions) in matched_segments:
            model = max(reg_model.slope * seg_cov + reg_model.intercept, 0)
            block_dst = []
            for c, a in zip(hets_cov, alt_cov):
                #dst = (2 * (c - model) / (model + c + 0.001)) ** 2
                dst = ((c - model) / median_hp_cov) ** 2
                #dst = (c - model) ** 2
                #dst = c - model
                all_distances.append(dst)
                block_dst.append(dst)
            #dst = (np.median(hets_cov) - model) ** 2
            #all_distances.append(dst)

            #block_score = np.sqrt(np.mean(block_dst))
            #score_med = np.sqrt(np.median(block_dst))
            #print(chrom, positions[0], positions[-1] - positions[0], len(hets_cov), seg_cov, block_score, score_med,
            #      np.mean(hets_cov) / reg_model.slope)

        #remove highest 5% as outliers
        q95 = np.quantile(all_distances, 0.95)
        filt_95 = [x for x in all_distances if x < q95]
        all_distances = filt_95
        return np.sqrt(np.mean(all_distances)), all_distances
        #return np.mean(all_distances), all_distances

    all_block = []
    all_chrom = []
    chrom_block = []
    chrom_chrom = []
    total_segments = 0
    tricky_chrom = []

    
    chrom_sorted = ["chr" + str(x) for x in range(1, 23)]
    if chr_names:
        chrom_sorted = chr_names.split(",")
    for chrom in chrom_sorted:
        if not segment_data[chrom]: ##TODO: sometimes whole chromosome is set to 0, should enalize that
            continue
        all_het1 = sum((s.cov1 for s in segment_data[chrom]), [])
        all_het2 = sum((s.cov2 for s in segment_data[chrom]), [])
        all_cn1 = sum(([s.cn1] * len(s.cov1) for s in segment_data[chrom]), [])
        all_cn2 = sum(([s.cn2] * len(s.cov2) for s in segment_data[chrom]), [])
        all_cn1_model = [reg_model.slope * c + reg_model.intercept for c in all_cn1]
        all_cn2_model = [reg_model.slope * c + reg_model.intercept for c in all_cn2]

        #chr_flip = (np.mean(all_cn1) > np.mean(all_cn2)) != (np.mean(all_het1) > np.mean(all_het2))
        dst_cis = sum(abs(x - y) for (x,y) in zip(all_het1, all_cn1_model)) + sum(abs(x - y) for (x,y) in zip(all_het2, all_cn2_model))
        dst_trans = sum(abs(x - y) for (x,y) in zip(all_het2, all_cn1_model)) + sum(abs(x - y) for (x,y) in zip(all_het1, all_cn2_model))
        chr_flip_dst = dst_trans < dst_cis
        #print(chrom, chr_flip, chr_flip_dst, np.mean(all_cn1), np.mean(all_cn2))

        #flipping block-by-block
        matched_segments = []
        for seg in segment_data[chrom]:
            cov_fst = seg.cov1
            cov_snd = seg.cov2
            if (seg.cn1 > seg.cn2) != (np.median(seg.cov1) > np.median(seg.cov2)):
                cov_fst, cov_snd = cov_snd, cov_fst
            matched_segments.append((seg.cn1, cov_fst, cov_snd, seg.positions))
            matched_segments.append((seg.cn2, cov_snd, cov_fst, seg.positions))
        score_block, het_scores = matching_score(matched_segments, chrom)
        chrom_block.append(score_block)
        all_block.extend(het_scores)

        #flipping whole chromosome
        matched_segments = []
        for seg in segment_data[chrom]:
            cov_fst = seg.cov1
            cov_snd = seg.cov2
            if chr_flip_dst:
                cov_fst, cov_snd = cov_snd, cov_fst
            matched_segments.append((seg.cn1, cov_fst, cov_snd, seg.positions))
            matched_segments.append((seg.cn2, cov_snd, cov_fst, seg.positions))
        score_chrom, het_scores = matching_score(matched_segments, chrom)
        chrom_chrom.append(score_chrom)
        all_chrom.extend(het_scores)

        num_seg = len(segment_data[chrom])
        total_segments += num_seg
        if score_chrom > 1.2 * score_block:
            tricky_chrom.append(chrom)
        print(f"{chrom}\t{num_seg}\t{score_block:.4}\t{score_chrom:.4}")

    #mean_block_dst = np.mean(all_block)
    #mean_chr_dst = np.mean(all_chrom)
    mean_block_dst = np.sqrt(np.mean(all_block))
    mean_chr_dst = np.sqrt(np.mean(all_chrom))
    median_block_dst = np.median(chrom_block)
    median_chrom_dst = np.median(chrom_chrom)
    q75_block = np.quantile(chrom_block, 0.75)
    q75_chrom = np.quantile(chrom_chrom, 0.75)

    chrom_local_03 = len([s for s in chrom_block if s > 0.3])
    chrom_global_03 = len([s for s in chrom_chrom if s > 0.3])
    #chrom_local_05 = len([s for s in chrom_block if s > 0.5])
    #chrom_global_05 = len([s for s in chrom_chrom if s > 0.5])

    print("")
    print(f"Total segments:\t\t{total_segments}")
    print("Genome-level statistics")
    print(f"\tSegment error (SE):\t{mean_block_dst:.4}")
    print(f"\tChromosome error (CE):\t{mean_chr_dst:.4}")

    print("\nChromosome-level statistics")
    print(f"\tSE Q50:\t{median_block_dst:.4}")
    print(f"\tCE Q50:\t{median_chrom_dst:.4}")

    print(f"\tSE Q75:\t{q75_block:.4}")
    print(f"\tCE Q75:\t{q75_chrom:.4}")

    print("\nNumber of chromosomes with")
    print(f"\tSE >0.3:\t{chrom_local_03}")
    print(f"\tCE >0.3:\t{chrom_global_03}")
    #print(f"Chr. >0.5 local: {chrom_local_05}")
    #print(f"Chr. >0.5 global: {chrom_global_05}")

    print("Chrom. with switches:", tricky_chrom)

    #print("All chrom. phased error:", " ".join(map(lambda x: f"{x:.4}",chrom_chrom)))

    return total_segments, mean_block_dst, mean_chr_dst, median_block_dst, median_chrom_dst, q75_block, q75_chrom


def benchmark(profile_bed, hets_bed, cn1_model, quiet):
    if quiet:
        old_stdout = sys.stdout
        sys.stdout = open(os.devnull, "w")

    cna_segments = parse_cna(profile_bed)
    snp_index = parse_snps(hets_bed)
    segment_data, reg_model = correlate(cna_segments, snp_index)
    if cn1_model:
        print("Using input CN coverage model: ", cn1_model)
        reg_model = RegTuple(cn1_model, 0)

    chr_names = False
    results = score(segment_data, reg_model, chr_names)

    if quiet:
        sys.stdout = old_stdout

    return results


def main():
    if len(sys.argv) < 3:
        print("Usgae profile_score.py profile_bed hets_coverage_bed [CN1_cov]")
        return 1

    profile_bed, hets_bed = sys.argv[1], sys.argv[2]
    chr_names = None
    cn1_model = None
    if len(sys.argv) >= 4:
        cn1_model = float(sys.argv[3])
    #if len(sys.argv) >= 4:
    #    chr_names = sys.argv[3]

    benchmark(profile_bed, hets_bed, cn1_model, quiet=False)


if __name__ == "__main__":
    main()
