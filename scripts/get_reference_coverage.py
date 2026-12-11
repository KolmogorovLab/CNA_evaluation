#!/usr/bin/env python

import sys
import os
import pysam
import subprocess
from collections import defaultdict


def get_freqs(pos, base_str, snp_index):
    base_str = base_str.upper()
    freq = defaultdict(int)
    for c in base_str:
        if c in "ACGT":
            freq[c] += 1

    freq_hp1 = freq[snp_index[pos][0]]
    freq_hp2 = freq[snp_index[pos][1]]
    #print(pos, freq_hp1, freq_hp2)
    return freq_hp1, freq_hp2


def get_hets_coverage(bam_file, ref_file, vcf_file, chr_id, out_dir, out_stream):
    """
    Outputs haplotype-specific read support for each het SNP in vcf file
    """
    snp_list = os.path.join(out_dir, "snp_list_" + chr_id)
    vcf = pysam.VariantFile(vcf_file)
    bam = pysam.AlignmentFile(bam_file, 'rb')

    snp_index = {}
    with open(snp_list, "w") as fout:
        for record in vcf.fetch(chr_id):
            sample = record.samples.keys()[0]
            #only SNPs
            if len(record.ref) != 1 or len(record.alts) != 1 or len(record.alts[0]) != 1:
                continue
            #only phased
            if not record.samples[sample].phased:
                continue

            genotype = record.samples[sample]["GT"]
            if genotype not in [(1,0), (0,1)]:
                continue

            if genotype == (1, 0):
                nuc_hp1, nuc_hp2 = record.alts[0], record.ref
            else:
                nuc_hp1, nuc_hp2 = record.ref, record.alts[0]

            snp_index[record.pos] = (nuc_hp1, nuc_hp2)
            fout.write(f"{chr_id}\t{record.pos}\n")

    mpileup_out = os.path.join(out_dir, "mpileup_" + chr_id)
    #indel arguments need to be repeated twice
    cmd = ['samtools', 'mpileup', '-l', snp_list, '-r', chr_id, '-q', '5', bam_file, '-o', mpileup_out,
            '--no-output-ins', '--no-output-ins', '--no-output-del', '--no-output-del', '--no-output-ends']
    subprocess.check_call(cmd)

    with open(mpileup_out, "r") as fin:
        for line in fin:
            _chr, pos, _ref, _cov, bases = line.split("\t")[:5]
            freq_hp1, freq_hp2 = get_freqs(int(pos), bases, snp_index)
            out_stream.write(f"{chr_id}\t{pos}\t{freq_hp1}\t{freq_hp2}\n")

    os.remove(snp_list)
    os.remove(mpileup_out)


def main():
    if len(sys.argv) != 5:
        print("Usage: get_reference_coverage.py vcf_file bam_file ref_file out_dir")
        return 1

    vcf_file, bam_file, ref_file, out_dir = sys.argv[1:5]
    out_file = os.path.join(out_dir, "hets_hp_coverage.bed")

    vcf_handle = pysam.VariantFile(vcf_file)
    all_chrom = list(vcf_handle.header.contigs.keys())
    vcf_handle.close()

    with open(out_file, "w") as fout:
        for chrom in all_chrom:
            print("Processing", chrom)
            get_hets_coverage(bam_file, ref_file, vcf_file, chrom, out_dir, fout)


if __name__ == "__main__":
    main()
