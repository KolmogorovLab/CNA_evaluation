#!/usr/bin/env python3

import sys
import os
import profile_score
import subprocess

SCRIPT_DIR = os.path.dirname(os.path.realpath(__file__))

COV = [60, 50, 40, 30, 20]
PUR = [100, 80, 60]


def get_profile_wakhan(runs_dir, sample, mode, purity, coverage):
    if mode == "TN":
        sample_dir = f"wakhan_{sample}.{purity}pct.{coverage}x"
    elif mode == "TO":
        sample_dir = f"wakhan_{sample}_TO.{purity}pct.{coverage}x"
    wakhan_out = os.path.join(runs_dir, sample_dir, "wakhan")

    solutions = []
    with open(os.path.join(wakhan_out, "solutions_ranks.tsv"), "r") as f:
        for line in f:
            if line.startswith("repository"):
                continue
            solutions.append((line.strip().split()))

    #take solution with more appropriate ploidy if the score difference within 1%.
    if len(solutions) > 1:
        if abs(float(solutions[0][4]) - float(solutions[1][4])) <= 0.010001:
            if float(solutions[1][2]) < float(solutions[0][2]): #pick lower for H1437 and higher for HCC1954
                solutions[0], solutions[1] = solutions[1], solutions[0]

    bed_dir = os.path.join(wakhan_out, solutions[0][0], "bed_output")
    bed_files = [f for f in os.listdir(bed_dir) if "copynumbers_segments" in f]

    tmp_file = f"_tmp_wakhan_{sample}_{mode}_{purity}_{coverage}"
    convert_script = os.path.join(SCRIPT_DIR, "convert_scripts", "convert_wakhan.py")
    subprocess.run(["python", convert_script, os.path.join(bed_dir, bed_files[0]),
                    os.path.join(bed_dir, bed_files[1])], stdout=open(tmp_file, "w"))

    return tmp_file, solutions[0][2], solutions[0][3]


def get_profile_purple(runs_dir, sample, mode, purity, coverage):
    if mode == "TN":
        sample_dir = f"{sample}.{purity}pct.{coverage}x_purple_ont_416"
    elif mode == "TO":
        sample_dir = f"{sample}.{purity}pct.{coverage}x_purple_ont_to_416"
    purple_out = os.path.join(runs_dir, sample_dir, f"{sample}BL_{sample}", f"{sample}BL_{sample}_purple_overall" , "purple")

    purity_file = os.path.join(purple_out, sample + ".purple.purity.tsv")
    for line in open(purity_file, "r"):
        if line.startswith("purity"):
            continue
        fields = line.strip().split()
        purity, ploidy = float(fields[0]), float(fields[4])

    #bed_file = os.path.join(purple_out, sample + ".purple.cnv.somatic.tsv")
    bed_file = [f for f in os.listdir(purple_out) if "cnv.somatic" in f][0]
    bed_file = os.path.join(purple_out, bed_file)

    tmp_file = f"_tmp_purple_{sample}_{mode}_{purity}_{coverage}"
    convert_script = os.path.join(SCRIPT_DIR, "convert_scripts", "convert_purple.py")
    subprocess.run(["python", convert_script, bed_file], stdout=open(tmp_file, "w"))

    return tmp_file, purity, ploidy


def get_profile_savana(runs_dir, sample, mode, purity, coverage):
    if mode == "TN":
        sample_dir = f"{sample}.{purity}pct.{coverage}x_savana_ont"
    elif mode == "TO":
        sample_dir = f"{sample}.{purity}pct.{coverage}x_savana_ont_to"
    dir_out = os.path.join(runs_dir, sample_dir)

    purity_file = os.path.join(dir_out, f"{sample}.{purity}pct.{coverage}x_fitted_purity_ploidy.tsv")
    for line in open(purity_file, "r"):
        if line.startswith("purity"):
            continue
        fields = line.strip().split()
        inf_purity, inf_ploidy = float(fields[0]), float(fields[1])

    #bed_file = os.path.join(purple_out, sample + ".purple.cnv.somatic.tsv")
    #bed_file = [f for f in os.listdir(purple_out) if "cnv.somatic" in f][0]
    bed_file = os.path.join(dir_out, f"{sample}.{purity}pct.{coverage}x_segmented_absolute_copy_number.tsv")

    tmp_file = f"_tmp_savana_{sample}_{mode}_{purity}_{coverage}"
    convert_script = os.path.join(SCRIPT_DIR, "convert_scripts", "convert_savana.py")
    subprocess.run(["python", convert_script, bed_file], stdout=open(tmp_file, "w"))

    return tmp_file, inf_purity, inf_ploidy


def get_profile_battenberg(runs_dir, sample, mode, purity, coverage):
    if mode == "TN":
        sample_dir = f"{sample}.{purity}pct.{coverage}x"
    elif mode == "TO":
        sample_dir = f"{sample}.{purity}pct.{coverage}x"
    dir_out = os.path.join(runs_dir, sample_dir)

    #purity_file = os.path.join(dir_out, f"{sample}.{purity}pct.{coverage}x_purity_ploidy.txt")
    purity_file = os.path.join(dir_out, f"{sample}_purity_ploidy.txt")
    for line in open(purity_file, "r"):
        if line.startswith("purity"):
            continue
        fields = line.strip().split()
        inf_purity, inf_ploidy = float(fields[0]), float(fields[1])

    #bed_file = os.path.join(dir_out, f"{sample}.{purity}pct.{coverage}x_subclones.txt")
    bed_file = os.path.join(dir_out, f"{sample}_subclones.txt")

    tmp_file = f"_tmp_battenberg_{sample}_{mode}_{purity}_{coverage}"
    convert_script = os.path.join(SCRIPT_DIR, "convert_scripts", "convert_battenberg.py")
    subprocess.run(["python", convert_script, bed_file], stdout=open(tmp_file, "w"))

    return tmp_file, inf_purity, inf_ploidy


def get_profile_hatchet(runs_dir, sample, mode, purity, coverage):
    if mode == "TN":
        sample_dir = f"{sample}_{purity}pct.{coverage}x_hatchet"
    elif mode == "TO":
        sample_dir = f"{sample}.{purity}pct.{coverage}x"
    dir_out = os.path.join(runs_dir, sample_dir)

    """
    #purity_file = os.path.join(dir_out, f"{sample}.{purity}pct.{coverage}x_purity_ploidy.txt")
    purity_file = os.path.join(dir_out, f"{sample}_purity_ploidy.txt")
    for line in open(purity_file, "r"):
        if line.startswith("purity"):
            continue
        fields = line.strip().split()
        inf_purity, inf_ploidy = float(fields[0]), float(fields[1])
    """

    #bed_file = os.path.join(dir_out, f"{sample}.{purity}pct.{coverage}x_subclones.txt")
    bed_file = os.path.join(dir_out, "results", "best.seg.ucn")

    tmp_file = f"_tmp_hatchet_{sample}_{mode}_{purity}_{coverage}"
    convert_script = os.path.join(SCRIPT_DIR, "convert_scripts", "convert_hatchet.py")
    subprocess.run(["python", convert_script, bed_file], stdout=open(tmp_file, "w"))

    return tmp_file, 0, 0


def main():
    if len(sys.argv) != 6:
        print("Usage: downsample_benchmark.py tool runs_dir sample mode reference_profile")
        return 1

    tool, runs_dir, sample_name, mode, reference_profile = sys.argv[1:6]

    profile_fun = None
    if tool == "wakhan":
        profile_fun = get_profile_wakhan
    if tool == "purple":
        profile_fun = get_profile_purple
    if tool == "savana":
        profile_fun = get_profile_savana
    if tool == "battenberg":
        profile_fun = get_profile_battenberg
    if tool == "hatchet":
        profile_fun = get_profile_hatchet

    print("#tool\tsample\tmode\tref_purity\tref_coverage\tinf_purity\tinf_ploidy\tsegments\tgenome_err\tph_genome_err\tCE50\tPCE50\tCE75\tPCE75")
    for p in PUR:
        for c in COV:
            profile_file, test_purity, test_ploidy = profile_fun(runs_dir, sample_name, mode, p, c)
            bench = profile_score.benchmark(profile_file, reference_profile, cn1_model=None, quiet=True)
            os.remove(profile_file)

            vals = [tool, sample_name, mode, str(p), str(c), str(test_purity), str(test_ploidy)] + \
                    ["{:.4}".format(x) if type(x) != int else str(x) for x in bench]
            #print([type(x) for x in vals])
            #vals = ["{:.4}".format(x) if type(x) == float else str(x) for x in vals]

            print("\t".join(vals))


if __name__ == "__main__":
    main()
