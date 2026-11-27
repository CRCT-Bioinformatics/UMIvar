#!/usr/bin/env python3

#-------------------------------------------------------------------------------
# ██    ██ ███    ███ ██ ██    ██  █████  ██████  
# ██    ██ ████  ████ ██ ██    ██ ██   ██ ██   ██ 
# ██    ██ ██ ████ ██ ██ ██    ██ ███████ ██████  
# ██    ██ ██  ██  ██ ██  ██  ██  ██   ██ ██   ██ 
#  ██████  ██      ██ ██   ████   ██   ██ ██   ██ 
#-------------------------------------------------------------------------------
# This program introduces UMI-aware variants in a BAM file.
#-------------------------------------------------------------------------------

__author__ = "@dgcamblor"
__version__ = "1.5"

import sys, os
from subprocess import run
import argparse
from timeit import default_timer as timer

from pyfaidx import Fasta
import pysam
import numpy as np

# Add src to the path (resolve symlinks such as /usr/local/bin/umivar)
parent_dir = os.path.dirname(os.path.dirname(os.path.realpath(__file__)))
sys.path.insert(0, parent_dir)

from src.adding_variants import add_variants
from src.check_utils import check_dependencies, check_dirs
from src.constants import *
from src.io_functions import extract_variants, write_reads, handle_ontarget, print_stats, get_outputs
from src.misc_utils import handle_groups, validate_umi_tag
from src.random_mode import random_variants


def parse_args():
    parser = argparse.ArgumentParser(description="Introduce UMI-aware variants in a BAM file.")

    # Required arguments    
    parser.add_argument("-i", "--input_bam", help="BAM file to introduce variants in.", required=True)
    parser.add_argument("-v", "--variants", help="CSV/VCF file with the variants to introduce. If a number is provided, that number of random variants will be simulated (requires -f).", required=True)

    # Optional arguments
    parser.add_argument("-o", "--output", help="Path to the output file.", required=False, default=None)
    parser.add_argument("-t", "--output_type", help="Type of the output file (BAM, SORTED_BAM, FASTQ).", required=False, default="BAM")
    parser.add_argument("-b", "--bed", help="BED file with the target regions to delimit the file.", required=False)
    parser.add_argument("-f", "--ref_fasta", help="Reference FASTA file. Required in random mode; optional in CSV/VCF mode to compute/update MD and NM tags.", required=False)
    parser.add_argument("-e", "--edit_threshold", help="Edit distance threshold for the UMI-tools grouping algorithm.", type=int, required=False)
    parser.add_argument("-u", "--umi_tag", "--umi-tag", dest="umi_tag", help="SAM tag containing the UMI (e.g. RX or MI). If omitted, UMIs are extracted from read query names.", required=False, default=None)
    parser.add_argument("-s", "--seed", help="Seed for the random number generators.", type=int, default=12)

    return parser.parse_args()


def main():
    print(
    f"""
    {PURPLE}██    ██ ███    ███ ██ {END}██    ██  █████  ██████  
    {PURPLE}██    ██ ████  ████ ██ {END}██    ██ ██   ██ ██   ██ 
    {PURPLE}██    ██ ██ ████ ██ ██ {END}██    ██ ███████ ██████  
    {PURPLE}██    ██ ██  ██  ██ ██ {END} ██  ██  ██   ██ ██   ██ 
    {PURPLE} ██████  ██      ██ ██ {END}  ████   ██   ██ ██   ██ 

    Ver. {__version__}                                             
    By: {GREEN}{__author__}{END}                               
    """
    )

    random_mode = True if args.variants.isdigit() else False  # Random variants mode

    if random_mode and not args.ref_fasta:
        print(f"{RED}ERROR:{END} Reference FASTA file is required in random mode. Use -f.")
        sys.exit(1)

    if args.edit_threshold is not None and args.edit_threshold < 0:
        print(f"{RED}ERROR:{END} Edit distance threshold must be >= 0.")
        sys.exit(1)

    # Check dependencies
    extra_depends = []
    if args.edit_threshold:
        extra_depends.append("umi_tools")

    check_dependencies(extra_depends)
    check_dirs()

    np.random.seed(args.seed)  # Fix the seed for the random number generators
    
    # Stats for the run
    stats = {
        "written_reads": 0,
        "variant_reads": 0,
        "added_variants": 0,
        "time": 0,
        "total_vars": 0,  # Total number of variants in the CSV/VCF file
        "all_vars": False  # Whether all the variants were added or not
    }

    t0 = timer()

    in_bam_name = os.path.basename(args.input_bam).split(".")[0]

    # Handle output files
    output_dir, sample_name, output_bam = get_outputs(in_bam_name, args.output)
    output_var = f"{output_dir}/{sample_name}.csv"  # Output CSV file with the introduced variants

    print(f"{BLUE}Sample:{END} {in_bam_name}")
    print(f"{BLUE}Variants:{END} {args.variants} {'(random)' if random_mode else ''}")
    print(f"{BLUE}Target type:{END} {'on target' if args.bed else 'whole BAM'}")
    print(f"{BLUE}Output type:{END} {args.output_type}")
    print(f"{BLUE}Output path:{END} {output_dir}/{sample_name}")
    print()

    step = 1

    # Create on-target BAM file only if the user wants to
    if args.bed:
        print(f"{BLUE}[{step}] Creating on-target BAM file...{END}"); step += 1
        handle_ontarget(in_bam_name, args.input_bam, args.bed)
        print()

    # The input BAM file will be the on-target BAM file if the user wants to
    in_bam_path = f"tmp/{in_bam_name}_ontarget.sorted.bam" if args.bed else args.input_bam

    if args.umi_tag:
        try:
            validate_umi_tag(in_bam_path, args.umi_tag)
        except ValueError as exc:
            print(f"{RED}ERROR:{END} {exc}")
            sys.exit(1)

    # Obtain umi-tools groups
    if args.edit_threshold:
        print(f"{BLUE}[{step}] Obtaining UMI-tools groups...{END}"); step += 1

        umi_groups = handle_groups(in_bam_name, in_bam_path, args.edit_threshold, args.seed, umi_tag=args.umi_tag)

        print()
    else:
        umi_groups = None

    ref_fasta = Fasta(args.ref_fasta) if args.ref_fasta else None

    # Obtain the variants to introduce
    if random_mode:
        print(f"{BLUE}[{step}] Obtaining random variants...{END}"); step += 1
        variants = random_variants(in_bam_path, int(args.variants), args.ref_fasta)
        print()
    else:
        with open(args.variants, "r") as in_var_file:
            variants = extract_variants(in_var_file)

    # Variant simulation
    with (
        pysam.AlignmentFile(in_bam_path, "rb") as in_bam_file,
        pysam.AlignmentFile(output_bam, "wb", template=in_bam_file) as out_bam_file,
        open(output_var, "w") as out_var_file):

        if not in_bam_file.has_index():
            print(f"{RED}ERROR:{END} Input BAM file '{in_bam_path}' must be indexed (.bai/.csi).")
            sys.exit(1)

        out_var_file.write("chr,pos,ref,alt,af,cov,umis,sb\n")

        # For each variant, introduce it in its covering reads from the BAM file
        print(f"{BLUE}[{step}] Introducing variants...{END}"); step += 1

        record = add_variants(in_bam_file, variants, out_var_file, stats, umi_groups, umi_tag=args.umi_tag, ref_fasta=ref_fasta)

        print()

        # Write the reads to the output file   
        print(f"{BLUE}[{step}] Writing reads to output file...{END}"); step += 1

        write_reads(in_bam_file, out_bam_file, record, stats)

    print(); print()

    # Sort and index the output file
    if args.output_type == "SORTED_BAM" or args.output_type == "FASTQ":
        print(f"{BLUE}[{step}] Sorting and indexing output file...{END}"); step += 1
        print()

        output_bam_sorted = f"{output_dir}/{sample_name}.sorted.bam"

        pysam.sort("-o", output_bam_sorted, output_bam)
        pysam.index(output_bam_sorted)

        # Remove the unsorted BAM file
        os.remove(output_bam)

    # Produce FASTQ files for the reads
    if args.output_type == "FASTQ":
        print(f"{BLUE}[{step}] Producing FASTQ files...{END}"); step += 1
        print()

        fastq_cmd = [TO_FASTQ, "-i", output_bam_sorted]
        if args.umi_tag:
            fastq_cmd.extend(["-t", args.umi_tag])
        run(fastq_cmd, check=True)

        # Remove the sorted BAM file
        os.remove(output_bam_sorted)
        os.remove(f"{output_bam_sorted}.bai")

    t1 = timer()

    stats["time"] = t1 - t0
    stats["total_vars"] = len(variants)
    stats["all_vars"] = stats["added_variants"] == stats["total_vars"]

    # Print stats
    print_stats(stats, output_dir)


if __name__ == "__main__":
    args = parse_args()
    main()