# io_functions.py | Functions for reading and writing in umivar

import sys, os
import json
from subprocess import CalledProcessError, PIPE, Popen, run

from src.misc_utils import ontarget_hash
from src.variant import Variant
from src.adding_variants import get_read_id
from multiprocessing import cpu_count
from src.constants import *


def get_outputs(bam_name, output_file=None):
    """Get the output directory and sample names.
        - If the output file is not provided, get default values.
        - If the output file is provided, get the output directory and sample names.

    Args:
        bam_name (str): Name of the input BAM file.
        output_file (str): Path to the output file, as provided by the user.

    Returns:
        tuple: Tuple with the output directory, sample name and output BAM file.
    """
    if not output_file:  # Default output path
        output_dir = "results"
        sample_name = f"{bam_name}_UV"
    else:  # Custom output path
        output_dir = os.path.dirname(output_file) or "."
        sample_name = os.path.basename(output_file).split(".")[0]

    os.makedirs(output_dir, exist_ok=True)
    output_bam = f"{output_dir}/{sample_name}.bam"

    return output_dir, sample_name, output_bam


def create_ontarget(bed_file, bam_file):
    """Create a BAM file with complete read pairs whose alignments overlap target regions.
    Recovers mates lying outside the BED interval so paired-end FASTQ export never
    silently discards boundary reads after simulation.
    
    Args:
        bed_file (str): path to BED file with the target regions.
        bam_file (str): path to BAM file with the reads.
    """
    cpus = cpu_count()
    in_bam_name = os.path.basename(bam_file).split(".")[0]
    qnames_file = f"tmp/{in_bam_name}_ontarget.qnames.txt"
    ontarget_bam = f"tmp/{in_bam_name}_ontarget.bam"
    ontarget_sorted = f"tmp/{in_bam_name}_ontarget.sorted.bam"

    seen_qnames = set()
    cmd_qnames = ["samtools", "view", "-@", str(cpus), "-F", "0x904", "-L", bed_file, bam_file]
    with Popen(cmd_qnames, stdout=PIPE, text=True) as proc:
        with open(qnames_file, "w") as qfh:
            for line in proc.stdout:
                qname = line.split("\t", 1)[0]
                if qname not in seen_qnames:
                    seen_qnames.add(qname)
                    qfh.write(f"{qname}\n")
        rc = proc.wait()
        if rc != 0:
            raise CalledProcessError(rc, cmd_qnames)

    if seen_qnames:
        run(["samtools", "view", "-@", str(cpus), "-b", "-F", "0x904", "-N", qnames_file, "-o", ontarget_bam, bam_file], check=True)
    else:
        run(["samtools", "view", "-H", "-b", "-o", ontarget_bam, bam_file], check=True)

    run(["samtools", "sort", "-@", str(cpus), ontarget_bam, "-o", ontarget_sorted], check=True)
    run(["samtools", "index", "-@", str(cpus), ontarget_sorted], check=True)

    for tmp_path in (qnames_file, ontarget_bam):
        if os.path.exists(tmp_path):
            os.remove(tmp_path)


def _parse_vcf_af(info_field):
    """Extract the AF tag value from a VCF INFO column."""
    for entry in info_field.split(";"):
        if entry.startswith("AF="):
            raw_af = entry[3:].split(",")[0]
            return float(raw_af)
    raise ValueError("Missing AF tag in VCF INFO field")


def extract_variants(var_file):
    """Extract variants from a CSV/VCF file.
    
    Args:
        var_file (file): File with the variants. If CSV, each line must have the following format:
            chr,pos1,ref,alt,af
        If VCF, the af field must be in the INFO column, under the AF tag.
    Returns:
        list: List of Variant objects
    """
    variants = []

    if var_file.name.endswith(".csv"):
        for line in var_file:
            if not line.strip():
                continue
            fields = line.rstrip().split(",")
            if len(fields) < 5 or not fields[1].isnumeric():  # Skip header or malformed line
                continue

            try:
                variants.append(Variant(chr = fields[0], 
                                        pos1 = int(fields[1]),
                                        ref = fields[2], 
                                        alt = fields[3], 
                                        af = float(fields[4])))
            except ValueError as e:
                print(f"{YELLOW}WARNING: Variant threw error: {e}. Skipping variant.{END}")
            
    elif var_file.name.endswith(".vcf"):
        for line in var_file:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip().split("\t")

            try:
                af = _parse_vcf_af(fields[7])
                variants.append(Variant(chr = fields[0], 
                                        pos1 = int(fields[1]),
                                        ref = fields[3], 
                                        alt = fields[4], 
                                        af = af))
            except ValueError as e:
                print(f"{YELLOW}WARNING: Variant threw error: {e}. Skipping variant.{END}")
            
    else:
        print(f"{RED}ERROR: Variants file must be a CSV or VCF file.{END}")
        sys.exit(1)

    return variants


def write_reads(in_bam_file, out_bam_file, record, stats):
    """Write the reads to the output file. If a read has a variant, write the mutated read instead.

    Args:
        in_bam_file (pysam.AlignmentFile): Input BAM file.
        out_bam_file (pysam.AlignmentFile): Output BAM file.
        record (dict): Dictionary with the reads that have a variant.
    Returns:
        dict: Dictionary with the number of reads and variants written.
    """
    cpus = cpu_count()  # Shortens computation time of counting reads
    in_bam_path = in_bam_file.filename.decode("utf-8") if isinstance(in_bam_file.filename, bytes) else in_bam_file.filename
    total = int(run(["samtools", "view", "-@", str(cpus), "-c", in_bam_path], check=True, capture_output=True, text=True).stdout.strip())
    written_reads, variant_reads = 0, 0
    report_step = max(1, total // 100)

    # add_variants() leaves the file positioned wherever its last fetch() call
    # was (e.g. if the last variant(s) hit an early continue - no coverage, no
    # valid reads - which skips the reset() that otherwise follows a
    # successfully-introduced variant). Without this reset, iterating below
    # can silently yield zero reads if that last fetch left the file at/near
    # the end (observed in practice for variants sorted last by position,
    # e.g. on chrX, in low-coverage samples).
    in_bam_file.reset()

    for read in in_bam_file:
        if read.reference_name in record and read.reference_start in record[read.reference_name]:
            read_id = get_read_id(read)
            if read_id not in record[read.reference_name][read.reference_start]:
                out_bam_file.write(read)
                written_reads += 1
            else:
                mut_read = record[read.reference_name][read.reference_start][read_id]
                out_bam_file.write(mut_read)
                written_reads += 1
                variant_reads += 1
        else:
            out_bam_file.write(read)
            written_reads += 1

        if total > 0 and (written_reads % report_step == 0 or written_reads == total):
            print(f"Progress: {written_reads}/{total} ({written_reads/total*100:.2f}%)", end="\r")

    stats["written_reads"] = written_reads
    stats["variant_reads"] = variant_reads


def handle_ontarget(in_bam_name, in_bam_path, bed):
    """Handles the creation of the on-target BAM file. If the file does not exist, create it. 
    If it exists, check if it is up to date.

    Args:
        in_bam_name (str): Name of the input BAM file.
        in_bam_path (str): Path to the input BAM file.
        bed (str): Path to the BED file.
    """
    # Check if the hash list file exists, if so, load it
    if os.path.exists("tmp/ontarget_hashes.json"):
        with open("tmp/ontarget_hashes.json", "r") as hash_file:
            try:
                hashes = json.load(hash_file)
            except json.decoder.JSONDecodeError:
                print(f"{YELLOW}WARNING: ontarget_hashes.json is corrupted, creating new file.{END}")
                hashes = {}
    else:
        hashes = {}
        
    # If the ontarget file does not exist, create it
    if not os.path.exists(f"tmp/{in_bam_name}_ontarget.sorted.bam"):
        create_ontarget(bed, in_bam_path)

        # Create a hash from the original BAM file and the BED to check if 
        # the ontarget file is up to date
        with open(f"tmp/ontarget_hashes.json", "w") as hash_file:
            hashes[in_bam_name] = ontarget_hash(bed, in_bam_path)
            json.dump(hashes, hash_file)

    # If the ontarget file exists, check if it is up to date
    else:
        # The ontarget file is found but not the hash
        if in_bam_name not in hashes:
            create_ontarget(bed, in_bam_path)

            with open(f"tmp/ontarget_hashes.json", "w") as hash_file:
                hashes[in_bam_name] = ontarget_hash(bed, in_bam_path)
                json.dump(hashes, hash_file)

            # If the ontarget file is not up to date, create it again
        elif hashes[in_bam_name] != ontarget_hash(bed, in_bam_path):
            create_ontarget(bed, in_bam_path)

                # Update the hash
            with open(f"tmp/ontarget_hashes.json", "w") as hash_file:
                hashes[in_bam_name] = ontarget_hash(bed, in_bam_path)
                json.dump(hashes, hash_file)

        elif hashes[in_bam_name] == ontarget_hash(bed, in_bam_path):
            print(f"{GREEN}On-target BAM file found and up to date.{END}")


def print_stats(stats, out_path):
    """Print the statistics of the run."""
    print()
    print(BLUE, end="")
    print("###############################")
    print("############ STATS ############")
    print("###############################")
    print(END, end="")
    print(f"{BLUE}- Total reads written:{END} {stats['written_reads']}")
    print(f"{BLUE}- Total reads with variants written:{END} {stats['variant_reads']}")
    print(f"{BLUE}- Number of variants written:{END} {YELLOW if not stats['all_vars'] else END}{stats['added_variants']}{END} / {stats['total_vars']}")
    print(f"{BLUE}- Time elapsed:{END} {stats['time']:.2f} s")
    print(f"{BLUE}Results stored in:{END} {out_path}")
    print(END, end="")
    print()