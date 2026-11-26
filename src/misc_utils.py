# misc_utils.py | Contains miscellaneous functions for the main program

from collections import defaultdict
import hashlib
import os
import re
from subprocess import run

import pysam

from src.constants import *


def ontarget_hash(bam, bed):
    """Create a deterministic SHA-256 hash from the BAM and BED metadata to
    check if the on-target BAM file is up to date and avoid re-creating it.
    
    Args:
        bam (str): Path to the original BAM file
        bed (str): Path to the BED file
    
    Returns:
        str: Hash
    """
    bam_size = os.path.getsize(bam)
    bed_size = os.path.getsize(bed)

    bam_creation = os.path.getctime(bam)
    bed_creation = os.path.getctime(bed)

    bam_last_mod = os.path.getmtime(bam)
    bed_last_mod = os.path.getmtime(bed)

    payload = f"{bam_size}:{bed_size}:{bam_creation}:{bed_creation}:{bam_last_mod}:{bed_last_mod}"
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def _detect_bam_umi_info(bam_path, umi_tag=None, max_reads=1000):
    """Inspect a BAM file for UMI separator (if qname-based), tag presence, and paired-end status."""
    umi_sep = None
    is_paired = False
    saw_reads = False
    saw_umi_tag = False

    with pysam.AlignmentFile(bam_path, "rb") as bam_file:
        for idx, read in enumerate(bam_file):
            saw_reads = True
            if read.is_paired:
                is_paired = True
            if umi_tag:
                if read.has_tag(umi_tag):
                    saw_umi_tag = True
            elif umi_sep is None and read.query_name:
                match = re.search(r"([^A-Za-z])[A-Za-z]+$", read.query_name)
                if match:
                    umi_sep = match.group(1)

            if idx >= max_reads and is_paired and (saw_umi_tag if umi_tag else umi_sep is not None):
                break

    return umi_sep, is_paired, saw_reads, saw_umi_tag


def validate_umi_tag(bam_path, umi_tag):
    """Verify that a non-empty BAM file contains the requested SAM UMI tag."""
    _, _, saw_reads, saw_umi_tag = _detect_bam_umi_info(bam_path, umi_tag=umi_tag)
    if saw_reads and not saw_umi_tag:
        raise ValueError(f"UMI tag '{umi_tag}' was not found in '{bam_path}'.")


def handle_groups(in_bam_name, in_bam_path, edit_threshold, seed, umi_tag=None):
    """Handles the creation of the UMI-tools groups file and loads per-read group IDs.

    Args:
        in_bam_name (str): Name of the input BAM file.
        in_bam_path (str): Path to the input BAM file.
        edit_threshold (int): Edit distance threshold for UMI-tools group.
        seed (int): Seed for the random number generator.
        umi_tag (str, optional): SAM tag carrying the UMI (e.g. "RX"). If None,
        UMIs are extracted from read query names.

    Returns:
        dict: Dictionary of dictionaries mapping read query names to UMI-tools
        unique cluster IDs, keyed by chromosome ({chr: {read_id: unique_id}}).
    """
    groups_file = f"tmp/{in_bam_name}_groups.tsv"
    umi_sep, is_paired, saw_reads, saw_umi_tag = _detect_bam_umi_info(in_bam_path, umi_tag=umi_tag)
    if umi_tag and saw_reads and not saw_umi_tag:
        raise ValueError(f"UMI tag '{umi_tag}' was not found in '{in_bam_path}'.")

    cmd = [
        "umi_tools", "group",
        "-I", in_bam_path,
        "--group-out", groups_file,
        "--edit-distance-threshold", str(edit_threshold),
        "--random-seed", str(seed),
    ]
    if umi_tag:
        cmd.extend(["--extract-umi-method", "tag", "--umi-tag", umi_tag])
    elif umi_sep:
        cmd.extend(["--umi-separator", umi_sep])
    if is_paired:
        cmd.append("--paired")

    run(cmd, check=True)

    umi_groups = defaultdict(dict)

    with open(groups_file, "r") as gf:
        header_line = gf.readline()
        if not header_line:
            return umi_groups
        cols = header_line.rstrip("\n").split("\t")
        col_idx = {name: i for i, name in enumerate(cols)}
        read_i = col_idx.get("read_id", 0)
        contig_i = col_idx.get("contig", 1)
        uid_i = col_idx.get("unique_id", 8)

        for line in gf:
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            read_id, contig, unique_id = fields[read_i], fields[contig_i], fields[uid_i]
            umi_groups[contig][read_id] = unique_id

    return umi_groups