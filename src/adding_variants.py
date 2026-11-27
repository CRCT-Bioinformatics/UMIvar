# adding_variants.py | Functions for inserting variants into a bam file

from collections import defaultdict
import itertools
import array
import re
import numpy as np

from src.constants import *


def rec_defaultdict():
    """Allows for a nested defaultdict using recursion."""
    return defaultdict(rec_defaultdict)


def unique_umis(umis):
    """Get the unique UMIs in order of appearance. Preserving the order allows
    the seed to remain useful for reproducibility."""
    seen = set()
    return [umi for umi in umis if not (umi in seen or seen.add(umi))]


def get_umi_from_qname(read_qname):
    """Get the UMI from the read query name.
    
    Args:
        read_qname (str): Read qname. The UMI must be the last element of the qname, 
        separated by a non-word character (commonly '_' or ':').

    Returns:
        str: UMI
    """
    return re.split("[^A-Za-z]", read_qname)[-1]


def get_umi_from_read(read, umi_tag=None):
    """Extract a read's UMI from either a SAM tag (if specified) or its query name."""
    if umi_tag is None:
        return get_umi_from_qname(read.query_name)
    if not read.has_tag(umi_tag):
        return None
    return str(read.get_tag(umi_tag))


def _get_read_group_key(read, chrom, umi_groups, umi_tag=None):
    """Resolve a read's group identifier (or raw UMI when ungrouped)."""
    raw_umi = get_umi_from_read(read, umi_tag=umi_tag)
    if raw_umi is None:
        return None
    if not umi_groups:
        return raw_umi

    chr_groups = umi_groups.get(chrom, {})
    if read.query_name in chr_groups:
        return chr_groups[read.query_name]
    if raw_umi in chr_groups:
        return chr_groups[raw_umi]
    return raw_umi


def get_read_id(read):
    """Get a unique identifier for a read alignment without serializing all tags."""
    return hash((read.query_name, read.flag, read.reference_start))


'''
def umi_freqs(umis):
    """Get the frequencies of the UMIs.

    Args:
        umis (list): List of UMIs covering a corresponding variant

    Returns:
        tuple: Tuple with the following elements:
            umi_absfreqs (dict): Dictionary with the absolute frequencies of the UMIs
            umi_relfreqs (dict): Dictionary with the relative frequencies of the UMIs
            freq_counts (dict): Dictionary with the count of each frequency appearing in the UMIs
    """
    # Get the count of reads with the same UMI (absolute frequencies)
    umi_absfreqs = defaultdict(int)
    for umi in umis:
        umi_absfreqs[umi] += 1

    # Get the relative frequencies of the UMIs
    umi_relfreqs = defaultdict(float)
    total_count = sum(umi_absfreqs.values())
    for umi in umi_absfreqs:
        umi_relfreqs[umi] = umi_absfreqs[umi] / total_count

    return umi_absfreqs, umi_relfreqs
'''


def umis_to_groups(umis, umi_groups):
    """Convert a list of UMIs to their corresponding groups.

    Args:
        umis (list): List of UMIs
        umi_groups (dict): Dictionary containing the UMIs (keys) and their corresponding groups (values).

    Returns:
        list: List of groups of UMIs
    """
    return unique_umis([umi_groups[umi] for umi in umis if umi in umi_groups])  #NOTE: Only use the UMIs that are in the dictionary


def groups_to_umis(groups, umi_groups):
    """For each UMI in groups, gets each UMI (key) that belongs to the group (value) 
    in the umi_groups dictionary and adds it to the list. 

    Args:
        groups (list): List of groups of UMIs
        umi_groups (dict): Dictionary containing the UMIs (keys) and their corresponding groups (values).
    
    Returns:
        list: List of UMIs
    """
    return unique_umis([umi for group in groups for umi in umi_groups if umi_groups[umi] == group])


def get_umi_combination(variant, umis, umis_fwd, umis_rev, umi_blacklist, umi_groups=None):
    """Get a combination of UMIs to cover a variant at the specified allelic frequency.
    
    Args:
        variant (Variant): Variant to cover
        umis (list): List of UMIs covering the variant
        umis_fwd (list): List of UMIs covering the variant in the forward strand
        umis_rev (list): List of UMIs covering the variant in the reverse strand
        umi_blacklist (list): List of UMIs to ignore
        umi_groups (dict): Dictionary of dictionaries containing the groups of UMIs, keyed
        by chromosome ({chr: {umi: group}}). If None, the UMIs will not be grouped.

    Returns:
        tuple: Tuple with the following elements:
            umi_combination (list): List of UMIs to use
            achieved_af (float): Best allelic frequency
    """
    if umi_groups:
        # UMI groups are scoped per chromosome (umi_groups[variant.chr]) so that
        # the same raw UMI recurring at unrelated loci on different chromosomes
        # is never conflated into the same group.
        chr_groups = umi_groups.get(variant.chr, {})

        # Convert each UMI in umis, umis_fwd, umis_rev and umi_blacklist to its group
        umis = umis_to_groups(umis, chr_groups)
        umis_fwd = umis_to_groups(umis_fwd, chr_groups)
        umis_rev = umis_to_groups(umis_rev, chr_groups)
        umi_blacklist = umis_to_groups(umi_blacklist, chr_groups)

    if not umis:
        return [], 0

    blacklist_set = set(umi_blacklist)
    available_umis = [umi for umi in umis if umi not in blacklist_set]

    if variant.af == 0:
        achieved_af = 0
        umi_combination = []
    
    elif variant.af == 1:
        # Use all possible UMIs
        umi_combination = available_umis
        achieved_af = len(umi_combination) / len(umis)
    
    else:
        if not available_umis:
            print(f"{YELLOW}WARNING: Variant {variant} could not be introduced [no valid UMIs]{END}")
            return [], 0

        total_umis = len(umis)
        ind_freq = 1 / total_umis

        for i in range(1, len(available_umis) + 1):
            curr_af = i / total_umis
            # If the current AF reaches or exceeds target AF, pick the closest of i and i - 1
            if curr_af >= variant.af:
                prev_af = (i - 1) / total_umis
                diff_curr = abs(curr_af - variant.af)
                diff_prev = abs(prev_af - variant.af)
                n_umis = i if diff_curr <= diff_prev else i - 1
                break
        else:
            n_umis = len(available_umis)

        if n_umis == 0:
            n_umis = 1
            print(f"{YELLOW}WARNING: Variant {variant} cannot be introduced at specified AF [too low], increasing AF to minimum ({ind_freq}){END}")

        achieved_af = n_umis / total_umis

        # Get a combination of UMIs that achieves the best target AF
        umi_combination = choose_umis(umis_fwd, umis_rev, n_umis, blacklist_set)

    if umi_groups:  # Convert the UMIs back to their original form
        umi_combination = groups_to_umis(umi_combination, chr_groups)

    return umi_combination, achieved_af


def choose_umis(umis_fwd, umis_rev, n_umis, umi_blacklist):
    """Choose UMIs to use for the variant based on the UMIs alone. 

    Args:
        umis_fwd (list): List of UMIs that are on the forward strand
        umis_rev (list): List of UMIs that are on the reverse strand
        n_umis (int): Number of UMIs to use
        umi_blacklist (iterable): UMIs to ignore

    Returns:
        umi_combination (list): List of UMIs to use
    """
    blacklist_set = set(umi_blacklist)
    possible_fwd = [umi for umi in umis_fwd if umi not in blacklist_set]
    possible_rev = [umi for umi in umis_rev if umi not in blacklist_set]
    fwd_set = set(possible_fwd)
    rev_set = set(possible_rev)
    umi_combination = []

    # Choose randomly between the forward and reverse strands until the number of UMIs is reached
    for _ in range(n_umis):
        if len(possible_fwd) > len(possible_rev):
            idx = int(np.random.randint(len(possible_fwd)))
            fwd_umi = possible_fwd.pop(idx)
            umi_combination.append(fwd_umi)
            fwd_set.discard(fwd_umi)
            if fwd_umi in rev_set:
                possible_rev.remove(fwd_umi)
                rev_set.discard(fwd_umi)

        elif len(possible_fwd) < len(possible_rev):
            idx = int(np.random.randint(len(possible_rev)))
            rev_umi = possible_rev.pop(idx)
            umi_combination.append(rev_umi)
            rev_set.discard(rev_umi)
            if rev_umi in fwd_set:
                possible_fwd.remove(rev_umi)
                fwd_set.discard(rev_umi)

        else:
            pool = unique_umis(possible_fwd + possible_rev)
            if not pool:
                break
            umi = pool[int(np.random.randint(len(pool)))]
            umi_combination.append(umi)
            if umi in fwd_set:
                possible_fwd.remove(umi)
                fwd_set.discard(umi)
            if umi in rev_set:
                possible_rev.remove(umi)
                rev_set.discard(umi)
                
    return umi_combination


def _resolve_read_pos(read, pos0):
    """Return (seq_pos, cigar_pos) in `read` for 0-based reference position `pos0`."""
    seq_pos = read.get_reference_positions().index(pos0)
    if check_indel_cigar(read.cigarstring):
        return change_pos(seq_pos, read)
    return seq_pos, seq_pos


def _extract_ref_bases(read, ref_fasta=None):
    """Build a {ref_pos0: ref_base} map covering `read` from FASTA or existing MD tag."""
    if ref_fasta is not None and read.reference_name in ref_fasta:
        start = read.reference_start
        end = read.reference_end
        if start is not None and end is not None and end > start:
            ref_seq = str(ref_fasta[read.reference_name][start:end].seq).upper()
            return {start + i: base for i, base in enumerate(ref_seq)}
    if read.has_tag("MD"):
        return {
            rpos: ref_base.upper()
            for _, rpos, ref_base in read.get_aligned_pairs(with_seq=True)
            if rpos is not None and ref_base is not None
        }
    return None


def _compute_md_nm(read, ref_bases):
    """Compute SAM-spec MD string and NM edit distance for a mutated alignment."""
    seq = read.query_sequence.upper()
    q_idx = 0
    r_idx = read.reference_start
    match_run = 0
    md_parts = []
    nm = 0

    for op, length in read.cigartuples:
        if op in (0, 7, 8):  # M, =, X
            for _ in range(length):
                rb = ref_bases[r_idx]
                qb = seq[q_idx]
                if qb == rb:
                    match_run += 1
                else:
                    md_parts.append(str(match_run))
                    md_parts.append(rb)
                    match_run = 0
                    nm += 1
                q_idx += 1
                r_idx += 1
        elif op == 1:  # I
            nm += length
            q_idx += length
        elif op == 2:  # D
            md_parts.append(str(match_run))
            match_run = 0
            del_seq = "".join(ref_bases[r_idx + k] for k in range(length))
            md_parts.append("^" + del_seq)
            nm += length
            r_idx += length
        elif op == 3:  # N
            r_idx += length
        elif op == 4:  # S
            q_idx += length

    md_parts.append(str(match_run))
    return "".join(md_parts), nm


def _update_alignment_tags(read, ref_bases, orig_seq, seq_pos, variant, has_md, has_nm, has_ref_fasta):
    """Update MD and NM tags on a mutated read when reference context or tags are available."""
    if ref_bases is not None:
        md, nm = _compute_md_nm(read, ref_bases)
        if has_md or has_ref_fasta:
            read.set_tag("MD", md)
        if has_nm or has_md or has_ref_fasta:
            read.set_tag("NM", nm)
    elif has_nm:
        if variant.type == "INS":
            nm_delta = variant.length
        elif variant.type == "DEL":
            deleted_orig = orig_seq[seq_pos + 1:seq_pos + 1 + variant.length].upper()
            deleted_ref = variant.ref[1:]
            orig_mismatches = sum(1 for a, b in zip(deleted_orig, deleted_ref) if a != b)
            nm_delta = variant.length - orig_mismatches
        else:
            orig_span = orig_seq[seq_pos:seq_pos + variant.length].upper()
            nm_delta = sum(
                (alt_b != ref_b) - (orig_b != ref_b)
                for orig_b, ref_b, alt_b in zip(orig_span, variant.ref, variant.alt)
            )
        read.set_tag("NM", max(0, int(read.get_tag("NM")) + nm_delta))


def add_variants(bam_file, variants, var_file, stats, umi_groups=None, umi_tag=None, ref_fasta=None):
    """Adds variants in the reads of a BAM file. The variants are introduced in the reads
    covering the variant position. The reads are mutated in such a way that the allele frequency of the
    variant is as close as possible to the specified allele frequency.

    Variants are not introduced directly in the bam_file, but, instead, mutated reads are recorded
    in a dictionary. The dictionary is then used to create a new BAM file with the mutated reads.

    Args:
        bam_file (pysam.AlignmentFile): BAM file containing the reads to mutate
        variants (list): List of variants to introduce
        var_file (file): Open file handle where introduced variants are written
        stats (dict): Dictionary containing the statistics of the program.
        umi_groups (dict): Dictionary containing the groups of UMIs or read-to-group mappings
        keyed by chromosome. If None, raw UMIs are used directly.
        umi_tag (str, optional): SAM tag containing the UMI (e.g. "RX"). If None, UMIs are
        extracted from read query names.
        ref_fasta (pyfaidx.Fasta, optional): Reference FASTA for computing/updating MD and NM tags.

    Returns:
        dict: A dictionary containing, for each chromosome, the IDs of the reads that have been mutated and 
        the corresponding reads and their information.
    """
    var_record = rec_defaultdict()
    indel_record = rec_defaultdict()

    total_vars = len(variants)
    added_vars = 0
    processed_vars = 0

    for variant in variants:
        processed_vars += 1
        try:  # Failsafe in case the variant cannot be introduced
            # Get primary, QC-passing mapped reads covering the variant
            covering_reads = [
                read for read in bam_file.fetch(variant.chr, variant.pos0, variant.pos0 + 1)
                if not (read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_qcfail)
            ]
            if not covering_reads:
                print(f"{YELLOW}WARNING: Variant {variant} could not be introduced [no coverture]{END}")
                continue

            # Separate the reads by strand
            reads_fwd = [read for read in covering_reads if not read.is_reverse]
            reads_rev = [read for read in covering_reads if read.is_reverse]

            # Resolve each read's UMI or UMI-tools cluster key at this locus
            read_keys = [_get_read_group_key(read, variant.chr, umi_groups, umi_tag=umi_tag) for read in covering_reads]
            umis = unique_umis([key for key in read_keys if key is not None])
            umis_fwd = unique_umis([
                key for key in (_get_read_group_key(read, variant.chr, umi_groups, umi_tag=umi_tag) for read in reads_fwd)
                if key is not None
            ])
            umis_rev = unique_umis([
                key for key in (_get_read_group_key(read, variant.chr, umi_groups, umi_tag=umi_tag) for read in reads_rev)
                if key is not None
            ])

            var_coverage = len(umis)

            # Check the validity of each read
            read_blacklist, umi_blacklist = check_read_validity(var_record, indel_record, variant, covering_reads, umi_tag=umi_tag)

            if len(covering_reads) == len(read_blacklist):
                print(f"{YELLOW}WARNING: Variant {variant} could not be introduced [no valid reads]{END}")
                continue

            key_blacklist = (
                unique_umis([
                    key for key in (_get_read_group_key(read, variant.chr, umi_groups, umi_tag=umi_tag) for read in read_blacklist)
                    if key is not None
                ])
                if umi_groups
                else umi_blacklist
            )

            # Keys are already resolved to group IDs at this locus, so pass umi_groups=None
            umis_to_mutate, achieved_af = get_umi_combination(variant, umis, umis_fwd, umis_rev, key_blacklist)

            if not umis_to_mutate and (not umis or variant.af > 0):
                print(f"{YELLOW}WARNING: Variant {variant} could not be introduced [no valid reads]{END}")
                continue

            chosen_keys = set(umis_to_mutate)
            reads_to_mutate = [
                read for read, key in zip(covering_reads, read_keys)
                if key is not None and key in chosen_keys
            ]

            # Mutate the reads
            mut_strands = []  # Record the strands of the mutated reads 

            for read in reads_to_mutate:
                read_id = get_read_id(read)

                # If the read has already been previously mutated, get the mutated read to mutate it again
                if read_id in var_record[variant.chr][read.reference_start]:
                    read = var_record[variant.chr][read.reference_start][read_id]

                # Snapshot original state and reference bases before modifying the read
                orig_seq = read.query_sequence
                orig_quals = read.query_qualities
                orig_cigar = read.cigarstring
                has_md = read.has_tag("MD")
                has_nm = read.has_tag("NM")
                ref_bases = _extract_ref_bases(read, ref_fasta) if (has_md or ref_fasta is not None) else None

                seq = orig_seq
                quals = orig_quals

                # Get the position of the variant in the read sequence and CIGAR
                seq_pos, cigar_pos = _resolve_read_pos(read, variant.pos0)

                # Mutate the base
                if variant.type == "SNV" or variant.type == "INS":
                    seq = seq[:seq_pos] + variant.alt + seq[seq_pos + 1:]
                elif variant.type == "MNV":
                    seq = seq[:seq_pos] + variant.alt + seq[seq_pos + variant.length:]
                elif variant.type == "DEL":
                    seq = seq[:seq_pos+1] + seq[seq_pos + variant.length + 1:]

                # Change qualities for indels
                if quals is not None:
                    if variant.type == "INS":
                        new_quals = [np.random.choice(INS_QUALITIES) for _ in range(len(variant.alt) - 1)]
                        new_quals = array.array('B', new_quals)
                        quals = quals[:seq_pos + 1] + new_quals + quals[seq_pos + 1:]
                    elif variant.type == "DEL":
                        quals = quals[:seq_pos + 1] + quals[seq_pos + variant.length + 1:]

                # Change the CIGAR string for indels (SNVs/MNVs keep aligned matches)
                if variant.type == "INS" or variant.type == "DEL":
                    read.cigarstring = change_cigar(read.cigarstring, variant, cigar_pos)

                # Update the sequence and qualities
                read.query_sequence = seq
                read.query_qualities = quals

                # Check if the read is valid after the mutation
                if not valid_sim(read):
                    print(f"{YELLOW}WARNING: Read {read.query_name} has not been mutated correctly — skipped. {END}")
                    read.cigarstring = orig_cigar
                    read.query_sequence = orig_seq
                    read.query_qualities = orig_quals
                    continue

                # Keep MD and NM tags consistent with the mutated alignment
                _update_alignment_tags(
                    read, ref_bases, orig_seq, seq_pos, variant,
                    has_md, has_nm, ref_fasta is not None
                )

                # Add the read to the record
                var_record[variant.chr][read.reference_start][read_id] = read

                # Add the read to the indel record if it contains an indel/clip
                if check_indel_cigar(read.cigarstring):
                    indel_record[variant.chr][read.reference_start][read_id] = read

                # Get the strand of the read
                mut_strands += ["-"] if read.is_reverse else ["+"]

        except Exception as error:
            print(f"{YELLOW}WARNING: Variant {variant} could not be introduced [internal error: {error.__class__.__name__}]{END}")
            continue

        # Calculate strand bias
        b = mut_strands.count("+")
        d = mut_strands.count("-")
        a = len(reads_fwd) - b
        c = len(reads_rev) - d

        strand_bias = calculate_sb(a, b, c, d)

        # Success
        added_vars += 1
        bam_file.reset()  # Reset the BAM file to the beginning

        if added_vars <= 7:
            print(f"{GREEN}Variant {variant} introduced at frequency {achieved_af:3f} in {len(umis_to_mutate)} UMIs (SB: {strand_bias:3f}){END}")
        elif added_vars >= 8:
            print(f"{GREEN}More variants introduced... (see {var_file.name}) ({processed_vars}/{total_vars})", end="\r")
        
        var_file.write(f"{variant.chr},{variant.pos1},{variant.ref},{variant.alt},{achieved_af},{var_coverage},{len(umis_to_mutate)},{strand_bias}\n")

    stats["added_variants"] = added_vars

    return var_record


def check_read_validity(var_record, indel_record, variant, covering_reads, umi_tag=None):
    """Check if the reads are valid for mutation.

    Args:
        var_record (dict): Dictionary containing the previously mutated reads.
        indel_record (dict): Dictionary containing reads that already carry an indel
        (introduced here or pre-existing), used to correct the variant's position for
        reads with a soft-clip or indel before it - same as the actual mutation step.
        variant (Variant): Variant to be introduced.
        covering_reads (list): List of reads covering the variant.
        umi_tag (str, optional): SAM tag containing the UMI (e.g. "RX").

    Returns:
        tuple: Tuple containing the blacklisted reads and the blacklisted UMIs.
    """
    read_blacklist = []
    umi_blacklist = []
    blacklisted_umi_set = set()

    for read in covering_reads:
        read_id = get_read_id(read)

        # If the read has already been mutated, use the mutated read instead
        if read_id in var_record[variant.chr][read.reference_start]:
            read = var_record[variant.chr][read.reference_start][read_id]

        umi = get_umi_from_read(read, umi_tag=umi_tag)
        if umi is None:
            read_blacklist.append(read)
            continue

        expanded_cigar = expand_cigar(read.cigarstring)

        # If the UMI has already been blacklisted, skip the read
        if umi in blacklisted_umi_set:
            read_blacklist.append(read)
            continue

        # If the position of the variant is not in the read (e.g. deletion) blacklist the UMI
        if variant.pos0 not in read.get_reference_positions():
            read_blacklist.append(read)
            umi_blacklist.append(umi)
            blacklisted_umi_set.add(umi)
            continue

        seq_pos, cigar_pos = _resolve_read_pos(read, variant.pos0)
        seq_len = len(read.query_sequence)

        if variant.type == "MNV":
            if seq_pos + variant.length > seq_len or cigar_pos + variant.length > len(expanded_cigar):
                read_blacklist.append(read)
                umi_blacklist.append(umi)
                blacklisted_umi_set.add(umi)
                continue
            var_cigar = expanded_cigar[cigar_pos:cigar_pos + variant.length]
        elif variant.type == "DEL":
            if seq_pos + 1 + variant.length > seq_len or cigar_pos + 1 + variant.length > len(expanded_cigar):
                read_blacklist.append(read)
                umi_blacklist.append(umi)
                blacklisted_umi_set.add(umi)
                continue
            var_cigar = expanded_cigar[cigar_pos + 1:cigar_pos + 1 + variant.length]
        else:
            var_cigar = expanded_cigar[cigar_pos:cigar_pos + 1]

        # Every base spanned by an SNV/MNV/INS anchor or DEL span must be an aligned match
        if any(op not in ("M", "=", "X") for op in var_cigar):
            read_blacklist.append(read)
            umi_blacklist.append(umi)
            blacklisted_umi_set.add(umi)
            continue

    return read_blacklist, umi_blacklist


def valid_sim(read):
    """Check if the simulation has been done properly. This is done by checking
    if the length of the CIGAR string matches the length of the sequence."""
    expanded_cigar = expand_cigar(read.cigarstring)

    cigar_length = (
        len(expanded_cigar)
        - expanded_cigar.count("D")
        - expanded_cigar.count("H")
        - expanded_cigar.count("N")
        - expanded_cigar.count("P")
    )

    return cigar_length == len(read.query_sequence)


def calculate_sb(a, b, c, d):
    """Calculate strand bias from the counts of the four possible combinations of strands and mutations.

    Args:
        a (int): Number of reads with the reference allele in the forward strand.
        b (int): Number of reads with the alternative allele in the forward strand.
        c (int): Number of reads with the reference allele in the reverse strand.
        d (int): Number of reads with the alternative allele in the reverse strand.

    Returns:
        float: Strand bias. 0 if there is no strand to compare against (e.g. no
        forward-strand or no reverse-strand coverage at all at this locus).
    """
    fwd_ratio = (b / (a+b)) if (a+b) > 0 else 0.0
    rev_ratio = (d / (c+d)) if (c+d) > 0 else 0.0

    total = a+b+c+d
    mut_ratio = ((b+d) / total) if total > 0 else 0.0

    if mut_ratio == 0:
        return 0.0

    return abs(fwd_ratio - rev_ratio) / mut_ratio


def change_pos(pos, read):
    """Resolve the 0-based query sequence index and expanded-CIGAR index for the
    `pos`-th aligned reference base (`M`, `=`, `X`) in `read`, accounting for any
    preceding clips, insertions, deletions, or skips while ignoring downstream ops.
    
    Args:
        pos (int): 0-based index in `read.get_reference_positions()`.
        read (pysam.AlignedSegment): Read containing the variant.
    
    Returns:
        tuple: (seq_pos, cigar_pos)
    """
    seq_pos = 0
    cigar_pos = 0
    aligned_idx = 0

    for elem in expand_cigar(read.cigarstring):
        if elem in ("M", "=", "X"):
            if aligned_idx == pos:
                return seq_pos, cigar_pos
            aligned_idx += 1
            seq_pos += 1
            cigar_pos += 1
        elif elem in ("S", "I"):
            seq_pos += 1
            cigar_pos += 1
        elif elem in ("D", "N", "H", "P"):
            cigar_pos += 1

    return seq_pos, cigar_pos


def check_indel_cigar(cigar):
    """Return True if the CIGAR string contains an indel, clip, skip, or pad."""
    return any(op in cigar for op in ("I", "D", "S", "H", "N", "P"))


def change_cigar(cigar, variant, pos):
    """Change the CIGAR string of a read after an indel has been introduced.

    Args:
        cigar (str): CIGAR string of the read.
        variant (Variant): Variant to be introduced.
        pos (int): Position of the variant in the read.

    Returns:
        str: New CIGAR string of the read.
    """
    expanded_cigar = expand_cigar(cigar)

    if variant.type == "INS":
        new_cigar = expanded_cigar[:pos+1] + ("I" * variant.length) + expanded_cigar[pos+1:]

    elif variant.type == "DEL":
        new_cigar = expanded_cigar[:pos+1] + ("D" * variant.length) + expanded_cigar[pos + variant.length + 1:]

    new_cigar = "".join([str(len(list(group))) + key for key, group in itertools.groupby(new_cigar)])

    return new_cigar


def expand_cigar(cigar):
    """Expand a CIGAR string to a string of characters representing the identity of each base.

    Args:
        cigar (str): CIGAR string of the read to be expanded.

    Returns:
        str: Expanded CIGAR string.
    """
    cigar_groups = re.findall(CIGAR_PATTERN, cigar)
    expanded_cigar = "".join([elem[1] * int(elem[0]) for elem in cigar_groups])

    return expanded_cigar