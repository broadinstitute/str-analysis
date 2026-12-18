#!/usr/bin/env python3
"""This script detects candidate pathogenic expansions at the RFC1 locus by reading the RFC1 record of one or more
TRGT VCFs (PacBio HiFi or ONT, single-sample or multi-sample) that were genotyped with a catalog that includes the
standard RFC1 locus definition. It outputs a JSON file listing sample(s) with pathogenic expansions on both alleles
(pathogenic RFC1 motifs, as annotated by STRchive, at STRchive's pathogenic size), implying candidate diagnoses, as
well as all samples that carry one allele with an outlier expansion of pathogenic or uncertain significance motifs,
or that have such expansions on both alleles without both being of pathogenic motif and size. Unlike
check_for_pathogenic_RFC1_expansions.py for short-read ExpansionHunter output, it lists a candidate diagnosis only when
both alleles reach pathogenic size.

TRGT reports each allele's full sequence, so this script counts the repeat units of every motif on each allele and
applies STRchive's size cutoffs, which short reads can't do. check_for_pathogenic_RFC1_expansions.py (in utils/ of
https://github.com/bw2/ExpansionHunter) can't size the alleles, so it lists a sample under CandidateDiagnoses when both
expanded alleles have pathogenic motifs. Here, such a sample is listed under BiallelicExpansionsOfUncertainSignificance
unless both alleles reach pathogenic size. The two scripts use the same section names, so keep track of which script
each entry came from when combining their outputs.

Standard RFC1 locus definition:
    The repeat region of the RFC1 locus in Illumina's ExpansionHunter catalog, given to TRGT with any motif(s):
      - hg38 / GRCh38: chr4:39348424-39348479 (or 4:39348424-39348479)
      - hg19 / GRCh37: chr4:39350044-39350099 (or 4:39350044-39350099)
      - CHM13 v2.0:    chr4:39318077-39318132 (or 4:39318077-39318132)
    In the TRExplorer catalog this is the locus 4-39348424-39348479-AAAAG. The VCF record is found by its position
    (POS, which TRGT sets to the base before the repeat region, or to the first base of the repeat region in VCFs from
    TRGT versions before 1.0) and its INFO END, not by its TRID, and other records that overlap RFC1 with different
    boundaries are ignored.

STRchive CANVAS_RFC1 motif annotations (reference orientation; motifs are matched across same-strand rotations, so
e.g. AAGGG = AGGGA and CAGGG = AGGGC):
    - Reference (also benign): AAAAG
    - Benign (non-reference):  AAAGGG
    - Pathogenic:              AAGGG, ACAGG, AAAGG, CAGGG
    - Unknown significance:    AAAAA, AAAAC, AACGG, ACAAG, AAGGT, AGGGG, AAGAG, AAAAGG, AAACG, AACAG, GAGGT, ACGGG,
                               AAAAAG, CAAGG
    Motifs that STRchive doesn't list are treated like its motifs of unknown significance. Both are called motifs of
    uncertain significance below.
    Pathogenic size: at least 400 repeat units, or at least 600 for AAAGG (100-380 AAAGG units are seen in unaffected
    people).

How a sample is called:
    1. Each allele's sequence (REF or ALT without the base before the repeat region, which TRGT puts first) is
       split, from left to right, into runs of 2 or more back-to-back copies of a 5 bp or 6 bp unit (a homopolymer
       such as poly-A always into 5 bp units), and the repeat units of each motif are added up over the allele's runs,
       which gives the allele's repeat units of pathogenic, uncertain significance, benign and reference motifs. A
       sequencing error or an interruption ends a run and the next run starts after it, so it costs the 1 or 2 repeat
       units it falls in. Bases outside runs aren't counted.
    2. Each allele gets one of these labels, from its repeat units:
       - PATHOGENIC EXPANSION: at least 400 repeat units of pathogenic motifs other than AAAGG, or at least 600 repeat
         units of pathogenic motifs when AAAGG is counted.
       - Otherwise, if it has at least --min-repeat-units-of-pathogenic-or-uncertain-significance-motifs (100) repeat
         units of pathogenic and uncertain significance motifs together:
         * PATHOGENIC MOTIF BELOW PATHOGENIC SIZE: at least 80% of those units are pathogenic motifs.
         * MIXED PATHOGENIC AND UNCERTAIN SIGNIFICANCE MOTIFS: 15% to 80% of those units are pathogenic motifs.
         * MOTIF OF UNCERTAIN SIGNIFICANCE: fewer than 15% of those units are pathogenic motifs.
       - Otherwise: NO OUTLIER EXPANSION (a short allele, an expansion of the reference motif AAAAG or of the benign
         motif AAAGGG, or a smaller expansion of other motifs).
    3. The sample is listed under:
       - CandidateDiagnoses: both alleles are a PATHOGENIC EXPANSION.
       - BiallelicExpansionsOfUncertainSignificance: both alleles have one of the first 4 labels, but not both are a
         PATHOGENIC EXPANSION.
       - Carriers: one allele has one of the first 4 labels.
       - SamplesWithoutRFC1Call: the VCF has no record at the standard RFC1 locus, TRGT didn't genotype it, or the
         VCF couldn't be read.
       Samples whose alleles are all NO OUTLIER EXPANSION are counted but not listed.

A listed sample's MotifGenotypeCall joins its alleles' labels, shorter allele first, e.g. "NO OUTLIER EXPANSION /
PATHOGENIC EXPANSION". check_for_pathogenic_RFC1_expansions.py words its calls as call_non_ref_motifs.py does:
    - Its PATHOGENIC MOTIF covers both PATHOGENIC EXPANSION and PATHOGENIC MOTIF BELOW PATHOGENIC SIZE.
    - Its REFERENCE MOTIF and NON-REFERENCE SHORT ALLELE are alleles that would be NO OUTLIER EXPANSION here.
    - Its MIXED PATHOGENIC AND UNCERTAIN SIGNIFICANCE MOTIFS and MOTIF OF UNCERTAIN SIGNIFICANCE describe the same motif
      mix as the labels spelled the same way here.
That script labels expanded alleles from ReadLength // 5 repeat units on (about 30 for 150 bp reads), so it also
labels non-reference alleles that are NO OUTLIER EXPANSION here.

The default of 100 repeat units for step 2 comes from the RFC1 alleles of 2,930 GREGoR long-read samples (2,645
PacBio and 285 ONT) genotyped with TRGT: 97.5% of their 5,860 alleles have fewer than 100 repeat units of pathogenic
and uncertain significance motifs (median 0, 95th percentile 44, 99th percentile 419), so alleles with 100 or more
are outliers. Total allele size wasn't used for this because 39% of the alleles are expansions of the reference motif
to 30-200 repeat units.

Each listed sample's entry gives, for each allele (shorter allele first): its label, its size, the range of sizes
(ALLR), number of spanning reads (SD), purity relative to the catalog's motif (AP) and mean methylation (AM, from 0
to 1, also for VCFs from older TRGT versions that declare AM as an Integer from 0 to 255) that TRGT reported, its
repeat units of each motif class, the repeat units and longest run of each motif, and the sequence written as its
runs, e.g. "(AAAAG)11 A (AAGGG)512", with units spelled as they appear in the sequence (so a run of AAGGG can be
written (GGAAG)) and bases outside runs written out.

A sample's SampleId is its name in the VCF header. TRGT takes that name from the BAM, so it can differ from the name
of the VCF file, and it is "UnnamedSample" when the BAM has none. When several input VCFs have the same name in their
headers, a warning lists those names, and the InputPath of each entry tells the samples apart.

Limitations:
    - TRGT genotypes a locus from reads that span it. If no read spans a very long allele, TRGT reports the sample as
      homozygous for the other allele, and this script can't tell. Each entry has Warnings when TRGT reported the
      same sequence for both alleles, and when a listed allele's sequence comes from 1 spanning read or none.
    - Calls that count as pathogenic only because of AAAGG are flagged with PathogenicLabelDependsOnAAAGG.
    - Repeat units are counted only in runs of 2 or more identical units, so an allele's repeat units add up to
      less than its size: by 1-3% for most expanded alleles (sequencing errors and interruptions), and by much more
      for an allele in which 2 motifs alternate unit by unit, or one whose sequence has an error in most units (some
      ONT alleles built from 1 read). An allele whose size is just above 400 repeat units can therefore have fewer
      than 400 repeat units of pathogenic motifs and be labeled PATHOGENIC MOTIF BELOW PATHOGENIC SIZE.
      SizeInRepeatUnits and BasesOutsideMotifRuns show when this applies.

Usage:
    python3 -m str_analysis.check_TRGT_vcf_for_pathogenic_RFC1_expansions sample1.vcf.gz [sample2.vcf.gz ...] \\
        --output-path RFC1_pathogenic_expansions.json
    python3 -m str_analysis.check_TRGT_vcf_for_pathogenic_RFC1_expansions --input-paths-file vcf_paths.txt --threads 8

Inputs can be local or gs:// paths. A bgzipped VCF with a .tbi or .csi index is read with tabix (the htslib command),
which a gs:// path requires; a local VCF without an index is read from start to end. Reading gs:// files from a
bucket that isn't public needs the GCS_OAUTH_TOKEN environment variable, e.g.
export GCS_OAUTH_TOKEN=$(gcloud auth print-access-token)
"""

import argparse
import collections
import concurrent.futures
import json
import os
import re
import shutil
import time

from str_analysis.utils.trgt_vcf_utils import (
    check_if_header_line_declares_am_on_0_to_255_scale, is_gcs_path, parse_mean_methylation,
    parse_per_allele_format_value, parse_sample_alleles_in_per_allele_field_order,
    read_vcf_header_and_records_in_intervals)

# The repeat region of the RFC1 locus in Illumina's ExpansionHunter catalog, as (chromosome without "chr", 0-based
# start, end), and the genome each is on. A TRGT VCF record's POS is the 1-based position of the base before the
# repeat region, which equals the 0-based start (in VCFs from TRGT versions before 1.0, it is the next base).
STANDARD_RFC1_REFERENCE_REGIONS = {
    ("4", 39348424, 39348479): "hg38",
    ("4", 39350044, 39350099): "hg19",
    ("4", 39318077, 39318132): "CHM13 v2.0",
}
RFC1_REFERENCE_MOTIF_SIZE = 5
# Sizes of the units that an allele's sequence is split into: all STRchive RFC1 motifs are 5 bp or 6 bp
RFC1_MOTIF_SIZES = (5, 6)

# From STRchive's CANVAS_RFC1 record in data/STRchive-loci.json (https://github.com/dashnowlab/STRchive, commit
# 213b602, 2026-11-24), reference orientation
STRCHIVE_SOURCE_URL = "https://github.com/dashnowlab/STRchive/blob/213b602/data/STRchive-loci.json"
STRCHIVE_LOCUS_URL = "https://strchive.org/loci/canvas_rfc1/"
STRCHIVE_REFERENCE_MOTIFS = ("AAAAG",)
STRCHIVE_PATHOGENIC_MOTIFS = ("AAGGG", "ACAGG", "AAAGG", "CAGGG")
STRCHIVE_BENIGN_MOTIFS = ("AAAAG", "AAAGGG")
STRCHIVE_UNKNOWN_SIGNIFICANCE_MOTIFS = (
    "AAAAA", "AAAAC", "AACGG", "ACAAG", "AAGGT", "AGGGG", "AAGAG",
    "AAAAGG", "AAACG", "AACAG", "GAGGT", "ACGGG", "AAAAAG", "CAAGG",
)
STRCHIVE_BENIGN_MAX_REPEAT_UNITS = 11
STRCHIVE_INTERMEDIATE_RANGE = (11, 200)
STRCHIVE_PATHOGENIC_MIN_REPEAT_UNITS = 400
STRCHIVE_PATHOGENIC_MAX_REPEAT_UNITS = 2750
AAAGG_MOTIF = "AAAGG"
AAAGG_PATHOGENIC_MIN_REPEAT_UNITS = 600

MOTIF_CLASS_REFERENCE = "reference"
MOTIF_CLASS_BENIGN_NON_REFERENCE = "benign"
MOTIF_CLASS_PATHOGENIC = "pathogenic"
MOTIF_CLASS_UNKNOWN_SIGNIFICANCE = "unknown significance in STRchive"
MOTIF_CLASS_NOT_IN_STRCHIVE = "not in STRchive"

# Allele labels
ALLELE_LABEL_PATHOGENIC_EXPANSION = "PATHOGENIC EXPANSION"
ALLELE_LABEL_PATHOGENIC_MOTIF_BELOW_PATHOGENIC_SIZE = "PATHOGENIC MOTIF BELOW PATHOGENIC SIZE"
ALLELE_LABEL_MIXED_PATHOGENIC_AND_UNCERTAIN = "MIXED PATHOGENIC AND UNCERTAIN SIGNIFICANCE MOTIFS"
ALLELE_LABEL_UNCERTAIN = "MOTIF OF UNCERTAIN SIGNIFICANCE"
ALLELE_LABEL_NO_OUTLIER_EXPANSION = "NO OUTLIER EXPANSION"
ALLELE_LABELS_THAT_GET_A_SAMPLE_LISTED = (
    ALLELE_LABEL_PATHOGENIC_EXPANSION, ALLELE_LABEL_PATHOGENIC_MOTIF_BELOW_PATHOGENIC_SIZE,
    ALLELE_LABEL_MIXED_PATHOGENIC_AND_UNCERTAIN, ALLELE_LABEL_UNCERTAIN,
)
ALLELE_LABELS_WITH_A_PATHOGENIC_MOTIF = (
    ALLELE_LABEL_PATHOGENIC_EXPANSION, ALLELE_LABEL_PATHOGENIC_MOTIF_BELOW_PATHOGENIC_SIZE,
    ALLELE_LABEL_MIXED_PATHOGENIC_AND_UNCERTAIN,
)

# Output sections
CANDIDATE_DIAGNOSES = "CandidateDiagnoses"
BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE = "BiallelicExpansionsOfUncertainSignificance"
CARRIERS = "Carriers"
SAMPLES_WITHOUT_RFC1_CALL = "SamplesWithoutRFC1Call"
OUTPUT_SECTIONS = (
    CANDIDATE_DIAGNOSES, BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE, CARRIERS, SAMPLES_WITHOUT_RFC1_CALL,
)

# Among an allele's repeat units of pathogenic and uncertain significance motifs, the share that pathogenic motifs
# need for the label PATHOGENIC MOTIF BELOW PATHOGENIC SIZE, and the smaller share they need for the label MIXED
# PATHOGENIC AND UNCERTAIN SIGNIFICANCE MOTIFS.
MIN_PATHOGENIC_SHARE_FOR_PATHOGENIC_MOTIF_LABEL = 0.8
MIN_PATHOGENIC_SHARE_FOR_MIXED_MOTIFS_LABEL = 0.15

# Among the 5,860 RFC1 alleles of 2,930 GREGoR long-read samples (2,645 PacBio, 285 ONT) genotyped with TRGT, 97.5%
# have fewer than 100 repeat units of pathogenic and uncertain significance motifs (median 0, 95th percentile 44,
# 99th percentile 419), so an allele with 100 or more is an outlier
DEFAULT_MIN_REPEAT_UNITS_OF_PATHOGENIC_OR_UNCERTAIN_SIGNIFICANCE_MOTIFS = 100

VCF_SUFFIXES = (".vcf", ".vcf.gz", ".vcf.bgz")

# Reading a gs:// file can time out when many are read at once. As in check_for_pathogenic_RFC1_expansions.py, a VCF
# is read up to 4 times, pausing this many seconds after each failed attempt, before it is listed in
# SamplesWithoutRFC1Call.
READ_RETRY_PAUSES_SECONDS = (10, 20, 40)


def get_rotation_key(motif):
    """Returns the alphabetically first same-strand rotation of a motif, so that rotations of one motif get the same
    key."""
    return min(motif[i:] + motif[:i] for i in range(len(motif)))


def build_strchive_motif_lookups():
    """Returns ({rotation key: STRchive's spelling of the motif}, {rotation key: motif class}) for STRchive's RFC1
    motifs."""
    strchive_spelling_by_rotation_key = {}
    motif_class_by_rotation_key = {}
    for motifs, motif_class in (
            (STRCHIVE_UNKNOWN_SIGNIFICANCE_MOTIFS, MOTIF_CLASS_UNKNOWN_SIGNIFICANCE),
            (STRCHIVE_BENIGN_MOTIFS, MOTIF_CLASS_BENIGN_NON_REFERENCE),
            (STRCHIVE_PATHOGENIC_MOTIFS, MOTIF_CLASS_PATHOGENIC),
            (STRCHIVE_REFERENCE_MOTIFS, MOTIF_CLASS_REFERENCE)):
        for motif in motifs:
            strchive_spelling_by_rotation_key[get_rotation_key(motif)] = motif
            motif_class_by_rotation_key[get_rotation_key(motif)] = motif_class
    return strchive_spelling_by_rotation_key, motif_class_by_rotation_key


STRCHIVE_SPELLING_BY_ROTATION_KEY, MOTIF_CLASS_BY_ROTATION_KEY = build_strchive_motif_lookups()
AAAGG_ROTATION_KEY = get_rotation_key(AAAGG_MOTIF)


def normalize_motif(motif):
    """Returns STRchive's spelling of a motif if STRchive lists any rotation of it, and its alphabetically first
    rotation otherwise, so that a motif gets one name whichever rotation of it a run starts with."""
    rotation_key = get_rotation_key(motif)
    return STRCHIVE_SPELLING_BY_ROTATION_KEY.get(rotation_key, rotation_key)


def classify_motif(motif):
    """Returns the STRchive class of an RFC1 motif (reference orientation, any rotation)."""
    return MOTIF_CLASS_BY_ROTATION_KEY.get(get_rotation_key(motif), MOTIF_CLASS_NOT_IN_STRCHIVE)


def split_sequence_into_motif_runs(sequence):
    """Splits an allele sequence, from left to right, into runs of 2 or more back-to-back copies of a 5 bp or 6 bp
    unit and the stretches of bases between such runs. At each position the unit size whose run covers more bases
    is taken (5 bp if they cover the same number), and a position where neither size starts a run is left outside.
    A homopolymer is always split into 5 bp units, since STRchive lists poly-A as the 5 bp motif AAAAA.

    Args:
        sequence (str): the allele's repeat sequence, in upper case.

    Returns:
        list: (unit, number of copies) tuples that spell out the sequence in order. A tuple with 2 or more copies is a
            run of that unit, as it appears in the sequence (so a run of AAGGG can be reported as GGGAA). A tuple with
            1 copy holds a stretch of bases outside runs.
    """
    motif_runs = []
    start_of_bases_outside_runs = 0
    position = 0
    while position < len(sequence):
        longest_run_unit, longest_run_copies = "", 0
        for motif_size in RFC1_MOTIF_SIZES:
            unit = sequence[position:position + motif_size]
            if len(unit) < motif_size or not re.fullmatch("[ACGT]+", unit):
                continue
            # a run of a 6 bp homopolymer unit often covers a few more bases than the 5 bp one
            if motif_size > RFC1_REFERENCE_MOTIF_SIZE and len(set(unit)) == 1:
                continue
            copies = 1
            while sequence.startswith(unit, position + copies * motif_size):
                copies += 1
            if copies >= 2 and copies * motif_size > longest_run_copies * len(longest_run_unit):
                longest_run_unit, longest_run_copies = unit, copies
        if not longest_run_unit:
            position += 1
            continue
        if position > start_of_bases_outside_runs:
            motif_runs.append((sequence[start_of_bases_outside_runs:position], 1))
        motif_runs.append((longest_run_unit, longest_run_copies))
        position += longest_run_copies * len(longest_run_unit)
        start_of_bases_outside_runs = position
    if len(sequence) > start_of_bases_outside_runs:
        motif_runs.append((sequence[start_of_bases_outside_runs:], 1))
    return motif_runs


def format_motif_runs(motif_runs):
    """Returns motif runs as a string such as "(AAAAG)11 A (AAGGG)512", with bases outside runs written out."""
    return " ".join(f"({unit}){copies}" if copies >= 2 else unit for unit, copies in motif_runs)


def count_repeat_units_per_motif(motif_runs):
    """Adds up the repeat units of each motif over an allele's runs.

    Args:
        motif_runs (list): the (unit, number of copies) tuples from split_sequence_into_motif_runs.

    Returns:
        dict: {motif: {"Class": its STRchive class, "RepeatUnits": total over its runs, "LongestRunInRepeatUnits":
            its longest run}}, with motifs named by normalize_motif, most repeat units first.
    """
    repeat_units_per_motif = {}
    for unit, copies in motif_runs:
        if copies < 2:
            continue
        motif = normalize_motif(unit)
        motif_record = repeat_units_per_motif.setdefault(
            motif, {"Class": classify_motif(motif), "RepeatUnits": 0, "LongestRunInRepeatUnits": 0})
        motif_record["RepeatUnits"] += copies
        motif_record["LongestRunInRepeatUnits"] = max(motif_record["LongestRunInRepeatUnits"], copies)
    return dict(sorted(repeat_units_per_motif.items(), key=lambda item: (-item[1]["RepeatUnits"], item[0])))


def sum_repeat_units_by_motif_class(repeat_units_per_motif):
    """Returns {"pathogenic": n, "pathogenic_excluding_AAAGG": n, "uncertain": n, "benign_non_reference": n,
    "reference": n} from count_repeat_units_per_motif's result. "uncertain" covers STRchive's motifs of unknown
    significance and motifs STRchive doesn't list."""
    sums = {"pathogenic": 0, "pathogenic_excluding_AAAGG": 0, "uncertain": 0, "benign_non_reference": 0,
            "reference": 0}
    for motif, motif_record in repeat_units_per_motif.items():
        repeat_units = motif_record["RepeatUnits"]
        if motif_record["Class"] == MOTIF_CLASS_PATHOGENIC:
            sums["pathogenic"] += repeat_units
            if get_rotation_key(motif) != AAAGG_ROTATION_KEY:
                sums["pathogenic_excluding_AAAGG"] += repeat_units
        elif motif_record["Class"] == MOTIF_CLASS_REFERENCE:
            sums["reference"] += repeat_units
        elif motif_record["Class"] == MOTIF_CLASS_BENIGN_NON_REFERENCE:
            sums["benign_non_reference"] += repeat_units
        else:
            sums["uncertain"] += repeat_units
    return sums


def label_allele(repeat_units_by_motif_class, min_repeat_units_of_pathogenic_or_uncertain_significance_motifs):
    """Returns an allele's label (one of the ALLELE_LABEL_ constants; see the module docstring for the rules).

    Args:
        repeat_units_by_motif_class (dict): the allele's repeat units of each motif class, from
            sum_repeat_units_by_motif_class.
        min_repeat_units_of_pathogenic_or_uncertain_significance_motifs (int): the fewest repeat units of pathogenic
            and uncertain significance motifs together that get an allele a label other than
            ALLELE_LABEL_NO_OUTLIER_EXPANSION when it isn't a pathogenic expansion. At least 1, since an allele with
            none would otherwise pass the pathogenic share checks below (0 >= 0.8 * 0).
    """
    pathogenic_units = repeat_units_by_motif_class["pathogenic"]
    pathogenic_or_uncertain_units = pathogenic_units + repeat_units_by_motif_class["uncertain"]
    if (repeat_units_by_motif_class["pathogenic_excluding_AAAGG"] >= STRCHIVE_PATHOGENIC_MIN_REPEAT_UNITS
            or pathogenic_units >= AAAGG_PATHOGENIC_MIN_REPEAT_UNITS):
        return ALLELE_LABEL_PATHOGENIC_EXPANSION
    if pathogenic_or_uncertain_units < min_repeat_units_of_pathogenic_or_uncertain_significance_motifs:
        return ALLELE_LABEL_NO_OUTLIER_EXPANSION
    if pathogenic_units >= MIN_PATHOGENIC_SHARE_FOR_PATHOGENIC_MOTIF_LABEL * pathogenic_or_uncertain_units:
        return ALLELE_LABEL_PATHOGENIC_MOTIF_BELOW_PATHOGENIC_SIZE
    if pathogenic_units >= MIN_PATHOGENIC_SHARE_FOR_MIXED_MOTIFS_LABEL * pathogenic_or_uncertain_units:
        return ALLELE_LABEL_MIXED_PATHOGENIC_AND_UNCERTAIN
    return ALLELE_LABEL_UNCERTAIN


def check_whether_allele_label_depends_on_aaagg(
        allele_label, repeat_units_by_motif_class, min_repeat_units_of_pathogenic_or_uncertain_significance_motifs):
    """Returns whether an allele has its label only because AAAGG counts as a pathogenic motif, i.e. whether
    label_allele gives it another label when its AAAGG repeat units count as uncertain significance instead. That is
    a PATHOGENIC EXPANSION with fewer than 400 repeat units of the other pathogenic motifs, or a PATHOGENIC MOTIF BELOW
    PATHOGENIC SIZE or MIXED PATHOGENIC AND UNCERTAIN SIGNIFICANCE MOTIFS allele whose other pathogenic motifs don't
    reach the label's share.

    Args:
        allele_label (str): the allele's label from label_allele.
        repeat_units_by_motif_class (dict): the allele's repeat units of each motif class, from
            sum_repeat_units_by_motif_class.
        min_repeat_units_of_pathogenic_or_uncertain_significance_motifs (int): the value given to label_allele.
    """
    aaagg_units = repeat_units_by_motif_class["pathogenic"] - repeat_units_by_motif_class["pathogenic_excluding_AAAGG"]
    label_with_aaagg_as_uncertain_significance = label_allele({
        **repeat_units_by_motif_class,
        "pathogenic": repeat_units_by_motif_class["pathogenic_excluding_AAAGG"],
        "uncertain": repeat_units_by_motif_class["uncertain"] + aaagg_units,
    }, min_repeat_units_of_pathogenic_or_uncertain_significance_motifs)
    return label_with_aaagg_as_uncertain_significance != allele_label


def summarize_allele(sequence, min_repeat_units_of_pathogenic_or_uncertain_significance_motifs):
    """Returns the output fields that describe one allele, computed from its sequence.

    Args:
        sequence (str): the allele's repeat sequence (without the base before the repeat region).
        min_repeat_units_of_pathogenic_or_uncertain_significance_motifs (int): see label_allele.

    Returns:
        dict: Label, PathogenicLabelDependsOnAAAGG, SizeInBasePairs, SizeInRepeatUnits (base pairs / 5),
            RepeatUnitsByMotifClass, BasesOutsideMotifRuns, RepeatUnitsPerMotif and MotifRuns.
    """
    motif_runs = split_sequence_into_motif_runs(sequence.upper())
    repeat_units_per_motif = count_repeat_units_per_motif(motif_runs)
    repeat_units_by_motif_class = sum_repeat_units_by_motif_class(repeat_units_per_motif)
    allele_label = label_allele(
        repeat_units_by_motif_class, min_repeat_units_of_pathogenic_or_uncertain_significance_motifs)
    return {
        "Label": allele_label,
        "PathogenicLabelDependsOnAAAGG": check_whether_allele_label_depends_on_aaagg(
            allele_label, repeat_units_by_motif_class,
            min_repeat_units_of_pathogenic_or_uncertain_significance_motifs),
        "SizeInBasePairs": len(sequence),
        "SizeInRepeatUnits": round(len(sequence) / RFC1_REFERENCE_MOTIF_SIZE, 1),
        "RepeatUnitsByMotifClass": repeat_units_by_motif_class,
        "BasesOutsideMotifRuns": sum(len(unit) for unit, copies in motif_runs if copies < 2),
        "RepeatUnitsPerMotif": repeat_units_per_motif,
        "MotifRuns": format_motif_runs(motif_runs),
    }


def parse_called_alleles(record_fields, sample_index, alleles_start_with_padding_base=True,
                         am_is_on_0_to_255_scale=False):
    """Parses one sample's alleles from a TRGT VCF record.

    Args:
        record_fields (list): the record's tab-separated fields.
        sample_index (int): which sample column to read, 0 being the first.
        alleles_start_with_padding_base (bool): whether REF and ALT start with the base before the repeat region, as
            they do from TRGT 1.0 on.
        am_is_on_0_to_255_scale (bool): whether the VCF declares AM as an Integer from 0 to 255, as older TRGT
            versions did.

    Returns:
        tuple: (the GT string, alleles). alleles is a list with one dict per allele, in the order of TRGT's per-allele
            values (see split_genotype_into_allele_indices_in_per_allele_field_order), holding its Sequence (REF or
            ALT without the padding base) and the values TRGT reported for it (SizeRangeInBasePairs from ALLR, or
            from ALCI in VCFs from TRGT 0.3, NumSpanningReads from SD, PurityRelativeToCatalogMotifs from AP,
            MeanMethylation from AM, from 0 to 1; None for a missing value), or None if TRGT didn't genotype the
            sample.
    """
    genotype, sample_values, allele_sequences, allele_indices = parse_sample_alleles_in_per_allele_field_order(
        record_fields, record_fields[9 + sample_index], alleles_start_with_padding_base)
    if not all(index.isdigit() and int(index) < len(allele_sequences) for index in allele_indices):
        return genotype, None

    return genotype, [{
        "Sequence": allele_sequences[int(allele_index)],
        # TRGT 0.3 called this field ALCI
        "SizeRangeInBasePairs": parse_per_allele_format_value(
            sample_values.get("ALLR", sample_values.get("ALCI")), position, str),
        "NumSpanningReads": parse_per_allele_format_value(sample_values.get("SD"), position, int),
        "PurityRelativeToCatalogMotifs": parse_per_allele_format_value(sample_values.get("AP"), position, float),
        "MeanMethylation": parse_mean_methylation(sample_values.get("AM"), position, am_is_on_0_to_255_scale),
    } for position, allele_index in enumerate(allele_indices)]


def call_sample(allele_labels):
    """Decides which output section a sample belongs in from its alleles' labels.

    Args:
        allele_labels (list): the label of each allele (1 for a hemizygous call, otherwise 2).

    Returns:
        tuple: (section name, or None if no allele has a label that gets a sample listed; the reason).
    """
    num_listed_alleles = sum(label in ALLELE_LABELS_THAT_GET_A_SAMPLE_LISTED for label in allele_labels)
    num_pathogenic_expansions = allele_labels.count(ALLELE_LABEL_PATHOGENIC_EXPANSION)
    if num_listed_alleles == 0:
        return None, "No allele has an outlier expansion of pathogenic or uncertain significance motifs"
    if len(allele_labels) >= 2 and num_pathogenic_expansions == len(allele_labels):
        return CANDIDATE_DIAGNOSES, "Both alleles have pathogenic motifs at pathogenic size"
    if len(allele_labels) >= 2 and num_listed_alleles == len(allele_labels):
        return BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE, (
            "Both alleles have an outlier expansion of pathogenic or uncertain significance motifs, and "
            + ("only one of them" if num_pathogenic_expansions else "neither")
            + " has pathogenic motifs at pathogenic size")
    if len(allele_labels) == 1:
        return CARRIERS, ("TRGT reported one allele, which has an outlier expansion of pathogenic or uncertain "
                          "significance motifs")
    return CARRIERS, ("One allele has an outlier expansion of pathogenic or uncertain significance motifs, and the "
                      "other doesn't")


def check_sample(record_fields, sample_index, min_repeat_units_of_pathogenic_or_uncertain_significance_motifs,
                 alleles_start_with_padding_base=True, am_is_on_0_to_255_scale=False):
    """Calls one sample from the standard RFC1 record of a TRGT VCF.

    Args:
        record_fields (list): the record's tab-separated fields.
        sample_index (int): which sample column to read, 0 being the first.
        min_repeat_units_of_pathogenic_or_uncertain_significance_motifs (int): see label_allele.
        alleles_start_with_padding_base (bool): see parse_called_alleles.
        am_is_on_0_to_255_scale (bool): see parse_called_alleles.

    Returns:
        tuple: (section name or None, dict of the output fields that describe the call).
    """
    genotype, alleles = parse_called_alleles(
        record_fields, sample_index, alleles_start_with_padding_base, am_is_on_0_to_255_scale)
    if alleles is None:
        return SAMPLES_WITHOUT_RFC1_CALL, {
            "Genotype": genotype, "Reason": "TRGT didn't genotype the RFC1 locus in this sample"}
    alleles.sort(key=lambda allele: len(allele["Sequence"]))
    allele_records = []
    for allele in alleles:
        sequence = allele.pop("Sequence")
        allele_summary = summarize_allele(sequence, min_repeat_units_of_pathogenic_or_uncertain_significance_motifs)
        allele_records.append({
            **{key: allele_summary[key] for key in (
                "Label", "PathogenicLabelDependsOnAAAGG", "SizeInBasePairs", "SizeInRepeatUnits")},
            **allele,
            **{key: allele_summary[key] for key in (
                "RepeatUnitsByMotifClass", "BasesOutsideMotifRuns", "RepeatUnitsPerMotif", "MotifRuns")},
        })
    allele_labels = [allele_record["Label"] for allele_record in allele_records]
    section, reason = call_sample(allele_labels)
    return section, {
        "Genotype": genotype,
        "CallCategory": section,
        "MotifGenotypeCall": " / ".join(allele_labels),
        "ContainsPathogenicMotif": any(label in ALLELE_LABELS_WITH_A_PATHOGENIC_MOTIF for label in allele_labels),
        "PathogenicLabelDependsOnAAAGG": any(
            allele_record["PathogenicLabelDependsOnAAAGG"] for allele_record in allele_records),
        "Reason": reason,
        "Warnings": collect_warnings(re.split("[/|]", genotype), allele_records),
        "Alleles": allele_records,
    }


def collect_warnings(allele_indices, allele_records):
    """Returns the warnings about how well TRGT's reads support a sample's alleles.

    Args:
        allele_indices (list): the allele indices of the sample's GT, e.g. ["1", "1"].
        allele_records (list): the sample's allele records, each with Label and NumSpanningReads.
    """
    warnings = []
    is_listed = any(record["Label"] in ALLELE_LABELS_THAT_GET_A_SAMPLE_LISTED for record in allele_records)
    if is_listed and len(allele_indices) >= 2 and len(set(allele_indices)) == 1:
        num_spanning_reads = [record["NumSpanningReads"] for record in allele_records]
        warnings.append(
            f"TRGT reported the same sequence for both alleles (spanning reads per allele: "
            f"{', '.join('unknown' if n is None else str(n) for n in num_spanning_reads)}). It also does this when "
            f"reads from only one allele span the locus, so the other allele may be different")
    for allele_number, record in enumerate(allele_records, start=1):
        if (record["Label"] in ALLELE_LABELS_THAT_GET_A_SAMPLE_LISTED and record["NumSpanningReads"] is not None
                and record["NumSpanningReads"] <= 1):
            warnings.append(f"The sequence of allele {allele_number} comes from {record['NumSpanningReads']} spanning "
                            f"read(s), so its size and motifs are less certain")
    return warnings


def find_sample_ids_and_standard_rfc1_records(vcf_lines):
    """Finds the sample ids and the record(s) at a standard RFC1 region among the lines of a TRGT VCF.

    Args:
        vcf_lines (iterable): VCF lines, header included.

    Returns:
        tuple: (the sample ids from the #CHROM line, or None if there is no such line; the records whose chromosome,
            repeat region start and INFO END match a standard RFC1 region, each as a (list of its tab-separated
            fields, its reference region such as "chr4:39348424-39348479", its genome, whether its alleles start with
            a padding base, whether the VCF's AM is on a 0 to 255 scale) tuple).
    """
    sample_ids = None
    trgt_version = None
    has_alci_format_field = False
    am_is_on_0_to_255_scale = False
    alleles_start_with_padding_base = True
    rfc1_records = []
    for line in vcf_lines:
        if line.startswith("##trgtVersion="):
            trgt_version = line[len("##trgtVersion="):]
            continue
        if line.startswith("##FORMAT=<ID=ALCI,"):
            has_alci_format_field = True
            continue
        if check_if_header_line_declares_am_on_0_to_255_scale(line):
            am_is_on_0_to_255_scale = True
            continue
        if line.startswith("#CHROM"):
            sample_ids = line.split("\t")[9:]
            # TRGT versions before 1.0 wrote no padding base: their POS is the first base of the repeat region. The
            # oldest ones (0.3 and 0.4) wrote no ##trgtVersion line, and are recognized, as TRGT itself does, by
            # their ALCI field or their Integer AM field.
            alleles_start_with_padding_base = not (
                trgt_version.startswith("0.") if trgt_version is not None
                else has_alci_format_field or am_is_on_0_to_255_scale)
            continue
        if not line.startswith(("chr4\t", "4\t")):
            continue
        fields = line.split("\t")
        end_match = re.search(r"(?:^|;)END=(\d+)", fields[7])
        if not end_match:
            continue
        start = int(fields[1]) - (0 if alleles_start_with_padding_base else 1)
        end = int(end_match.group(1))
        genome = STANDARD_RFC1_REFERENCE_REGIONS.get((fields[0].replace("chr", ""), start, end))
        if genome:
            rfc1_records.append((
                fields, f"{fields[0]}:{start}-{end}", genome, alleles_start_with_padding_base, am_is_on_0_to_255_scale))
    return sample_ids, rfc1_records


def check_vcf(vcf_path, min_repeat_units_of_pathogenic_or_uncertain_significance_motifs):
    """Calls every sample of one TRGT VCF.

    Args:
        vcf_path (str): a local or gs:// path.
        min_repeat_units_of_pathogenic_or_uncertain_significance_motifs (int): see label_allele.

    Returns:
        list: one (section name or None, entry dict) tuple per sample, with the sample's name in the VCF header as
            its SampleId. A VCF that couldn't be read (after a pause following each failed attempt, see
            READ_RETRY_PAUSES_SECONDS), or that has no #CHROM line, gets one SAMPLES_WITHOUT_RFC1_CALL entry
            whose SampleId is None.
    """
    for pause_seconds in READ_RETRY_PAUSES_SECONDS + (None,):
        try:
            # With tabix, only the records that overlap the first base of a standard RFC1 region are read. That base
            # is at the 0-based start + 1 in 1-based coordinates, and records with and without a padding base both
            # cover it.
            sample_ids, rfc1_records = find_sample_ids_and_standard_rfc1_records(
                read_vcf_header_and_records_in_intervals(vcf_path, [
                    (chromosome, start + 1, start + 1) for chromosome, start, _ in STANDARD_RFC1_REFERENCE_REGIONS]))
            break
        except (OSError, EOFError, UnicodeDecodeError, IndexError, ValueError) as e:
            if pause_seconds is None:
                print(f"ERROR: couldn't read {vcf_path} after {len(READ_RETRY_PAUSES_SECONDS) + 1} attempts: "
                      f"{type(e).__name__}: {e}")
                return [(SAMPLES_WITHOUT_RFC1_CALL, {
                    "SampleId": None, "InputPath": vcf_path,
                    "Reason": f"The file couldn't be read: {type(e).__name__}: {e}"})]
            print(f"WARNING: reading {vcf_path} failed ({type(e).__name__}: {e}); retrying in {pause_seconds}s")
            time.sleep(pause_seconds)
    if sample_ids is None:
        return [(SAMPLES_WITHOUT_RFC1_CALL, {
            "SampleId": None, "InputPath": vcf_path, "Reason": "The file has no #CHROM header line"})]

    if not rfc1_records:
        return [(SAMPLES_WITHOUT_RFC1_CALL, {
            "SampleId": sample_id, "InputPath": vcf_path,
            "Reason": "No record at a standard RFC1 region (the locus wasn't in the catalog with these boundaries, or "
                      "TRGT skipped it)"}) for sample_id in sample_ids]

    record_fields, reference_region, genome, alleles_start_with_padding_base, am_is_on_0_to_255_scale = rfc1_records[0]
    trid_match = re.search(r"(?:^|;)TRID=([^;]+)", record_fields[7])
    record_description = {
        "TRID": trid_match.group(1) if trid_match else None, "ReferenceRegion": reference_region, "Genome": genome}
    results = []
    for sample_index, sample_id in enumerate(sample_ids):
        section, call_fields = check_sample(
            record_fields, sample_index, min_repeat_units_of_pathogenic_or_uncertain_significance_motifs,
            alleles_start_with_padding_base, am_is_on_0_to_255_scale)
        entry = {"SampleId": sample_id, "InputPath": vcf_path, **record_description, **call_fields}
        if len(rfc1_records) > 1:
            entry.setdefault("Warnings", []).append(
                f"The VCF has {len(rfc1_records)} records at the standard RFC1 region; the first one was used")
        results.append((section, entry))
    return results


def find_sample_ids_of_more_than_one_sample(results):
    """Returns the SampleIds that more than one sample has, sorted, e.g. the "UnnamedSample" that TRGT writes in the
    header of VCFs from BAMs without a sample name.

    Args:
        results (list): the (section name or None, entry dict) tuples of all inputs.
    """
    sample_id_counts = collections.Counter(entry["SampleId"] for _, entry in results if entry["SampleId"] is not None)
    return sorted(sample_id for sample_id, count in sample_id_counts.items() if count > 1)


def build_output(results, min_repeat_units_of_pathogenic_or_uncertain_significance_motifs):
    """Returns the output JSON's contents.

    Args:
        results (list): the (section name or None, entry dict) tuples of all inputs.
        min_repeat_units_of_pathogenic_or_uncertain_significance_motifs (int): the value used for the calls.
    """
    entries_by_section = {section: [entry for name, entry in results if name == section] for section in OUTPUT_SECTIONS}
    for section in (CANDIDATE_DIAGNOSES, BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE, CARRIERS):
        # Entries with a pathogenic motif first, and among those, the ones that don't depend on AAAGG first
        entries_by_section[section].sort(key=lambda entry: (
            not entry["ContainsPathogenicMotif"], entry["PathogenicLabelDependsOnAAAGG"], entry["SampleId"],
            entry["InputPath"]))
    # The SampleId is None for a VCF that couldn't be read
    entries_by_section[SAMPLES_WITHOUT_RFC1_CALL].sort(key=lambda entry: (entry["SampleId"] or "", entry["InputPath"]))
    carriers = entries_by_section[CARRIERS]
    carriers_of_a_pathogenic_expansion = [
        entry for entry in carriers
        if any(allele["Label"] == ALLELE_LABEL_PATHOGENIC_EXPANSION for allele in entry["Alleles"])]
    return {
        "Description": __doc__.split("\n\n")[0].replace("\n", " "),
        "STRchiveRFC1Annotations": {
            "Source": STRCHIVE_SOURCE_URL,
            "LocusUrl": STRCHIVE_LOCUS_URL,
            "LocusId": "CANVAS_RFC1",
            "Gene": "RFC1",
            "Disease": "Cerebellar ataxia, neuropathy, and vestibular areflexia syndrome (CANVAS)",
            "Inheritance": "AR",
            "ReferenceOrientationMotifs": {
                "Reference": list(STRCHIVE_REFERENCE_MOTIFS),
                "Pathogenic": list(STRCHIVE_PATHOGENIC_MOTIFS),
                "Benign": list(STRCHIVE_BENIGN_MOTIFS),
                "UnknownSignificance": list(STRCHIVE_UNKNOWN_SIGNIFICANCE_MOTIFS),
            },
            "SizeRanges": {
                "BenignMaxRepeatUnits": STRCHIVE_BENIGN_MAX_REPEAT_UNITS,
                "IntermediateRepeatUnitsRange": list(STRCHIVE_INTERMEDIATE_RANGE),
                "PathogenicMinRepeatUnits": STRCHIVE_PATHOGENIC_MIN_REPEAT_UNITS,
                "PathogenicMaxRepeatUnits": STRCHIVE_PATHOGENIC_MAX_REPEAT_UNITS,
                "AAAGGPathogenicMinRepeatUnits": AAAGG_PATHOGENIC_MIN_REPEAT_UNITS,
            },
        },
        "Thresholds": {
            "min_repeat_units_of_pathogenic_motifs_excluding_AAAGG_for_pathogenic_expansion":
                STRCHIVE_PATHOGENIC_MIN_REPEAT_UNITS,
            "min_repeat_units_of_pathogenic_motifs_including_AAAGG_for_pathogenic_expansion":
                AAAGG_PATHOGENIC_MIN_REPEAT_UNITS,
            "min_repeat_units_of_pathogenic_or_uncertain_significance_motifs":
                min_repeat_units_of_pathogenic_or_uncertain_significance_motifs,
            "min_pathogenic_share_for_pathogenic_motif_label": MIN_PATHOGENIC_SHARE_FOR_PATHOGENIC_MOTIF_LABEL,
            "min_pathogenic_share_for_mixed_motifs_label": MIN_PATHOGENIC_SHARE_FOR_MIXED_MOTIFS_LABEL,
        },
        "Summary": {
            "NumSamplesChecked": len(results),
            "NumCandidateDiagnoses": len(entries_by_section[CANDIDATE_DIAGNOSES]),
            "NumCandidateDiagnosesExcludingAAAGGDependent": sum(
                not entry["PathogenicLabelDependsOnAAAGG"] for entry in entries_by_section[CANDIDATE_DIAGNOSES]),
            "NumBiallelicExpansionsOfUncertainSignificance": len(
                entries_by_section[BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE]),
            "NumBiallelicExpansionsOfUncertainSignificanceWithPathogenicMotif": sum(
                entry["ContainsPathogenicMotif"]
                for entry in entries_by_section[BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE]),
            "NumCarriers": len(carriers),
            "NumCarriersOfPathogenicExpansion": len(carriers_of_a_pathogenic_expansion),
            "NumCarriersOfPathogenicExpansionExcludingAAAGGDependent": sum(
                not entry["PathogenicLabelDependsOnAAAGG"] for entry in carriers_of_a_pathogenic_expansion),
            "NumCarriersWithPathogenicMotif": sum(entry["ContainsPathogenicMotif"] for entry in carriers),
            "NumCarriersWithUncertainSignificanceMotif": sum(
                not entry["ContainsPathogenicMotif"] for entry in carriers),
            "NumSamplesWithoutReportableExpansion": sum(section is None for section, _ in results),
            "NumSamplesWithoutRFC1Call": len(entries_by_section[SAMPLES_WITHOUT_RFC1_CALL]),
        },
        **entries_by_section,
    }


def read_input_paths(parser, input_paths, input_paths_file):
    """Returns the input paths given on the command line followed by those listed in the --input-paths-file (one per
    line; blank lines and lines that start with # are skipped), after checking that there is at least one, that none
    is listed twice, that each ends like a VCF, and that the local ones exist."""
    input_paths = list(input_paths)
    if input_paths_file:
        if not os.path.isfile(input_paths_file):
            parser.error(f"--input-paths-file {input_paths_file} not found")
        with open(input_paths_file, "rt") as f:
            input_paths += [line.strip() for line in f if line.strip() and not line.startswith("#")]
    if not input_paths:
        parser.error("No inputs: pass TRGT VCF paths on the command line, or with --input-paths-file")
    if len(set(input_paths)) < len(input_paths):
        parser.error("An input path is listed more than once")
    for path in input_paths:
        if not path.endswith(VCF_SUFFIXES):
            parser.error(f"{path} must end with one of {', '.join(VCF_SUFFIXES)}")
        if not is_gcs_path(path) and not os.path.isfile(path):
            parser.error(f"{path} not found")
    return input_paths


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-o", "--output-path",
                        help="Output JSON (a local path). Default: RFC1_pathogenic_expansions.<N>_samples.json in "
                             "the current directory, N being the number of samples checked")
    parser.add_argument("-t", "--threads", type=int, default=1,
                        help="Number of input VCFs to read at the same time (default: %(default)s)")
    parser.add_argument("--input-paths-file",
                        help="A local file listing more input paths, one per line, for cohorts too large to list on "
                             "the command line")
    parser.add_argument("--min-repeat-units-of-pathogenic-or-uncertain-significance-motifs", type=int,
                        default=DEFAULT_MIN_REPEAT_UNITS_OF_PATHOGENIC_OR_UNCERTAIN_SIGNIFICANCE_MOTIFS,
                        help="An allele that isn't a pathogenic expansion gets its sample listed only if it has at "
                             "least this many repeat units of pathogenic and uncertain significance motifs together "
                             "(default: %(default)s)")
    parser.add_argument("input_paths", nargs="*",
                        help="TRGT VCF files (.vcf, .vcf.gz, .vcf.bgz), local or gs:// paths. A gs:// VCF must be "
                             "bgzipped and have a .tbi or .csi index next to it")
    args = parser.parse_args(argv)
    if args.threads < 1:
        parser.error("--threads must be at least 1")
    if args.min_repeat_units_of_pathogenic_or_uncertain_significance_motifs < 1:
        parser.error("--min-repeat-units-of-pathogenic-or-uncertain-significance-motifs must be at least 1")
    if args.output_path and is_gcs_path(args.output_path):
        parser.error("--output-path must be a local path; copy the output to Google Cloud Storage afterwards")
    if args.output_path and not os.path.isdir(os.path.dirname(os.path.abspath(args.output_path))):
        parser.error(f"The output folder {os.path.dirname(os.path.abspath(args.output_path))} doesn't exist")
    args.input_paths = read_input_paths(parser, args.input_paths, args.input_paths_file)
    if any(is_gcs_path(path) for path in args.input_paths):
        if not shutil.which("tabix"):
            parser.error("Reading gs:// VCFs needs the tabix command (part of htslib) to be installed")
        if not os.environ.get("GCS_OAUTH_TOKEN"):
            print("WARNING: GCS_OAUTH_TOKEN is not set, so only VCFs in a public bucket can be read. Set it with: "
                  "export GCS_OAUTH_TOKEN=$(gcloud auth print-access-token)")
    return args


def main(argv=None):
    args = parse_args(argv)
    min_repeat_units = args.min_repeat_units_of_pathogenic_or_uncertain_significance_motifs
    print(f"Checking the RFC1 locus in {len(args.input_paths):,d} TRGT VCF file(s)")
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.threads) as executor:
        results = [result for results_of_one_vcf in executor.map(
            lambda vcf_path: check_vcf(vcf_path, min_repeat_units), args.input_paths)
                   for result in results_of_one_vcf]
    sample_ids_of_more_than_one_sample = find_sample_ids_of_more_than_one_sample(results)
    if sample_ids_of_more_than_one_sample:
        print(f"WARNING: {len(sample_ids_of_more_than_one_sample):,d} SampleId(s) are in the header of more than one "
              f"input VCF, so tell their entries apart by InputPath: {', '.join(sample_ids_of_more_than_one_sample)}")
    output = build_output(results, min_repeat_units)
    output_path = args.output_path or f"RFC1_pathogenic_expansions.{len(results)}_samples.json"
    with open(output_path, "wt") as f:
        json.dump(output, f, indent=2)
        f.write("\n")
    for section in OUTPUT_SECTIONS:
        print(f"{section}: {len(output[section]):,d} sample(s)")
    print(f"Wrote {os.path.abspath(output_path)}")


if __name__ == "__main__":
    main()
