import contextlib
import gzip
import io
import json
import os
import shutil
import subprocess
import tempfile
import unittest
from unittest import mock

from str_analysis import check_TRGT_vcf_for_pathogenic_RFC1_expansions as rfc1
from str_analysis.utils import trgt_vcf_utils

VCF_HEADER_LINES = [
    "##fileformat=VCFv4.2",
    "##trgtVersion=5.0.0",
]
TRGT_FORMAT = "GT:AL:ALLR:SD:MC:MS:AP:AM"
# The base before the RFC1 repeat region, which starts every REF and ALT of a TRGT record
PADDING_BASE = "A"
REFERENCE_ALLELE = "AAAAG" * 11


def make_sample_column(genotype, allele_sequences_in_format_order, spanning_reads=None):
    """Returns a TRGT sample column whose per-allele values (AL, ALLR, SD) are in the order given."""
    lengths = [len(sequence) for sequence in allele_sequences_in_format_order]
    spanning_reads = spanning_reads or [10] * len(lengths)
    return ":".join([
        genotype,
        ",".join(str(length) for length in lengths),
        ",".join(f"{length}-{length}" for length in lengths),
        ",".join(str(count) for count in spanning_reads),
        ",".join("0" for _ in lengths),
        ",".join("." for _ in lengths),
        ",".join("0.9" for _ in lengths),
        ",".join("." for _ in lengths),
    ])


def make_record(alt_sequences, sample_columns, chromosome="chr4", position=39348424, end=39348479,
                trid="4-39348424-39348479-AAAAG"):
    """Returns a TRGT VCF record line at the hg38 RFC1 locus (by default) with the given ALT repeat sequences."""
    alt = ",".join(PADDING_BASE + sequence for sequence in alt_sequences) if alt_sequences else "."
    return "\t".join([chromosome, str(position), ".", PADDING_BASE + REFERENCE_ALLELE, alt, ".", ".",
                      f"TRID={trid};END={end};MOTIFS=AAAAG;STRUC=(AAAAG)n", TRGT_FORMAT] + sample_columns)


def make_vcf_lines(records, sample_ids=("SampleNameInHeader",)):
    return VCF_HEADER_LINES + ["\t".join(
        ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"] + list(sample_ids))] + records


def make_vcf_lines_from_trgt_before_1_0(records):
    """Returns VCF lines whose header says they come from TRGT 0.8, which wrote records without a padding base."""
    return [line.replace("##trgtVersion=5.0.0", "##trgtVersion=0.8.0-unknown") for line in make_vcf_lines(records)]


def make_heterozygous_record(short_allele, long_allele):
    return make_record([short_allele, long_allele], [make_sample_column("1/2", [short_allele, long_allele])])


class MotifTests(unittest.TestCase):

    def test_get_rotation_key(self):
        self.assertEqual(rfc1.get_rotation_key("GGGAA"), "AAGGG")
        self.assertEqual(rfc1.get_rotation_key("AAGGG"), "AAGGG")
        self.assertEqual(rfc1.get_rotation_key("AGGGC"), rfc1.get_rotation_key("CAGGG"))

    def test_normalize_motif_uses_strchive_spelling(self):
        self.assertEqual(rfc1.normalize_motif("GGAAG"), "AAGGG")
        # STRchive spells this pathogenic motif CAGGG, which isn't its alphabetically first rotation
        self.assertEqual(rfc1.normalize_motif("AGGGC"), "CAGGG")
        self.assertEqual(rfc1.normalize_motif("GAAAA"), "AAAAG")
        # a motif that STRchive doesn't list is named by its alphabetically first rotation
        self.assertEqual(rfc1.normalize_motif("TGGAA"), "AATGG")

    def test_classify_motif(self):
        self.assertEqual(rfc1.classify_motif("AAAAG"), rfc1.MOTIF_CLASS_REFERENCE)
        self.assertEqual(rfc1.classify_motif("GAAAA"), rfc1.MOTIF_CLASS_REFERENCE)
        for motif in ("AAGGG", "GGGAA", "ACAGG", "AAAGG", "CAGGG", "GGGCA"):
            self.assertEqual(rfc1.classify_motif(motif), rfc1.MOTIF_CLASS_PATHOGENIC, motif)
        self.assertEqual(rfc1.classify_motif("AAAGGG"), rfc1.MOTIF_CLASS_BENIGN_NON_REFERENCE)
        self.assertEqual(rfc1.classify_motif("AAGAG"), rfc1.MOTIF_CLASS_UNKNOWN_SIGNIFICANCE)
        self.assertEqual(rfc1.classify_motif("AAAAGG"), rfc1.MOTIF_CLASS_UNKNOWN_SIGNIFICANCE)
        self.assertEqual(rfc1.classify_motif("AATGG"), rfc1.MOTIF_CLASS_NOT_IN_STRCHIVE)


class SplitSequenceIntoMotifRunsTests(unittest.TestCase):

    def assert_runs_spell_out_the_sequence(self, sequence):
        motif_runs = rfc1.split_sequence_into_motif_runs(sequence)
        self.assertEqual("".join(unit * copies for unit, copies in motif_runs), sequence)
        return motif_runs

    def test_pure_repeat(self):
        self.assertEqual(self.assert_runs_spell_out_the_sequence("AAAAG" * 11), [("AAAAG", 11)])

    def test_empty_sequence(self):
        self.assertEqual(rfc1.split_sequence_into_motif_runs(""), [])

    def test_two_motifs(self):
        self.assertEqual(self.assert_runs_spell_out_the_sequence("AAAAG" * 3 + "AAGGG" * 500),
                         [("AAAAG", 3), ("AAGGG", 500)])

    def test_inserted_base_ends_a_run_and_the_next_run_starts_after_it(self):
        self.assertEqual(self.assert_runs_spell_out_the_sequence("AAGGG" * 10 + "T" + "AAGGG" * 20),
                         [("AAGGG", 10), ("T", 1), ("AAGGG", 20)])

    def test_deleted_base_shifts_the_next_run_to_another_rotation_of_the_motif(self):
        # AAGGG x 10, then AAGG (a G is missing), then AAGGG x 20. Read from left to right, the bases after the
        # first run are AAGGA AGGGA AGGGA ..., so the next run is spelled AGGGA.
        motif_runs = self.assert_runs_spell_out_the_sequence("AAGGG" * 10 + "AAGG" + "AAGGG" * 20)
        self.assertEqual(motif_runs[0], ("AAGGG", 10))
        repeat_units_per_motif = rfc1.count_repeat_units_per_motif(motif_runs)
        self.assertEqual(list(repeat_units_per_motif), ["AAGGG"])
        self.assertGreaterEqual(repeat_units_per_motif["AAGGG"]["RepeatUnits"], 29)

    def test_6_bp_motif(self):
        self.assertEqual(self.assert_runs_spell_out_the_sequence("AAAGGG" * 40), [("AAAGGG", 40)])
        self.assertEqual(self.assert_runs_spell_out_the_sequence("AAAAG" * 5 + "AAAGGG" * 40 + "AAAAG" * 2),
                         [("AAAAG", 5), ("AAAGGG", 40), ("AAAAG", 2)])

    def test_homopolymer_is_split_into_5_bp_units(self):
        # 84 copies of AAAAAA would cover 504 bp, more than the 500 bp of 100 copies of AAAAA, but STRchive lists
        # poly-A as the 5 bp motif AAAAA
        self.assertEqual(self.assert_runs_spell_out_the_sequence("A" * 504), [("AAAAA", 100), ("AAAA", 1)])
        self.assertEqual(rfc1.summarize_allele("A" * 504, 100)["Label"], rfc1.ALLELE_LABEL_UNCERTAIN)

    def test_single_units_are_left_outside_runs(self):
        # AAAGG and AAAAG alternating unit by unit: no unit is repeated back to back
        self.assertEqual(self.assert_runs_spell_out_the_sequence("AAAGGAAAAG" * 3), [("AAAGGAAAAG" * 3, 1)])

    def test_sequence_that_is_not_a_repeat(self):
        sequence = "TCACTGCCATAGATATCGGAGGTATG"
        self.assertEqual(self.assert_runs_spell_out_the_sequence(sequence), [(sequence, 1)])

    def test_unit_with_a_base_other_than_acgt_is_not_a_run(self):
        self.assertEqual(self.assert_runs_spell_out_the_sequence("AANGG" * 4), [("AANGG" * 4, 1)])

    def test_format_motif_runs(self):
        self.assertEqual(rfc1.format_motif_runs([("AAAAG", 11), ("A", 1), ("AAGGG", 512)]), "(AAAAG)11 A (AAGGG)512")
        self.assertEqual(rfc1.format_motif_runs([]), "")


class RepeatUnitCountTests(unittest.TestCase):

    def test_count_repeat_units_per_motif(self):
        repeat_units_per_motif = rfc1.count_repeat_units_per_motif(
            [("AAAAG", 3), ("AAGGG", 10), ("T", 1), ("GGGAA", 20), ("AAAGGG", 4)])
        self.assertEqual(list(repeat_units_per_motif), ["AAGGG", "AAAGGG", "AAAAG"])
        self.assertEqual(repeat_units_per_motif["AAGGG"], {
            "Class": rfc1.MOTIF_CLASS_PATHOGENIC, "RepeatUnits": 30, "LongestRunInRepeatUnits": 20})
        self.assertEqual(repeat_units_per_motif["AAAGGG"]["Class"], rfc1.MOTIF_CLASS_BENIGN_NON_REFERENCE)

    def test_sum_repeat_units_by_motif_class(self):
        sums = rfc1.sum_repeat_units_by_motif_class(rfc1.count_repeat_units_per_motif(
            [("AAAAG", 3), ("AAGGG", 10), ("AAAGG", 7), ("AAGAG", 5), ("AATGG", 2), ("AAAGGG", 4)]))
        self.assertEqual(sums, {"pathogenic": 17, "pathogenic_excluding_AAAGG": 10, "uncertain": 7,
                                "benign_non_reference": 4, "reference": 3})

    def test_summarize_allele_counts_the_repeat_units_in_runs(self):
        # 405 AAGGG units with an extra base after every 100 units: the extra bases are outside runs and every unit
        # is in a run
        sequence = ("AAGGG" * 100 + "T") * 4 + "AAGGG" * 5
        allele_summary = rfc1.summarize_allele(sequence, 100)
        self.assertEqual(allele_summary["SizeInBasePairs"], 2029)
        self.assertEqual(allele_summary["SizeInRepeatUnits"], 405.8)
        self.assertEqual(allele_summary["RepeatUnitsPerMotif"]["AAGGG"], {
            "Class": rfc1.MOTIF_CLASS_PATHOGENIC, "RepeatUnits": 405, "LongestRunInRepeatUnits": 100})
        self.assertEqual(allele_summary["BasesOutsideMotifRuns"], 4)
        self.assertEqual(allele_summary["RepeatUnitsByMotifClass"], {
            "pathogenic": 405, "pathogenic_excluding_AAAGG": 405, "uncertain": 0, "benign_non_reference": 0,
            "reference": 0})
        self.assertEqual(allele_summary["MotifRuns"], "(AAGGG)100 T (AAGGG)100 T (AAGGG)100 T (AAGGG)100 T (AAGGG)5")
        self.assertEqual(allele_summary["Label"], rfc1.ALLELE_LABEL_PATHOGENIC_EXPANSION)

    def test_summarize_allele_does_not_make_up_for_repeat_units_lost_to_sequencing_errors(self):
        # an allele of 402 repeat units in which every 100th unit has a wrong base (AATGG): those 4 units aren't
        # counted, so the allele has 398 repeat units of the pathogenic motif, which is below the pathogenic size
        sequence = ("AAGGG" * 99 + "AATGG") * 4 + "AAGGG" * 2
        allele_summary = rfc1.summarize_allele(sequence, 100)
        self.assertEqual(allele_summary["SizeInRepeatUnits"], 402)
        self.assertEqual(allele_summary["RepeatUnitsByMotifClass"]["pathogenic"], 398)
        self.assertEqual(allele_summary["BasesOutsideMotifRuns"], 20)
        self.assertEqual(allele_summary["Label"], rfc1.ALLELE_LABEL_PATHOGENIC_MOTIF_BELOW_PATHOGENIC_SIZE)

    def test_summarize_allele_does_not_count_a_non_repeat_stretch_as_repeat_units(self):
        sequence = "AAGGG" * 390 + "TCACTGCCATAGATATCGGAGGTATGTGGTTAGCAGATAGTATTTATGGGAAATGTCTCC" * 2
        allele_summary = rfc1.summarize_allele(sequence, 100)
        self.assertGreater(allele_summary["SizeInRepeatUnits"], 400)
        self.assertEqual(allele_summary["RepeatUnitsByMotifClass"]["pathogenic"], 390)
        self.assertEqual(allele_summary["Label"], rfc1.ALLELE_LABEL_PATHOGENIC_MOTIF_BELOW_PATHOGENIC_SIZE)

    def test_summarize_allele_accepts_lower_case_sequence(self):
        self.assertEqual(rfc1.summarize_allele("aaggg" * 400, 100)["Label"], rfc1.ALLELE_LABEL_PATHOGENIC_EXPANSION)


class LabelAlleleTests(unittest.TestCase):

    def label(self, pathogenic_excluding_aaagg=0, aaagg=0, uncertain=0, min_units=100):
        return rfc1.label_allele({
            "pathogenic": pathogenic_excluding_aaagg + aaagg, "pathogenic_excluding_AAAGG": pathogenic_excluding_aaagg,
            "uncertain": uncertain, "benign_non_reference": 0, "reference": 0}, min_units)

    def test_pathogenic_size_is_400_units(self):
        self.assertEqual(self.label(pathogenic_excluding_aaagg=400), rfc1.ALLELE_LABEL_PATHOGENIC_EXPANSION)
        self.assertEqual(self.label(pathogenic_excluding_aaagg=399.9),
                         rfc1.ALLELE_LABEL_PATHOGENIC_MOTIF_BELOW_PATHOGENIC_SIZE)

    def test_pathogenic_size_is_600_units_when_aaagg_is_counted(self):
        self.assertEqual(self.label(aaagg=600), rfc1.ALLELE_LABEL_PATHOGENIC_EXPANSION)
        self.assertEqual(self.label(aaagg=599), rfc1.ALLELE_LABEL_PATHOGENIC_MOTIF_BELOW_PATHOGENIC_SIZE)
        self.assertEqual(self.label(pathogenic_excluding_aaagg=300, aaagg=300), rfc1.ALLELE_LABEL_PATHOGENIC_EXPANSION)
        self.assertEqual(self.label(pathogenic_excluding_aaagg=300, aaagg=299),
                         rfc1.ALLELE_LABEL_PATHOGENIC_MOTIF_BELOW_PATHOGENIC_SIZE)

    def test_fewer_units_than_the_minimum_is_no_outlier_expansion(self):
        self.assertEqual(self.label(pathogenic_excluding_aaagg=99), rfc1.ALLELE_LABEL_NO_OUTLIER_EXPANSION)
        self.assertEqual(self.label(pathogenic_excluding_aaagg=50, uncertain=49),
                         rfc1.ALLELE_LABEL_NO_OUTLIER_EXPANSION)
        self.assertEqual(self.label(), rfc1.ALLELE_LABEL_NO_OUTLIER_EXPANSION)
        self.assertEqual(self.label(pathogenic_excluding_aaagg=99, min_units=30),
                         rfc1.ALLELE_LABEL_PATHOGENIC_MOTIF_BELOW_PATHOGENIC_SIZE)

    def test_pathogenic_and_uncertain_units_are_added_up_for_the_minimum(self):
        self.assertEqual(self.label(pathogenic_excluding_aaagg=50, uncertain=50),
                         rfc1.ALLELE_LABEL_MIXED_PATHOGENIC_AND_UNCERTAIN)

    def test_share_of_pathogenic_units_decides_the_label_below_pathogenic_size(self):
        self.assertEqual(self.label(pathogenic_excluding_aaagg=80, uncertain=20),
                         rfc1.ALLELE_LABEL_PATHOGENIC_MOTIF_BELOW_PATHOGENIC_SIZE)
        self.assertEqual(self.label(pathogenic_excluding_aaagg=79, uncertain=21),
                         rfc1.ALLELE_LABEL_MIXED_PATHOGENIC_AND_UNCERTAIN)
        self.assertEqual(self.label(pathogenic_excluding_aaagg=15, uncertain=85),
                         rfc1.ALLELE_LABEL_MIXED_PATHOGENIC_AND_UNCERTAIN)
        self.assertEqual(self.label(pathogenic_excluding_aaagg=14, uncertain=86), rfc1.ALLELE_LABEL_UNCERTAIN)
        self.assertEqual(self.label(uncertain=450), rfc1.ALLELE_LABEL_UNCERTAIN)

    def test_pathogenic_expansion_with_many_uncertain_units_is_still_a_pathogenic_expansion(self):
        self.assertEqual(self.label(pathogenic_excluding_aaagg=400, uncertain=600),
                         rfc1.ALLELE_LABEL_PATHOGENIC_EXPANSION)

    def test_check_whether_allele_label_depends_on_aaagg(self):
        def depends_on_aaagg(allele_label, pathogenic_excluding_aaagg=0, aaagg=0, uncertain=0):
            return rfc1.check_whether_allele_label_depends_on_aaagg(allele_label, {
                "pathogenic": pathogenic_excluding_aaagg + aaagg,
                "pathogenic_excluding_AAAGG": pathogenic_excluding_aaagg, "uncertain": uncertain}, 100)

        self.assertTrue(depends_on_aaagg(rfc1.ALLELE_LABEL_PATHOGENIC_EXPANSION, aaagg=700))
        self.assertTrue(depends_on_aaagg(rfc1.ALLELE_LABEL_PATHOGENIC_EXPANSION, pathogenic_excluding_aaagg=399,
                                         aaagg=300))
        self.assertFalse(depends_on_aaagg(rfc1.ALLELE_LABEL_PATHOGENIC_EXPANSION, pathogenic_excluding_aaagg=400,
                                          aaagg=300))
        self.assertTrue(depends_on_aaagg(rfc1.ALLELE_LABEL_PATHOGENIC_MOTIF_BELOW_PATHOGENIC_SIZE, aaagg=200))
        self.assertFalse(depends_on_aaagg(rfc1.ALLELE_LABEL_PATHOGENIC_MOTIF_BELOW_PATHOGENIC_SIZE,
                                          pathogenic_excluding_aaagg=200, aaagg=10))
        self.assertTrue(depends_on_aaagg(rfc1.ALLELE_LABEL_MIXED_PATHOGENIC_AND_UNCERTAIN, aaagg=50, uncertain=100))
        self.assertFalse(depends_on_aaagg(rfc1.ALLELE_LABEL_UNCERTAIN, aaagg=10, uncertain=200))
        self.assertFalse(depends_on_aaagg(rfc1.ALLELE_LABEL_NO_OUTLIER_EXPANSION, aaagg=50))


class ParseCalledAllelesTests(unittest.TestCase):

    def test_unphased_heterozygous_call(self):
        short_allele, long_allele = "AAAAG" * 10, "AAGGG" * 500
        record = make_record([short_allele, long_allele], [
            make_sample_column("1/2", [short_allele, long_allele], spanning_reads=[12, 3])])
        genotype, alleles = rfc1.parse_called_alleles(record.split("\t"), 0)
        self.assertEqual(genotype, "1/2")
        self.assertEqual([allele["Sequence"] for allele in alleles], [short_allele, long_allele])
        self.assertEqual([allele["NumSpanningReads"] for allele in alleles], [12, 3])
        self.assertEqual(alleles[1]["SizeRangeInBasePairs"], "2500-2500")
        self.assertEqual(alleles[1]["PurityRelativeToCatalogMotifs"], 0.9)
        self.assertIsNone(alleles[1]["MeanMethylation"])

    def test_phased_call_whose_per_allele_values_are_not_in_gt_order(self):
        # GT 2|1 lists ALT2 first, while TRGT keeps AL, ALLR and SD in ascending order of allele number. Here ALT1
        # is the long allele, so that sorting the alleles by length afterwards can't hide a wrong pairing.
        long_allele, short_allele = "AAGGG" * 500, "AAAAG" * 10
        record = make_record([long_allele, short_allele], [
            make_sample_column("2|1", [long_allele, short_allele], spanning_reads=[3, 12])])
        genotype, alleles = rfc1.parse_called_alleles(record.split("\t"), 0)
        self.assertEqual(genotype, "2|1")
        self.assertEqual([allele["Sequence"] for allele in alleles], [long_allele, short_allele])
        self.assertEqual([allele["NumSpanningReads"] for allele in alleles], [3, 12])
        self.assertEqual([allele["SizeRangeInBasePairs"] for allele in alleles], ["2500-2500", "50-50"])

    def test_unphased_call_with_descending_allele_numbers(self):
        # trgt merge renumbers alleles, so an unphased GT can list the higher allele number first, and its per-allele
        # values are then in GT order. Here ALT1 is the long allele, and it comes from 1 spanning read.
        long_allele, short_allele = "AAGGG" * 500, "AAAAG" * 10
        record = make_record([long_allele, short_allele], [
            make_sample_column("2/1", [short_allele, long_allele], spanning_reads=[12, 1])])
        genotype, alleles = rfc1.parse_called_alleles(record.split("\t"), 0)
        self.assertEqual(genotype, "2/1")
        self.assertEqual([allele["Sequence"] for allele in alleles], [short_allele, long_allele])
        self.assertEqual([allele["NumSpanningReads"] for allele in alleles], [12, 1])
        self.assertEqual([allele["SizeRangeInBasePairs"] for allele in alleles], ["50-50", "2500-2500"])

    def test_phased_call_from_trgt_merge_whose_per_allele_values_are_in_descending_order(self):
        # trgt merge renumbered the alleles of a sample whose per-allele values were in the order long, short, without
        # reordering them, so they no longer follow ascending allele number. AL tells the order apart.
        long_allele, short_allele = "AAGGG" * 500, "AAAAG" * 10
        record = make_record([short_allele, long_allele], [
            make_sample_column("1|2", [long_allele, short_allele], spanning_reads=[3, 12])])
        _, alleles = rfc1.parse_called_alleles(record.split("\t"), 0)
        self.assertEqual([allele["Sequence"] for allele in alleles], [long_allele, short_allele])
        self.assertEqual([allele["NumSpanningReads"] for allele in alleles], [3, 12])
        self.assertEqual([allele["SizeRangeInBasePairs"] for allele in alleles], ["2500-2500", "50-50"])

    def test_record_without_a_padding_base(self):
        long_allele = "AAGGG" * 500
        record_fields = make_record([long_allele], [make_sample_column("0/1", [REFERENCE_ALLELE, long_allele])],
                                    position=39348425).split("\t")
        record_fields[3:5] = [REFERENCE_ALLELE, long_allele]
        _, alleles = rfc1.parse_called_alleles(record_fields, 0, alleles_start_with_padding_base=False)
        self.assertEqual([allele["Sequence"] for allele in alleles], [REFERENCE_ALLELE, long_allele])

    def test_mean_methylation_on_a_0_to_255_scale(self):
        long_allele = "AAGGG" * 500
        record_fields = make_record([long_allele], [make_sample_column("0/1", [REFERENCE_ALLELE, long_allele])]
                                    ).split("\t")
        record_fields[9] = record_fields[9].rsplit(":", 1)[0] + ":51,255"
        _, alleles = rfc1.parse_called_alleles(record_fields, 0, am_is_on_0_to_255_scale=True)
        self.assertEqual([allele["MeanMethylation"] for allele in alleles], [0.2, 1.0])

    def test_size_range_from_the_alci_field_of_trgt_0_3(self):
        long_allele = "AAGGG" * 500
        record_fields = make_record([long_allele], [make_sample_column("0/1", [REFERENCE_ALLELE, long_allele])],
                                    position=39348425).split("\t")
        record_fields[3:5] = [REFERENCE_ALLELE, long_allele]
        record_fields[8] = record_fields[8].replace("ALLR", "ALCI")
        _, alleles = rfc1.parse_called_alleles(record_fields, 0, alleles_start_with_padding_base=False)
        self.assertEqual([allele["SizeRangeInBasePairs"] for allele in alleles], ["55-55", "2500-2500"])

    def test_phased_call_with_the_reference_allele(self):
        long_allele = "AAGGG" * 500
        record = make_record([long_allele], [
            make_sample_column("1|0", [REFERENCE_ALLELE, long_allele], spanning_reads=[12, 3])])
        _, alleles = rfc1.parse_called_alleles(record.split("\t"), 0)
        self.assertEqual([allele["Sequence"] for allele in alleles], [REFERENCE_ALLELE, long_allele])
        self.assertEqual([allele["NumSpanningReads"] for allele in alleles], [12, 3])

    def test_homozygous_reference_call(self):
        record = make_record([], [make_sample_column("0/0", [REFERENCE_ALLELE, REFERENCE_ALLELE])])
        genotype, alleles = rfc1.parse_called_alleles(record.split("\t"), 0)
        self.assertEqual(genotype, "0/0")
        self.assertEqual([allele["Sequence"] for allele in alleles], [REFERENCE_ALLELE, REFERENCE_ALLELE])

    def test_allele_with_no_repeat_units(self):
        record = make_record([""], [make_sample_column("0/1", [REFERENCE_ALLELE, ""])])
        _, alleles = rfc1.parse_called_alleles(record.split("\t"), 0)
        self.assertEqual([allele["Sequence"] for allele in alleles], [REFERENCE_ALLELE, ""])

    def test_sample_that_was_not_genotyped(self):
        record = make_record([], [".:.:.:.:.:.:.:."])
        self.assertEqual(rfc1.parse_called_alleles(record.split("\t"), 0), (".", None))
        record = make_record([], ["./.:.:.:.:.:.:.:."])
        self.assertEqual(rfc1.parse_called_alleles(record.split("\t"), 0), ("./.", None))

    def test_second_sample_of_a_multi_sample_record(self):
        short_allele, long_allele = "AAAAG" * 10, "AAGGG" * 500
        record = make_record([short_allele, long_allele], [
            make_sample_column("1/1", [short_allele, short_allele]),
            make_sample_column("1/2", [short_allele, long_allele])])
        _, alleles = rfc1.parse_called_alleles(record.split("\t"), 1)
        self.assertEqual([allele["Sequence"] for allele in alleles], [short_allele, long_allele])


class CallSampleTests(unittest.TestCase):

    def test_call_sample(self):
        pathogenic = rfc1.ALLELE_LABEL_PATHOGENIC_EXPANSION
        below_size = rfc1.ALLELE_LABEL_PATHOGENIC_MOTIF_BELOW_PATHOGENIC_SIZE
        uncertain = rfc1.ALLELE_LABEL_UNCERTAIN
        mixed = rfc1.ALLELE_LABEL_MIXED_PATHOGENIC_AND_UNCERTAIN
        none = rfc1.ALLELE_LABEL_NO_OUTLIER_EXPANSION
        for allele_labels, expected_section in (
                ([pathogenic, pathogenic], rfc1.CANDIDATE_DIAGNOSES),
                ([below_size, pathogenic], rfc1.BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE),
                ([uncertain, pathogenic], rfc1.BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE),
                ([below_size, below_size], rfc1.BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE),
                ([uncertain, mixed], rfc1.BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE),
                ([none, pathogenic], rfc1.CARRIERS),
                ([pathogenic, none], rfc1.CARRIERS),
                ([none, below_size], rfc1.CARRIERS),
                ([none, uncertain], rfc1.CARRIERS),
                ([none, mixed], rfc1.CARRIERS),
                ([none, none], None),
                ([pathogenic], rfc1.CARRIERS),
                ([none], None)):
            self.assertEqual(rfc1.call_sample(allele_labels)[0], expected_section, allele_labels)

    def test_check_sample_candidate_diagnosis(self):
        record = make_heterozygous_record("AAGGG" * 450, "AAAAG" * 3 + "AAGGG" * 800)
        section, call_fields = rfc1.check_sample(record.split("\t"), 0, 100)
        self.assertEqual(section, rfc1.CANDIDATE_DIAGNOSES)
        self.assertEqual(call_fields["CallCategory"], rfc1.CANDIDATE_DIAGNOSES)
        self.assertEqual(call_fields["MotifGenotypeCall"], "PATHOGENIC EXPANSION / PATHOGENIC EXPANSION")
        self.assertTrue(call_fields["ContainsPathogenicMotif"])
        self.assertFalse(call_fields["PathogenicLabelDependsOnAAAGG"])
        self.assertEqual(call_fields["Warnings"], [])
        self.assertEqual([allele["SizeInRepeatUnits"] for allele in call_fields["Alleles"]], [450, 803])
        self.assertEqual(call_fields["Alleles"][1]["MotifRuns"], "(AAAAG)3 (AAGGG)800")
        self.assertNotIn("Sequence", call_fields["Alleles"][0])

    def test_check_sample_lists_the_shorter_allele_first(self):
        # ALT1 is the long allele, so the per-allele values come long allele first
        short_allele, long_allele = "AAAAG" * 10, "AAGGG" * 500
        record = make_record([long_allele, short_allele], [
            make_sample_column("1/2", [long_allele, short_allele], spanning_reads=[3, 12])])
        _, alleles = rfc1.parse_called_alleles(record.split("\t"), 0)
        self.assertEqual([len(allele["Sequence"]) for allele in alleles], [2500, 50])
        section, call_fields = rfc1.check_sample(record.split("\t"), 0, 100)
        self.assertEqual(section, rfc1.CARRIERS)
        self.assertEqual(call_fields["MotifGenotypeCall"], "NO OUTLIER EXPANSION / PATHOGENIC EXPANSION")
        self.assertEqual([allele["NumSpanningReads"] for allele in call_fields["Alleles"]], [12, 3])
        self.assertEqual([allele["SizeInBasePairs"] for allele in call_fields["Alleles"]], [50, 2500])

    def test_check_sample_aaagg_expansions(self):
        record = make_heterozygous_record("AAAGG" * 650, "AAAGG" * 700)
        section, call_fields = rfc1.check_sample(record.split("\t"), 0, 100)
        self.assertEqual(section, rfc1.CANDIDATE_DIAGNOSES)
        self.assertTrue(call_fields["PathogenicLabelDependsOnAAAGG"])

        record = make_heterozygous_record("AAAAG" * 10, "AAAGG" * 450)
        section, call_fields = rfc1.check_sample(record.split("\t"), 0, 100)
        self.assertEqual(section, rfc1.CARRIERS)
        self.assertEqual(call_fields["MotifGenotypeCall"],
                         "NO OUTLIER EXPANSION / PATHOGENIC MOTIF BELOW PATHOGENIC SIZE")

    def test_check_sample_does_not_list_reference_and_benign_expansions(self):
        # 120 units of the reference motif (600 bp) and 110 units of the benign 6 bp motif AAAGGG (660 bp)
        record = make_heterozygous_record("AAAAG" * 120, "AAAGGG" * 110)
        section, call_fields = rfc1.check_sample(record.split("\t"), 0, 100)
        self.assertIsNone(section)
        self.assertEqual(call_fields["MotifGenotypeCall"], "NO OUTLIER EXPANSION / NO OUTLIER EXPANSION")
        self.assertFalse(call_fields["ContainsPathogenicMotif"])
        self.assertEqual(call_fields["Alleles"][0]["RepeatUnitsByMotifClass"]["reference"], 120)
        self.assertEqual(call_fields["Alleles"][1]["RepeatUnitsByMotifClass"]["benign_non_reference"], 110)

    def test_check_sample_uncertain_significance_carrier(self):
        record = make_heterozygous_record("AAAAG" * 10, "AAAAG" * 13 + "ACAAG" * 400)
        section, call_fields = rfc1.check_sample(record.split("\t"), 0, 100)
        self.assertEqual(section, rfc1.CARRIERS)
        self.assertEqual(call_fields["MotifGenotypeCall"], "NO OUTLIER EXPANSION / MOTIF OF UNCERTAIN SIGNIFICANCE")
        self.assertFalse(call_fields["ContainsPathogenicMotif"])

    def test_check_sample_minimum_repeat_units(self):
        record = make_heterozygous_record("AAAAG" * 10, "AAGAG" * 60)
        self.assertIsNone(rfc1.check_sample(record.split("\t"), 0, 100)[0])
        self.assertEqual(rfc1.check_sample(record.split("\t"), 0, 30)[0], rfc1.CARRIERS)

    def test_check_sample_that_was_not_genotyped(self):
        record = make_record([], [".:.:.:.:.:.:.:."])
        section, call_fields = rfc1.check_sample(record.split("\t"), 0, 100)
        self.assertEqual(section, rfc1.SAMPLES_WITHOUT_RFC1_CALL)
        self.assertEqual(call_fields["Genotype"], ".")

    def test_warning_for_a_homozygous_call(self):
        long_allele = "AAGGG" * 500
        record = make_record([long_allele], [make_sample_column("1/1", [long_allele, long_allele],
                                                                 spanning_reads=[1, 0])])
        section, call_fields = rfc1.check_sample(record.split("\t"), 0, 100)
        self.assertEqual(section, rfc1.CANDIDATE_DIAGNOSES)
        self.assertEqual(len(call_fields["Warnings"]), 3)
        self.assertIn("same sequence for both alleles (spanning reads per allele: 1, 0)", call_fields["Warnings"][0])
        self.assertIn("allele 1 comes from 1 spanning read", call_fields["Warnings"][1])
        self.assertIn("allele 2 comes from 0 spanning read", call_fields["Warnings"][2])

    def test_no_warning_for_a_homozygous_call_without_an_outlier_expansion(self):
        record = make_record([], [make_sample_column("0/0", [REFERENCE_ALLELE, REFERENCE_ALLELE],
                                                     spanning_reads=[1, 0])])
        section, call_fields = rfc1.check_sample(record.split("\t"), 0, 100)
        self.assertIsNone(section)
        self.assertEqual(call_fields["Warnings"], [])

    def test_warning_only_for_the_listed_allele_with_one_spanning_read(self):
        short_allele, long_allele = "AAAAG" * 10, "AAGGG" * 500
        record = make_record([short_allele, long_allele], [
            make_sample_column("1/2", [short_allele, long_allele], spanning_reads=[1, 1])])
        _, call_fields = rfc1.check_sample(record.split("\t"), 0, 100)
        self.assertEqual(len(call_fields["Warnings"]), 1)
        self.assertIn("allele 2 comes from 1 spanning read", call_fields["Warnings"][0])


class FindStandardRfc1RecordsTests(unittest.TestCase):

    def test_standard_regions_of_each_genome_with_and_without_chr(self):
        for chromosome, position, end, genome in (
                ("chr4", 39348424, 39348479, "hg38"), ("4", 39348424, 39348479, "hg38"),
                ("chr4", 39350044, 39350099, "hg19"), ("4", 39350044, 39350099, "hg19"),
                ("chr4", 39318077, 39318132, "CHM13 v2.0"), ("4", 39318077, 39318132, "CHM13 v2.0")):
            record = make_record([], [make_sample_column("0/0", [REFERENCE_ALLELE, REFERENCE_ALLELE])],
                                 chromosome=chromosome, position=position, end=end)
            sample_ids, rfc1_records = rfc1.find_sample_ids_and_standard_rfc1_records(make_vcf_lines([record]))
            self.assertEqual(sample_ids, ["SampleNameInHeader"])
            self.assertEqual(rfc1_records, [
                (record.split("\t"), f"{chromosome}:{position}-{end}", genome, True, False)])

    def test_record_from_trgt_before_1_0_has_no_padding_base(self):
        # TRGT 0.x put POS on the first base of the repeat region, 1 base after the 0-based start
        record = make_record([], [make_sample_column("0/0", [REFERENCE_ALLELE, REFERENCE_ALLELE])],
                             position=39348425)
        _, rfc1_records = rfc1.find_sample_ids_and_standard_rfc1_records(make_vcf_lines_from_trgt_before_1_0([record]))
        self.assertEqual(rfc1_records, [(record.split("\t"), "chr4:39348424-39348479", "hg38", False, False)])
        # from TRGT 1.0 on, the same record would have a region that starts 1 base later, which isn't standard
        _, rfc1_records = rfc1.find_sample_ids_and_standard_rfc1_records(make_vcf_lines([record]))
        self.assertEqual(rfc1_records, [])

    def test_record_from_trgt_0_3_or_0_4_without_a_trgt_version_line(self):
        record = make_record([], [make_sample_column("0/0", [REFERENCE_ALLELE, REFERENCE_ALLELE])],
                             position=39348425)
        header_lines_without_version = [
            line for line in make_vcf_lines([]) if not line.startswith("##trgtVersion")]
        for format_line_of_trgt_0_3_or_0_4, am_is_on_0_to_255_scale in (
                ('##FORMAT=<ID=ALCI,Number=.,Type=String,Description="Confidence intervals of each allele">', False),
                ('##FORMAT=<ID=AM,Number=.,Type=Integer,Description="Mean methylation level per allele">', True)):
            with self.subTest(format_line=format_line_of_trgt_0_3_or_0_4):
                _, rfc1_records = rfc1.find_sample_ids_and_standard_rfc1_records(
                    header_lines_without_version[:1] + [format_line_of_trgt_0_3_or_0_4]
                    + header_lines_without_version[1:] + [record])
                self.assertEqual(rfc1_records, [
                    (record.split("\t"), "chr4:39348424-39348479", "hg38", False, am_is_on_0_to_255_scale)])
        # without a version line or such a FORMAT field, the record is taken to have a padding base
        _, rfc1_records = rfc1.find_sample_ids_and_standard_rfc1_records(header_lines_without_version + [record])
        self.assertEqual(rfc1_records, [])

    def test_records_with_other_boundaries_or_chromosomes_are_ignored(self):
        sample_column = make_sample_column("0/0", [REFERENCE_ALLELE, REFERENCE_ALLELE])
        records = [
            make_record([], [sample_column], end=39348482, trid="4-39348424-39348482-AAAGG"),
            make_record([], [sample_column], position=39348428, trid="4-39348428-39348479-AAAGG"),
            make_record([], [sample_column], chromosome="chr5"),
            make_record([], [sample_column], chromosome="chr14"),
            # the hg38 start with the hg19 end
            make_record([], [sample_column], end=39350099),
        ]
        sample_ids, rfc1_records = rfc1.find_sample_ids_and_standard_rfc1_records(make_vcf_lines(records))
        self.assertEqual(sample_ids, ["SampleNameInHeader"])
        self.assertEqual(rfc1_records, [])

    def test_record_is_found_whatever_its_trid(self):
        record = make_record([], [make_sample_column("0/0", [REFERENCE_ALLELE, REFERENCE_ALLELE])], trid="RFC1")
        _, rfc1_records = rfc1.find_sample_ids_and_standard_rfc1_records(make_vcf_lines([record]))
        self.assertEqual(len(rfc1_records), 1)

    def test_lines_without_a_header(self):
        self.assertEqual(rfc1.find_sample_ids_and_standard_rfc1_records(VCF_HEADER_LINES), (None, []))


class CheckVcfTests(unittest.TestCase):

    def setUp(self):
        self.temporary_directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary_directory.cleanup)

    def write_vcf(self, file_name, records, sample_ids=("SampleNameInHeader",)):
        vcf_path = os.path.join(self.temporary_directory.name, file_name)
        with (gzip.open if file_name.endswith(".gz") else open)(vcf_path, "wt") as f:
            f.write("\n".join(make_vcf_lines(records, sample_ids)) + "\n")
        return vcf_path

    def test_sample_id_is_the_name_in_the_vcf_header(self):
        record = make_heterozygous_record("AAAAG" * 10, "AAGGG" * 500)
        for file_name in ("SampleA.combined.sorted.vcf", "SampleA.vcf.gz"):
            vcf_path = self.write_vcf(file_name, [record])
            results = rfc1.check_vcf(vcf_path, 100)
            self.assertEqual(len(results), 1)
            section, entry = results[0]
            self.assertEqual(section, rfc1.CARRIERS)
            self.assertEqual(entry["SampleId"], "SampleNameInHeader")
            self.assertEqual(entry["InputPath"], vcf_path)
            self.assertEqual(entry["TRID"], "4-39348424-39348479-AAAAG")
            self.assertEqual(entry["ReferenceRegion"], "chr4:39348424-39348479")
            self.assertEqual(entry["Genome"], "hg38")
            self.assertEqual(list(entry)[:2], ["SampleId", "InputPath"])

    def test_vcf_from_trgt_before_1_0(self):
        # TRGT 0.x wrote no padding base: POS is the first base of the repeat region, where REF and ALT start
        short_allele, long_allele = "AAAAG" * 10, "AAGGG" * 500
        record_fields = make_heterozygous_record(short_allele, long_allele).split("\t")
        record_fields[1] = "39348425"
        record_fields[3:5] = [REFERENCE_ALLELE, f"{short_allele},{long_allele}"]
        vcf_path = os.path.join(self.temporary_directory.name, "SampleA.vcf")
        with open(vcf_path, "wt") as f:
            f.write("\n".join(make_vcf_lines_from_trgt_before_1_0(["\t".join(record_fields)])) + "\n")
        vcf_paths = [vcf_path]
        if shutil.which("bgzip") and shutil.which("tabix"):
            subprocess.run(["bgzip", "-k", vcf_path], check=True)
            subprocess.run(["tabix", "-p", "vcf", vcf_path + ".gz"], check=True)
            vcf_paths.append(vcf_path + ".gz")
        for path in vcf_paths:
            with self.subTest(path=path):
                section, entry = rfc1.check_vcf(path, 100)[0]
                self.assertEqual(section, rfc1.CARRIERS)
                self.assertEqual(entry["ReferenceRegion"], "chr4:39348424-39348479")
                self.assertEqual([allele["SizeInBasePairs"] for allele in entry["Alleles"]], [50, 2500])

    def test_multi_sample_vcf_uses_the_names_in_its_header(self):
        short_allele, long_allele = "AAAAG" * 10, "AAGGG" * 500
        record = make_record([short_allele, long_allele], [
            make_sample_column("1/1", [short_allele, short_allele]),
            make_sample_column("1/2", [short_allele, long_allele]),
            make_sample_column("2/2", [long_allele, long_allele]),
            ".:.:.:.:.:.:.:."])
        vcf_path = self.write_vcf("cohort.vcf", [record], sample_ids=("S1", "S2", "S3", "S4"))
        results = rfc1.check_vcf(vcf_path, 100)
        self.assertEqual([entry["SampleId"] for _, entry in results], ["S1", "S2", "S3", "S4"])
        self.assertEqual([section for section, _ in results],
                         [None, rfc1.CARRIERS, rfc1.CANDIDATE_DIAGNOSES, rfc1.SAMPLES_WITHOUT_RFC1_CALL])

    def test_vcf_without_a_record_at_the_standard_region(self):
        other_record = make_record([], [make_sample_column("0/0", [REFERENCE_ALLELE, REFERENCE_ALLELE])],
                                   end=39348482, trid="4-39348424-39348482-AAAGG")
        results = rfc1.check_vcf(self.write_vcf("SampleA.vcf", [other_record]), 100)
        self.assertEqual(len(results), 1)
        self.assertEqual(results[0][0], rfc1.SAMPLES_WITHOUT_RFC1_CALL)
        self.assertIn("No record at a standard RFC1 region", results[0][1]["Reason"])

    def test_vcf_with_two_records_at_the_standard_region_uses_the_first(self):
        records = [make_heterozygous_record("AAAAG" * 10, "AAGGG" * 500),
                   make_heterozygous_record("AAAAG" * 10, "AAAAG" * 12)]
        section, entry = rfc1.check_vcf(self.write_vcf("SampleA.vcf", records), 100)[0]
        self.assertEqual(section, rfc1.CARRIERS)
        self.assertIn("2 records at the standard RFC1 region", entry["Warnings"][-1])

    def test_file_without_a_chrom_line(self):
        vcf_path = os.path.join(self.temporary_directory.name, "SampleA.vcf")
        with open(vcf_path, "wt") as f:
            f.write("\n".join(VCF_HEADER_LINES) + "\n")
        results = rfc1.check_vcf(vcf_path, 100)
        self.assertEqual(results[0][0], rfc1.SAMPLES_WITHOUT_RFC1_CALL)
        self.assertIsNone(results[0][1]["SampleId"])
        self.assertEqual(results[0][1]["InputPath"], vcf_path)
        self.assertIn("no #CHROM header line", results[0][1]["Reason"])

    def test_file_that_cannot_be_read(self):
        vcf_path = os.path.join(self.temporary_directory.name, "SampleA.vcf.gz")
        with open(vcf_path, "wt") as f:
            f.write("this is not gzipped")
        with contextlib.redirect_stdout(io.StringIO()), mock.patch.object(rfc1.time, "sleep") as sleep:
            results = rfc1.check_vcf(vcf_path, 100)
        self.assertEqual([call.args[0] for call in sleep.call_args_list], [10, 20, 40])
        self.assertEqual(results[0][0], rfc1.SAMPLES_WITHOUT_RFC1_CALL)
        self.assertIsNone(results[0][1]["SampleId"])
        self.assertEqual(results[0][1]["InputPath"], vcf_path)
        self.assertIn("The file couldn't be read", results[0][1]["Reason"])

    @unittest.skipUnless(shutil.which("bgzip") and shutil.which("tabix"), "needs the bgzip and tabix commands")
    def test_bgzipped_vcf_with_an_index_is_read_with_tabix(self):
        sample_column = make_sample_column("0/0", [REFERENCE_ALLELE, REFERENCE_ALLELE])
        records = [
            make_record([], [sample_column], chromosome="chr3", position=100, end=155, trid="3-100-155-AAAAG"),
            make_record([], [sample_column], position=39348424, end=39348482, trid="4-39348424-39348482-AAAGG"),
            make_heterozygous_record("AAAAG" * 10, "AAGGG" * 500),
            make_record([], [sample_column], position=39348428, end=39348482, trid="4-39348428-39348482-AAAGG"),
        ]
        plain_vcf_path = self.write_vcf("SampleA.vcf", records)
        subprocess.run(["bgzip", plain_vcf_path], check=True)
        subprocess.run(["tabix", "-p", "vcf", plain_vcf_path + ".gz"], check=True)
        self.assertTrue(trgt_vcf_utils.check_whether_local_vcf_can_be_read_with_tabix(plain_vcf_path + ".gz"))
        results = rfc1.check_vcf(plain_vcf_path + ".gz", 100)
        self.assertEqual(len(results), 1)
        self.assertEqual(results[0][0], rfc1.CARRIERS)
        self.assertEqual(results[0][1]["SampleId"], "SampleNameInHeader")
        self.assertEqual(results[0][1]["TRID"], "4-39348424-39348479-AAAAG")


class CheckGcsVcfTests(unittest.TestCase):
    """Tests of checking a gs:// VCF, with the download of its index or the reading of the VCF replaced by stand-ins.
    The reading itself is tested in str_analysis/utils/trgt_vcf_utils_tests.py."""

    GCS_VCF_PATH = "gs://bucket/folder/SampleA.combined.sorted.vcf.gz"

    def test_check_vcf_reads_the_first_base_of_each_standard_rfc1_region(self):
        with mock.patch.object(rfc1, "read_vcf_header_and_records_in_intervals", return_value=[]) as read_vcf:
            rfc1.check_vcf(self.GCS_VCF_PATH, 100)
        vcf_path, intervals = read_vcf.call_args.args
        self.assertEqual(vcf_path, self.GCS_VCF_PATH)
        self.assertEqual(sorted(intervals), sorted([
            ("4", 39348425, 39348425), ("4", 39350045, 39350045), ("4", 39318078, 39318078)]))

    def test_check_vcf_reads_a_gcs_vcf_again_after_a_timeout(self):
        vcf_lines = make_vcf_lines([make_heterozygous_record("AAAAG" * 10, "AAGGG" * 500)])
        with mock.patch.object(rfc1, "read_vcf_header_and_records_in_intervals",
                               side_effect=[TimeoutError("Read timed out"), vcf_lines]) as read_vcf, \
                mock.patch.object(rfc1.time, "sleep") as sleep, contextlib.redirect_stdout(io.StringIO()):
            results = rfc1.check_vcf(self.GCS_VCF_PATH, 100)
        self.assertEqual(read_vcf.call_count, 2)
        sleep.assert_called_once_with(10)
        self.assertEqual([section for section, _ in results], [rfc1.CARRIERS])

    def test_check_vcf_lists_a_gcs_vcf_that_cannot_be_read(self):
        with mock.patch.object(trgt_vcf_utils, "download_index_of_gcs_vcf", side_effect=PermissionError("HTTP 403")), \
                mock.patch.object(rfc1.time, "sleep"), contextlib.redirect_stdout(io.StringIO()):
            results = rfc1.check_vcf(self.GCS_VCF_PATH, 100)
        self.assertEqual(len(results), 1)
        self.assertEqual(results[0][0], rfc1.SAMPLES_WITHOUT_RFC1_CALL)
        self.assertIsNone(results[0][1]["SampleId"])
        self.assertEqual(results[0][1]["InputPath"], self.GCS_VCF_PATH)
        self.assertIn("PermissionError: HTTP 403", results[0][1]["Reason"])


class OutputTests(unittest.TestCase):

    def make_entry(self, sample_id, section, contains_pathogenic_motif=True, depends_on_aaagg=False,
                   allele_labels=(rfc1.ALLELE_LABEL_NO_OUTLIER_EXPANSION, rfc1.ALLELE_LABEL_PATHOGENIC_EXPANSION)):
        return section, {
            "SampleId": sample_id, "InputPath": f"{sample_id}.vcf.gz", "CallCategory": section,
            "ContainsPathogenicMotif": contains_pathogenic_motif, "PathogenicLabelDependsOnAAAGG": depends_on_aaagg,
            "Alleles": [{"Label": label} for label in allele_labels]}

    def test_find_sample_ids_of_more_than_one_sample(self):
        unreadable_vcf_result = (rfc1.SAMPLES_WITHOUT_RFC1_CALL, {"SampleId": None, "InputPath": "x.vcf.gz"})
        results = [self.make_entry("S1", rfc1.CARRIERS), self.make_entry("S2", None), unreadable_vcf_result,
                   unreadable_vcf_result]
        self.assertEqual(rfc1.find_sample_ids_of_more_than_one_sample(results), [])
        results += [self.make_entry("UnnamedSample", None), self.make_entry("S1", None),
                    self.make_entry("UnnamedSample", rfc1.CARRIERS), self.make_entry("UnnamedSample", None)]
        self.assertEqual(rfc1.find_sample_ids_of_more_than_one_sample(results), ["S1", "UnnamedSample"])

    def test_build_output_with_repeated_and_missing_sample_ids(self):
        results = [
            (rfc1.CARRIERS, {**self.make_entry("UnnamedSample", rfc1.CARRIERS)[1], "InputPath": "b.vcf.gz"}),
            (rfc1.CARRIERS, {**self.make_entry("UnnamedSample", rfc1.CARRIERS)[1], "InputPath": "a.vcf.gz"}),
            (rfc1.SAMPLES_WITHOUT_RFC1_CALL, {"SampleId": "S0", "InputPath": "S0.vcf.gz", "Reason": "No record"}),
            (rfc1.SAMPLES_WITHOUT_RFC1_CALL, {"SampleId": None, "InputPath": "y.vcf.gz", "Reason": "Unreadable"}),
            (rfc1.SAMPLES_WITHOUT_RFC1_CALL, {"SampleId": None, "InputPath": "x.vcf.gz", "Reason": "Unreadable"}),
        ]
        output = rfc1.build_output(results, 100)
        self.assertEqual([entry["InputPath"] for entry in output[rfc1.CARRIERS]], ["a.vcf.gz", "b.vcf.gz"])
        self.assertEqual([entry["InputPath"] for entry in output[rfc1.SAMPLES_WITHOUT_RFC1_CALL]],
                         ["x.vcf.gz", "y.vcf.gz", "S0.vcf.gz"])

    def test_build_output(self):
        below_size_labels = (rfc1.ALLELE_LABEL_NO_OUTLIER_EXPANSION,
                             rfc1.ALLELE_LABEL_PATHOGENIC_MOTIF_BELOW_PATHOGENIC_SIZE)
        uncertain_labels = (rfc1.ALLELE_LABEL_NO_OUTLIER_EXPANSION, rfc1.ALLELE_LABEL_UNCERTAIN)
        results = [
            self.make_entry("S9", rfc1.CARRIERS, contains_pathogenic_motif=False, allele_labels=uncertain_labels),
            self.make_entry("S8", rfc1.CARRIERS, depends_on_aaagg=True),
            self.make_entry("S7", rfc1.CARRIERS),
            self.make_entry("S6", rfc1.CARRIERS, allele_labels=below_size_labels),
            self.make_entry("S5", rfc1.CANDIDATE_DIAGNOSES, depends_on_aaagg=True),
            self.make_entry("S4", rfc1.CANDIDATE_DIAGNOSES),
            self.make_entry("S3", rfc1.BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE),
            self.make_entry("S2", None),
            self.make_entry("S1", None),
            (rfc1.SAMPLES_WITHOUT_RFC1_CALL, {"SampleId": "S0", "InputPath": "S0.vcf.gz", "Reason": "No record"}),
        ]
        output = rfc1.build_output(results, 100)
        self.assertEqual(list(output), ["Description", "STRchiveRFC1Annotations", "Thresholds", "Summary",
                                        rfc1.CANDIDATE_DIAGNOSES, rfc1.BIALLELIC_EXPANSIONS_OF_UNCERTAIN_SIGNIFICANCE,
                                        rfc1.CARRIERS, rfc1.SAMPLES_WITHOUT_RFC1_CALL])
        self.assertTrue(output["Description"].startswith("This script detects candidate pathogenic expansions"))
        self.assertNotIn("\n", output["Description"])
        # entries with a pathogenic motif come first, and among them those that don't depend on AAAGG
        self.assertEqual([entry["SampleId"] for entry in output[rfc1.CARRIERS]], ["S6", "S7", "S8", "S9"])
        self.assertEqual([entry["SampleId"] for entry in output[rfc1.CANDIDATE_DIAGNOSES]], ["S4", "S5"])
        self.assertEqual(output["Summary"], {
            "NumSamplesChecked": 10,
            "NumCandidateDiagnoses": 2,
            "NumCandidateDiagnosesExcludingAAAGGDependent": 1,
            "NumBiallelicExpansionsOfUncertainSignificance": 1,
            "NumBiallelicExpansionsOfUncertainSignificanceWithPathogenicMotif": 1,
            "NumCarriers": 4,
            "NumCarriersOfPathogenicExpansion": 2,
            "NumCarriersOfPathogenicExpansionExcludingAAAGGDependent": 1,
            "NumCarriersWithPathogenicMotif": 3,
            "NumCarriersWithUncertainSignificanceMotif": 1,
            "NumSamplesWithoutReportableExpansion": 2,
            "NumSamplesWithoutRFC1Call": 1,
        })
        self.assertEqual(output["Thresholds"]["min_repeat_units_of_pathogenic_or_uncertain_significance_motifs"], 100)
        self.assertEqual(output["STRchiveRFC1Annotations"]["ReferenceOrientationMotifs"]["Pathogenic"],
                         ["AAGGG", "ACAGG", "AAAGG", "CAGGG"])
        json.dumps(output)


class MainTests(unittest.TestCase):

    def setUp(self):
        self.temporary_directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary_directory.cleanup)

    def write_vcf(self, file_name, record, sample_id):
        vcf_path = os.path.join(self.temporary_directory.name, file_name)
        with open(vcf_path, "wt") as f:
            f.write("\n".join(make_vcf_lines([record], sample_ids=(sample_id,))) + "\n")
        return vcf_path

    def run_main(self, arguments):
        with contextlib.redirect_stdout(io.StringIO()) as stdout:
            rfc1.main(arguments)
        return stdout.getvalue()

    def test_main_writes_the_output_json(self):
        carrier_vcf_path = self.write_vcf(
            "file1.vcf", make_heterozygous_record("AAAAG" * 10, "AAGGG" * 500), "Carrier")
        candidate_vcf_path = self.write_vcf(
            "file2.vcf", make_heterozygous_record("AAGGG" * 450, "AAGGG" * 800), "Candidate")
        normal_vcf_path = self.write_vcf(
            "file3.vcf", make_heterozygous_record("AAAAG" * 10, "AAAAG" * 100), "Normal")
        input_paths_file = os.path.join(self.temporary_directory.name, "paths.txt")
        with open(input_paths_file, "wt") as f:
            f.write(f"# more inputs\n{candidate_vcf_path}\n\n{normal_vcf_path}\n")
        output_path = os.path.join(self.temporary_directory.name, "out.json")
        stdout = self.run_main([carrier_vcf_path, "--input-paths-file", input_paths_file, "-o", output_path, "-t", "2"])
        self.assertIn("CandidateDiagnoses: 1 sample(s)", stdout)
        self.assertIn(f"Wrote {output_path}", stdout)
        self.assertNotIn("WARNING", stdout)
        with open(output_path) as f:
            output = json.load(f)
        self.assertEqual(output["Summary"]["NumSamplesChecked"], 3)
        self.assertEqual([entry["SampleId"] for entry in output[rfc1.CANDIDATE_DIAGNOSES]], ["Candidate"])
        self.assertEqual([entry["SampleId"] for entry in output[rfc1.CARRIERS]], ["Carrier"])
        self.assertEqual(output["Summary"]["NumSamplesWithoutReportableExpansion"], 1)

    def test_minimum_repeat_units_option(self):
        vcf_path = self.write_vcf("file1.vcf", make_heterozygous_record("AAAAG" * 10, "AAGAG" * 60), "SampleA")
        output_path = os.path.join(self.temporary_directory.name, "out.json")
        self.run_main([vcf_path, "-o", output_path])
        with open(output_path) as f:
            self.assertEqual(json.load(f)[rfc1.CARRIERS], [])
        self.run_main([vcf_path, "-o", output_path,
                       "--min-repeat-units-of-pathogenic-or-uncertain-significance-motifs", "30"])
        with open(output_path) as f:
            output = json.load(f)
        self.assertEqual([entry["SampleId"] for entry in output[rfc1.CARRIERS]], ["SampleA"])
        self.assertEqual(output["Thresholds"]["min_repeat_units_of_pathogenic_or_uncertain_significance_motifs"], 30)

    def test_two_inputs_with_the_same_sample_id_get_a_warning_and_are_both_listed(self):
        record = make_heterozygous_record("AAAAG" * 10, "AAGGG" * 500)
        vcf_paths = [self.write_vcf("file2.vcf", record, "UnnamedSample"),
                     self.write_vcf("file1.vcf", record, "UnnamedSample")]
        output_path = os.path.join(self.temporary_directory.name, "out.json")
        stdout = self.run_main(vcf_paths + ["-o", output_path])
        self.assertIn("WARNING: 1 SampleId(s) are in the header of more than one input VCF", stdout)
        self.assertIn("UnnamedSample", stdout)
        with open(output_path) as f:
            output = json.load(f)
        self.assertEqual([(entry["SampleId"], os.path.basename(entry["InputPath"])) for entry in output[rfc1.CARRIERS]],
                         [("UnnamedSample", "file1.vcf"), ("UnnamedSample", "file2.vcf")])

    def test_argument_errors(self):
        vcf_path = self.write_vcf("file1.vcf", make_heterozygous_record("AAAAG" * 10, "AAGGG" * 500), "SampleA")
        text_path = os.path.join(self.temporary_directory.name, "notes.txt")
        with open(text_path, "wt") as f:
            f.write("not a VCF\n")
        for arguments in (
                [],
                [os.path.join(self.temporary_directory.name, "missing.vcf")],
                [text_path],
                [vcf_path, vcf_path],
                [vcf_path, "-t", "0"],
                [vcf_path, "--min-repeat-units-of-pathogenic-or-uncertain-significance-motifs", "0"],
                [vcf_path, "-o", "gs://bucket/out.json"],
                [vcf_path, "-o", os.path.join(self.temporary_directory.name, "missing_folder", "out.json")],
                [vcf_path, "--input-paths-file", os.path.join(self.temporary_directory.name, "missing.txt")]):
            with self.assertRaises(SystemExit, msg=arguments), contextlib.redirect_stderr(io.StringIO()):
                rfc1.parse_args(arguments)


if __name__ == "__main__":
    unittest.main()
