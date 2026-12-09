import contextlib
import gzip
import io
import os
import subprocess
import tempfile
import unittest
import urllib.error
from unittest import mock

from str_analysis.utils import trgt_vcf_utils
from str_analysis.utils.trgt_vcf_utils import (
    check_if_header_line_declares_am_on_0_to_255_scale, download_index_of_gcs_vcf, parse_mean_methylation,
    parse_per_allele_format_value, parse_sample_alleles_in_per_allele_field_order,
    read_vcf_header_and_records_in_intervals,
    read_vcf_header_and_records_in_intervals_with_tabix, read_vcf_lines_from_start_to_end,
    run_tabix_to_get_header_and_records_in_intervals, split_genotype_into_allele_indices_in_per_allele_field_order)

INTERVALS = [("4", 39348424, 39348424), ("4", 39350044, 39350044)]


class SplitGenotypeTests(unittest.TestCase):

    # the lengths of a record's REF, ALT1 and ALT2
    ALLELE_LENGTHS = [55, 50, 2500]

    def split(self, genotype, lengths_in_al_field=None, allele_lengths=None):
        return split_genotype_into_allele_indices_in_per_allele_field_order(
            genotype, allele_lengths or self.ALLELE_LENGTHS, lengths_in_al_field)

    def test_phased_genotype_is_in_ascending_order_of_allele_number(self):
        self.assertEqual(self.split("2|1", "50,2500"), ["1", "2"])
        self.assertEqual(self.split("1|2", "50,2500"), ["1", "2"])
        self.assertEqual(self.split("10|9", allele_lengths=list(range(11))), ["9", "10"])

    def test_phased_genotype_whose_al_values_are_in_descending_order_after_trgt_merge(self):
        # trgt merge renumbered the alleles of a sample whose per-allele values were in the order 2500 bp, 50 bp
        self.assertEqual(self.split("1|2", "2500,50"), ["2", "1"])
        self.assertEqual(self.split("2|1", "2500,50"), ["2", "1"])

    def test_phased_genotype_without_al_or_with_alleles_of_equal_length_is_in_ascending_order(self):
        self.assertEqual(self.split("2|1"), ["1", "2"])
        self.assertEqual(self.split("2|1", "50,50", allele_lengths=[55, 50, 50]), ["1", "2"])

    def test_unphased_genotype_is_in_gt_order(self):
        self.assertEqual(self.split("1/2", "2500,50"), ["1", "2"])
        self.assertEqual(self.split("22/17", allele_lengths=list(range(23))), ["22", "17"])

    def test_genotype_with_an_uncalled_allele_or_an_undefined_allele(self):
        self.assertEqual(self.split("."), ["."])
        self.assertEqual(self.split(".|1"), [".", "1"])
        self.assertEqual(self.split("3|1"), ["3", "1"])

    def test_haploid_genotype(self):
        self.assertEqual(self.split("1"), ["1"])


class ParseSampleAllelesTests(unittest.TestCase):

    RECORD_FIELDS = ["chr4", "39348424", ".", "A" + "AAAAG" * 11, "A" + "AAAAG" * 10 + ",A" + "AAGGG" * 500, ".",
                     ".", "TRID=RFC1;END=39348479", "GT:AL:SD", "2|1:2500,50:3,12"]

    def test_record_with_a_padding_base(self):
        genotype, sample_values, allele_sequences, allele_indices = parse_sample_alleles_in_per_allele_field_order(
            self.RECORD_FIELDS, self.RECORD_FIELDS[9])
        self.assertEqual(genotype, "2|1")
        self.assertEqual(sample_values, {"GT": "2|1", "AL": "2500,50", "SD": "3,12"})
        self.assertEqual(allele_sequences, ["AAAAG" * 11, "AAAAG" * 10, "AAGGG" * 500])
        # AL is in descending order of allele number
        self.assertEqual(allele_indices, ["2", "1"])

    def test_record_without_a_padding_base_or_alt_alleles(self):
        record_fields = self.RECORD_FIELDS[:3] + ["AAAAG" * 11, "."] + self.RECORD_FIELDS[5:9] + [".:.:."]
        genotype, _, allele_sequences, allele_indices = parse_sample_alleles_in_per_allele_field_order(
            record_fields, record_fields[9], alleles_start_with_padding_base=False)
        self.assertEqual((genotype, allele_sequences, allele_indices), (".", ["AAAAG" * 11], ["."]))


class ParsePerAlleleFormatValueTests(unittest.TestCase):

    def test_values(self):
        self.assertEqual(parse_per_allele_format_value("247,280", 1, int), 280)
        self.assertEqual(parse_per_allele_format_value("0.25,0.37", 0, float), 0.25)
        self.assertEqual(parse_per_allele_format_value("50-50,2500-2500", 1, str), "2500-2500")

    def test_missing_values(self):
        self.assertIsNone(parse_per_allele_format_value(None, 0, int))
        self.assertIsNone(parse_per_allele_format_value("", 0, int))
        self.assertIsNone(parse_per_allele_format_value("247,.", 1, int))
        self.assertIsNone(parse_per_allele_format_value("247", 1, int))


class MeanMethylationTests(unittest.TestCase):

    def test_am_declared_as_integer_is_on_a_0_to_255_scale(self):
        self.assertTrue(check_if_header_line_declares_am_on_0_to_255_scale(
            '##FORMAT=<ID=AM,Number=.,Type=Integer,Description="Mean methylation level per allele">'))
        self.assertFalse(check_if_header_line_declares_am_on_0_to_255_scale(
            '##FORMAT=<ID=AM,Number=.,Type=Float,Description="Mean methylation level per allele">'))
        self.assertFalse(check_if_header_line_declares_am_on_0_to_255_scale(
            '##FORMAT=<ID=AL,Number=.,Type=Integer,Description="Length of each allele">'))

    def test_parse_mean_methylation(self):
        self.assertEqual(parse_mean_methylation("0.25,0.37", 1, False), 0.37)
        self.assertEqual(parse_mean_methylation("51,255", 0, True), 0.2)
        self.assertEqual(parse_mean_methylation("51,255", 1, True), 1.0)
        self.assertIsNone(parse_mean_methylation("51,.", 1, True))
        self.assertIsNone(parse_mean_methylation(None, 0, True))


class ReadVcfLinesTests(unittest.TestCase):

    def test_plain_and_gzipped_vcf(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            for filename, open_function in ("sample.vcf", open), ("sample.vcf.gz", gzip.open):
                vcf_path = os.path.join(temporary_directory, filename)
                with open_function(vcf_path, "wt") as f:
                    f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\n")
                self.assertEqual(list(read_vcf_lines_from_start_to_end(vcf_path)),
                                 ["##fileformat=VCFv4.2", "#CHROM\tPOS"])

    def test_local_vcf_without_an_index_is_read_from_start_to_end(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            vcf_path = os.path.join(temporary_directory, "sample.vcf")
            with open(vcf_path, "wt") as f:
                f.write("#CHROM\tPOS\nchr1\t100\n")
            with mock.patch.object(trgt_vcf_utils, "read_vcf_header_and_records_in_intervals_with_tabix") as tabix:
                self.assertEqual(list(read_vcf_header_and_records_in_intervals(vcf_path, INTERVALS)),
                                 ["#CHROM\tPOS", "chr1\t100"])
            tabix.assert_not_called()

    def test_url_is_read_with_tabix(self):
        with mock.patch.object(trgt_vcf_utils, "read_vcf_header_and_records_in_intervals_with_tabix",
                               return_value=["line"]) as tabix:
            self.assertEqual(read_vcf_header_and_records_in_intervals("gs://bucket/sample.vcf.gz", INTERVALS),
                             ["line"])
        tabix.assert_called_once_with("gs://bucket/sample.vcf.gz", INTERVALS)


class RunTabixTests(unittest.TestCase):

    def test_each_interval_is_requested_with_and_without_the_chr_prefix(self):
        with mock.patch("str_analysis.utils.trgt_vcf_utils.subprocess.run", return_value=subprocess.CompletedProcess(
                [], 0, stdout="line1\nline2\n", stderr="")) as mocked_run:
            lines = run_tabix_to_get_header_and_records_in_intervals(
                "sample.vcf.gz", [("4", 100, 100), ("16", 200, 300)], extra_tabix_args=("-D",))
        self.assertEqual(lines, ["line1", "line2"])
        self.assertEqual(mocked_run.call_args[0][0], [
            "tabix", "-h", "-D", "sample.vcf.gz", "chr4:100-100", "4:100-100", "chr16:200-300", "16:200-300"])

    def test_failure_raises_os_error(self):
        with mock.patch("str_analysis.utils.trgt_vcf_utils.subprocess.run", return_value=subprocess.CompletedProcess(
                [], 1, stdout="", stderr="could not load index")):
            with self.assertRaisesRegex(OSError, "tabix failed on sample.vcf.gz: could not load index"):
                run_tabix_to_get_header_and_records_in_intervals("sample.vcf.gz", [("4", 100, 100)])


class ReadUrlOrLocalVcfWithTabixTests(unittest.TestCase):

    def run_tabix_with_mocked_subprocess(self, vcf_path):
        """Calls read_vcf_header_and_records_in_intervals_with_tabix without running tabix.

        Returns:
            tuple: (the tabix command, the keyword args given to subprocess.run, whether the cwd keyword arg was
                an existing empty directory while tabix would have been running)
        """
        cwd_was_an_empty_directory = []

        def record_whether_cwd_is_an_empty_directory(command, **kwargs):
            cwd = kwargs.get("cwd")
            cwd_was_an_empty_directory.append(cwd is not None and os.path.isdir(cwd) and not os.listdir(cwd))
            return subprocess.CompletedProcess(command, 0, stdout="", stderr="")

        with mock.patch("str_analysis.utils.trgt_vcf_utils.subprocess.run",
                        side_effect=record_whether_cwd_is_an_empty_directory) as mocked_run:
            read_vcf_header_and_records_in_intervals_with_tabix(vcf_path, [("16", 17470908, 17470922)])
        mocked_run.assert_called_once()
        return mocked_run.call_args.args[0], mocked_run.call_args.kwargs, cwd_was_an_empty_directory[0]

    def test_url_is_queried_from_an_empty_directory_without_downloading_its_index(self):
        vcf_url = "https://host/sample1.vcf.gz"
        command, kwargs, cwd_was_an_empty_directory = self.run_tabix_with_mocked_subprocess(vcf_url)
        self.assertEqual(
            command, ["tabix", "-h", "-D", vcf_url, "chr16:17470908-17470922", "16:17470908-17470922"])
        self.assertTrue(cwd_was_an_empty_directory)
        self.assertNotEqual(os.path.realpath(kwargs["cwd"]), os.path.realpath(os.getcwd()))
        # the directory was only needed while tabix ran
        self.assertFalse(os.path.exists(kwargs["cwd"]))

    def test_local_vcf_is_queried_from_the_current_directory(self):
        command, kwargs, _ = self.run_tabix_with_mocked_subprocess("relative/path/sample1.vcf.gz")
        self.assertEqual(
            command,
            ["tabix", "-h", "relative/path/sample1.vcf.gz", "chr16:17470908-17470922", "16:17470908-17470922"])
        self.assertIsNone(kwargs["cwd"])


class FakeHttpResponse(io.BytesIO):
    """Stands in for the response that urllib.request.urlopen returns."""


def make_http_error(code):
    return urllib.error.HTTPError("https://storage.googleapis.com/...", code, "error", None, None)


class ReadGcsVcfTests(unittest.TestCase):
    """Tests of reading a gs:// VCF, with the download of its index and the tabix command replaced by stand-ins."""

    GCS_VCF_PATH = "gs://bucket/folder/SampleA.combined.sorted.vcf.gz"

    def setUp(self):
        self.temporary_directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary_directory.cleanup)

    def test_download_tbi_index_with_access_token(self):
        with mock.patch.dict(os.environ, {"GCS_OAUTH_TOKEN": "token123"}), mock.patch.object(
                trgt_vcf_utils.urllib.request, "urlopen", return_value=FakeHttpResponse(b"index contents")) as urlopen:
            local_index_path = download_index_of_gcs_vcf(self.GCS_VCF_PATH, self.temporary_directory.name)
        self.assertEqual(local_index_path, os.path.join(self.temporary_directory.name, "index.tbi"))
        with open(local_index_path, "rb") as f:
            self.assertEqual(f.read(), b"index contents")
        request = urlopen.call_args.args[0]
        self.assertEqual(request.full_url, "https://storage.googleapis.com/storage/v1/b/bucket/o/"
                                           "folder%2FSampleA.combined.sorted.vcf.gz.tbi?alt=media")
        self.assertEqual(request.get_header("Authorization"), "Bearer token123")

    def test_download_without_access_token_sends_no_authorization_header(self):
        environment_without_token = {key: value for key, value in os.environ.items() if key != "GCS_OAUTH_TOKEN"}
        with mock.patch.dict(os.environ, environment_without_token, clear=True), mock.patch.object(
                trgt_vcf_utils.urllib.request, "urlopen", return_value=FakeHttpResponse(b"index contents")) as urlopen:
            download_index_of_gcs_vcf(self.GCS_VCF_PATH, self.temporary_directory.name)
        self.assertIsNone(urlopen.call_args.args[0].get_header("Authorization"))

    def test_download_csi_index_when_there_is_no_tbi(self):
        with mock.patch.object(trgt_vcf_utils.urllib.request, "urlopen",
                               side_effect=[make_http_error(404), FakeHttpResponse(b"csi contents")]) as urlopen:
            local_index_path = download_index_of_gcs_vcf(self.GCS_VCF_PATH, self.temporary_directory.name)
        self.assertEqual(os.path.basename(local_index_path), "index.csi")
        self.assertTrue(urlopen.call_args.args[0].full_url.endswith("vcf.gz.csi?alt=media"))

    def test_download_raises_when_there_is_no_index(self):
        with mock.patch.object(trgt_vcf_utils.urllib.request, "urlopen", side_effect=[make_http_error(404)] * 2):
            with self.assertRaisesRegex(FileNotFoundError, "has no .tbi or .csi index"):
                download_index_of_gcs_vcf(self.GCS_VCF_PATH, self.temporary_directory.name)

    def test_download_raises_when_access_is_refused(self):
        for code in (401, 403):
            with mock.patch.object(trgt_vcf_utils.urllib.request, "urlopen", side_effect=make_http_error(code)):
                with self.assertRaisesRegex(PermissionError, f"HTTP {code}"):
                    download_index_of_gcs_vcf(self.GCS_VCF_PATH, self.temporary_directory.name)

    def test_gcs_vcf_is_read_with_its_downloaded_index(self):
        with mock.patch.object(trgt_vcf_utils, "download_index_of_gcs_vcf", return_value="/tmp/x/index.tbi"), \
                mock.patch.object(trgt_vcf_utils, "run_tabix_to_get_header_and_records_in_intervals",
                                  return_value=["line"]) as run_tabix:
            self.assertEqual(read_vcf_header_and_records_in_intervals_with_tabix(self.GCS_VCF_PATH, INTERVALS),
                             ["line"])
        run_tabix.assert_called_once_with(f"{self.GCS_VCF_PATH}##idx##/tmp/x/index.tbi", INTERVALS)

    def test_local_vcf_is_read_without_downloading_an_index(self):
        with mock.patch.object(trgt_vcf_utils, "download_index_of_gcs_vcf") as download, \
                mock.patch.object(trgt_vcf_utils, "run_tabix_to_get_header_and_records_in_intervals",
                                  return_value=["line"]) as run_tabix:
            self.assertEqual(read_vcf_header_and_records_in_intervals_with_tabix("/data/SampleA.vcf.gz", INTERVALS),
                             ["line"])
        download.assert_not_called()
        run_tabix.assert_called_once_with("/data/SampleA.vcf.gz", INTERVALS)

    def test_gcs_vcf_is_read_again_after_a_failure(self):
        with mock.patch.object(trgt_vcf_utils, "download_index_of_gcs_vcf", return_value="/tmp/x/index.tbi"), \
                mock.patch.object(trgt_vcf_utils, "run_tabix_to_get_header_and_records_in_intervals",
                                  side_effect=[OSError("timed out"), ["line"]]) as run_tabix, \
                mock.patch.object(trgt_vcf_utils.time, "sleep") as sleep, contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(read_vcf_header_and_records_in_intervals_with_tabix(self.GCS_VCF_PATH, INTERVALS),
                             ["line"])
        self.assertEqual(run_tabix.call_count, 2)
        sleep.assert_called_once_with(trgt_vcf_utils.PAUSES_BEFORE_READING_A_GCS_VCF_AGAIN_IN_SECONDS[0])

    def test_gcs_vcf_read_gives_up_after_3_failures(self):
        with mock.patch.object(trgt_vcf_utils, "download_index_of_gcs_vcf", return_value="/tmp/x/index.tbi"), \
                mock.patch.object(trgt_vcf_utils, "run_tabix_to_get_header_and_records_in_intervals",
                                  side_effect=OSError("timed out")) as run_tabix, \
                mock.patch.object(trgt_vcf_utils.time, "sleep"), contextlib.redirect_stdout(io.StringIO()):
            with self.assertRaisesRegex(OSError, "timed out"):
                read_vcf_header_and_records_in_intervals_with_tabix(self.GCS_VCF_PATH, INTERVALS)
        self.assertEqual(run_tabix.call_count, 3)

    def test_gcs_vcf_is_not_read_again_when_access_is_refused_or_the_index_is_missing(self):
        for error in (PermissionError("HTTP 403"), FileNotFoundError("no index")):
            with mock.patch.object(trgt_vcf_utils, "download_index_of_gcs_vcf", side_effect=error) as download, \
                    mock.patch.object(trgt_vcf_utils.time, "sleep") as sleep:
                with self.assertRaises(type(error)):
                    read_vcf_header_and_records_in_intervals_with_tabix(self.GCS_VCF_PATH, INTERVALS)
            self.assertEqual(download.call_count, 1)
            sleep.assert_not_called()


if __name__ == "__main__":
    unittest.main()
