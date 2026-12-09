"""Functions for reading TRGT VCFs that don't depend on which locus is being checked."""

import gzip
import os
import re
import shutil
import subprocess
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request

# Reading a gs:// file can time out when many are read at once. A gs:// file is read up to 3 times, pausing this many
# seconds after each failed attempt.
PAUSES_BEFORE_READING_A_GCS_VCF_AGAIN_IN_SECONDS = (5, 15)


def is_gcs_path(path):
    """Returns whether a path is a Google Cloud Storage path like gs://bucket/sample.vcf.gz."""
    return path.startswith("gs://")


def is_url(path):
    """Returns whether a path is a URL like gs://bucket/sample.vcf.gz or https://host/sample.vcf.gz rather than a local
    path."""
    return "://" in path


def check_whether_local_vcf_can_be_read_with_tabix(vcf_path):
    """Returns whether a local VCF has a .tbi or .csi index next to it and the tabix command (part of htslib) is
    installed."""
    return bool(shutil.which("tabix")) and (os.path.isfile(vcf_path + ".tbi") or os.path.isfile(vcf_path + ".csi"))


def read_vcf_lines_from_start_to_end(vcf_path):
    """Yields the lines of a local VCF (gzipped, bgzipped or uncompressed), without their line endings."""
    with (gzip.open if vcf_path.endswith((".gz", ".bgz")) else open)(vcf_path, "rt") as f:
        for line in f:
            yield line.rstrip("\n")


def run_tabix_to_get_header_and_records_in_intervals(
        vcf_path_for_tabix, intervals, extra_tabix_args=(), working_directory=None):
    """Runs tabix to get the header lines of a bgzipped, indexed VCF and its records that overlap the given intervals.

    Args:
        vcf_path_for_tabix (str): the VCF's path or URL as tabix takes it, e.g. <VCF path>##idx##<index path>.
        intervals (list): (chromosome without "chr" prefix, 1-based start, 1-based end) tuples. Each interval is
            requested with and without the "chr" prefix, since tabix skips a contig name that the VCF doesn't have.
        extra_tabix_args (tuple): more tabix options, e.g. ("-D",).
        working_directory (str): the folder to run tabix in, or None for the current folder.

    Returns:
        list: the lines tabix printed, without their line endings.

    Raises:
        OSError: if tabix fails.
    """
    regions = [f"{chromosome_prefix}{chromosome}:{start}-{end}"
               for chromosome, start, end in intervals for chromosome_prefix in ("chr", "")]
    result = subprocess.run(["tabix", "-h", *extra_tabix_args, vcf_path_for_tabix] + regions,
                            capture_output=True, text=True, cwd=working_directory)
    if result.returncode != 0:
        raise OSError(f"tabix failed on {vcf_path_for_tabix}: {result.stderr.strip()[-500:]}")
    return result.stdout.splitlines()


def download_index_of_gcs_vcf(vcf_path, local_directory):
    """Downloads the .tbi index of a gs:// VCF, or its .csi index if it has no .tbi, over HTTPS, using the
    GCS_OAUTH_TOKEN environment variable as the access token if it is set.

    Args:
        vcf_path (str): the gs:// path of the VCF.
        local_directory (str): the folder to save the index in.

    Returns:
        str: the local path of the index.

    Raises:
        FileNotFoundError: if the VCF has neither index.
        PermissionError: if Google Cloud Storage refuses access (HTTP 401 or 403).
        OSError: if the download fails for another reason.
    """
    bucket, object_name = vcf_path[len("gs://"):].split("/", 1)
    access_token = os.environ.get("GCS_OAUTH_TOKEN")
    for index_suffix in (".tbi", ".csi"):
        url = (f"https://storage.googleapis.com/storage/v1/b/{bucket}/o/"
               f"{urllib.parse.quote(object_name + index_suffix, safe='')}?alt=media")
        request = urllib.request.Request(
            url, headers={"Authorization": f"Bearer {access_token}"} if access_token else {})
        try:
            with urllib.request.urlopen(request, timeout=120) as response:
                index_contents = response.read()
        except urllib.error.HTTPError as e:
            if e.code == 404:
                continue
            if e.code in (401, 403):
                raise PermissionError(
                    f"Google Cloud Storage refused access to {vcf_path}{index_suffix} (HTTP {e.code}). Check that "
                    f"GCS_OAUTH_TOKEN is set to a current access token of an account that can read the bucket") from e
            raise
        local_index_path = os.path.join(local_directory, "index" + index_suffix)
        with open(local_index_path, "wb") as f:
            f.write(index_contents)
        return local_index_path
    raise FileNotFoundError(f"{vcf_path} has no .tbi or .csi index next to it")


def read_vcf_header_and_records_in_intervals_with_tabix(vcf_path, intervals):
    """Returns the header lines of a bgzipped, indexed VCF and its records that overlap the intervals, by running
    tabix.

    A local VCF is passed to tabix as it is. For a gs:// VCF, the index is downloaded first and passed to tabix, which
    takes about 1.5 seconds per file, while tabix takes about 10 seconds to read an index from gs:// itself, and the
    VCF is tried up to 3 times. Any other URL (e.g. https://) is passed to tabix as it is.

    Args:
        vcf_path (str): local path or URL of the VCF.
        intervals (list): see run_tabix_to_get_header_and_records_in_intervals.

    Returns:
        list: the lines tabix printed, without their line endings.

    Raises:
        OSError: if the index can't be downloaded or tabix fails.
    """
    if not is_url(vcf_path):
        return run_tabix_to_get_header_and_records_in_intervals(vcf_path, intervals)

    if not is_gcs_path(vcf_path):
        # For a URL, htslib uses an index file of the same name in the current directory if there is one, and
        # otherwise downloads the index into the current directory, where a later run on another VCF of the same
        # name would use it and could silently return no records. Running tabix in a new, empty directory avoids the
        # first, and -D (don't download the index file) avoids the second.
        with tempfile.TemporaryDirectory() as empty_directory:
            return run_tabix_to_get_header_and_records_in_intervals(
                vcf_path, intervals, extra_tabix_args=("-D",), working_directory=empty_directory)

    for pause_seconds in (*PAUSES_BEFORE_READING_A_GCS_VCF_AGAIN_IN_SECONDS, None):
        try:
            with tempfile.TemporaryDirectory() as temporary_directory:
                local_index_path = download_index_of_gcs_vcf(vcf_path, temporary_directory)
                # htslib reads <file>##idx##<index> as a file and the index to use for it
                return run_tabix_to_get_header_and_records_in_intervals(
                    f"{vcf_path}##idx##{local_index_path}", intervals)
        except OSError as e:
            # a missing index or refused access won't change on another attempt
            if pause_seconds is None or isinstance(e, (FileNotFoundError, PermissionError)):
                raise
            print(f"WARNING: reading {vcf_path} failed ({type(e).__name__}: {e}); trying again in {pause_seconds}s")
            time.sleep(pause_seconds)


def read_vcf_header_and_records_in_intervals(vcf_path, intervals):
    """Returns the header lines of a VCF and its records that could overlap the intervals.

    A URL, or a local VCF for which check_whether_local_vcf_can_be_read_with_tabix, is read with
    read_vcf_header_and_records_in_intervals_with_tabix. Any other local VCF is read from start to end, so all of its
    records are returned and the caller still has to pick the ones it needs.

    Args:
        vcf_path (str): local path or URL of the VCF.
        intervals (list): see run_tabix_to_get_header_and_records_in_intervals.

    Returns:
        iterable: the VCF lines, without their line endings.

    Raises:
        OSError: if the VCF can't be read.
    """
    if is_url(vcf_path) or check_whether_local_vcf_can_be_read_with_tabix(vcf_path):
        return read_vcf_header_and_records_in_intervals_with_tabix(vcf_path, intervals)
    return read_vcf_lines_from_start_to_end(vcf_path)


def split_genotype_into_allele_indices_in_per_allele_field_order(genotype, allele_lengths, lengths_in_al_field):
    """Splits a TRGT genotype (GT) into its allele indices, in the order of the sample's per-allele FORMAT values
    (AL, ALLR, SD, AP, AM, etc.).

    TRGT writes the per-allele values in ascending order of allele number. For a phased genotype such as 2|1 that
    differs from the order in the GT (see "Allele order and phased genotypes" in
    https://github.com/PacificBiosciences/trgt/blob/main/docs/vcf_files.md). trgt merge renumbers the alleles without
    reordering the values, so in a merged VCF the values of an unphased genotype are still in GT order, which can be
    descending (e.g. 22/17), and those of a phased genotype can be in descending order of the new allele numbers. For
    a phased genotype, the order whose allele lengths match the AL values is therefore used when the alleles differ in
    length, and ascending order otherwise.

    Args:
        genotype (str): the GT value, e.g. "1/2", "2|1" or ".".
        allele_lengths (list): the length of each of the record's alleles, REF first, without TRGT's padding base,
            which is how AL gives them.
        lengths_in_al_field (str): the sample's AL value (e.g. "50,2500"), or None if the record has no AL field.

    Returns:
        list: the allele indices as strings, e.g. ["1", "2"] for "2|1". A genotype with an uncalled allele (".") or an
            index that the record doesn't define is returned in GT order.
    """
    allele_indices = re.split("[/|]", genotype)
    if "|" not in genotype or not all(
            allele_index.isdigit() and int(allele_index) < len(allele_lengths) for allele_index in allele_indices):
        return allele_indices
    ascending_order = sorted(allele_indices, key=int)
    lengths_in_ascending_order = [str(allele_lengths[int(allele_index)]) for allele_index in ascending_order]
    lengths_from_al_field = (lengths_in_al_field or "").split(",")
    if (lengths_in_ascending_order != lengths_from_al_field
            and lengths_in_ascending_order[::-1] == lengths_from_al_field):
        return ascending_order[::-1]
    return ascending_order


def parse_sample_alleles_in_per_allele_field_order(record_fields, sample_column, alleles_start_with_padding_base=True):
    """Parses the parts of a TRGT VCF record that describe one sample's alleles.

    Args:
        record_fields (list): the record's tab-separated fields.
        sample_column (str): the sample's column of the record (e.g. "1/2:247,280:...").
        alleles_start_with_padding_base (bool): whether REF and ALT start with the base before the repeat region, as
            they do from TRGT 1.0 on.

    Returns:
        tuple: (the sample's GT value; a dict of the sample's FORMAT values by key; the record's allele sequences, REF
            first, without the padding base; the sample's allele indices in the order of its per-allele FORMAT values,
            from split_genotype_into_allele_indices_in_per_allele_field_order).
    """
    padding_length = 1 if alleles_start_with_padding_base else 0
    allele_sequences = [sequence[padding_length:] for sequence in [record_fields[3]] + [
        sequence for sequence in record_fields[4].split(",") if sequence != "."]]
    sample_values = dict(zip(record_fields[8].split(":"), sample_column.split(":")))
    genotype = sample_values.get("GT", ".")
    return genotype, sample_values, allele_sequences, split_genotype_into_allele_indices_in_per_allele_field_order(
        genotype, [len(sequence) for sequence in allele_sequences], sample_values.get("AL"))


def parse_per_allele_format_value(comma_separated_values, allele_position, convert_value):
    """Returns one allele's value from a per-allele TRGT FORMAT field such as AL, ALLR, SD, AP or AM.

    Args:
        comma_separated_values (str): the field's value in the sample's column (e.g. "247,280"), or None if the
            record doesn't have the field.
        allele_position (int): 0-based position of the allele among the field's values, as given by
            split_genotype_into_allele_indices_in_per_allele_field_order.
        convert_value (callable): converts the allele's value from a string, e.g. int or float.

    Returns:
        the allele's converted value, or None if it is missing ("." or empty).
    """
    values = (comma_separated_values or "").split(",")
    if allele_position >= len(values) or values[allele_position] in ("", "."):
        return None
    return convert_value(values[allele_position])


def check_if_header_line_declares_am_on_0_to_255_scale(header_line):
    """Returns whether a VCF header line declares the AM (mean methylation) FORMAT field as an Integer, which older
    TRGT versions wrote on a scale of 0 to 255. Later versions declare AM as a Float from 0 to 1."""
    return header_line.startswith("##FORMAT=<ID=AM,") and "Type=Integer" in header_line


def parse_mean_methylation(am_field_value, allele_position, am_is_on_0_to_255_scale):
    """Returns one allele's mean methylation, from 0 to 1, from the AM field.

    Args:
        am_field_value (str): the AM value in the sample's column (e.g. "0.25,0.37"), or None if the record doesn't
            have the field.
        allele_position (int): see parse_per_allele_format_value.
        am_is_on_0_to_255_scale (bool): whether the VCF's header declares AM as an Integer (see
            check_if_header_line_declares_am_on_0_to_255_scale), in which case the value is divided by 255.

    Returns:
        float: the allele's mean methylation, or None if it is missing.
    """
    mean_methylation = parse_per_allele_format_value(am_field_value, allele_position, float)
    if mean_methylation is None or not am_is_on_0_to_255_scale:
        return mean_methylation
    return mean_methylation / 255
