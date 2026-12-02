"""
This script takes a wide-format TSV file with columns:

trid     (example: "10-100000859-100000887-A" or "10-100000859-100000887-A,10-100001413-100001429-T")
motif    (example: "A")
<sample1> <sample2> ...  (example: "3,3" meaning two alleles of size 3; "3" for a hemizygous
         call; "." for a no-call. An allele TRGT couldn't measure is also written as ".", so
         ".,." is a diploid call where neither allele was measured, and "3,." one where only
         one was. The measured allele of a partial call still counts toward AlleleSizeHistogram,
         NumCalledAlleles and the stats derived from them, but that sample is left out of
         BiallelicHistogram and ShortAllele*, which need a fully observed genotype, and out of
         HemiAllele*, which counts only male samples whose chrX/chrY genotype is a single
         measured allele.)

and outputs a per-locus summary table with allele frequency histograms and statistics.

When ``--vcf-trid-metadata-tsv`` is provided (the small TSV produced by
extract_trid_metadata_from_TRGT_vcf.py with columns ``trid, locus_id, motif,
interval, vc``), each output row also carries:

    LocusId  = the resolved single locus_id (chrom-start-end-motif) for this row
    Interval = the span of the TRGT VCF record whose genotypes this row came from,
               written as "{chrom}:{vcf_start_0based}-{vcf_end_1based}" with no "chr"
               prefix. They use the same coordinate convention as the start and end
               inside a LocusId: 0-based start, exclusive end. For a TR that TRGT
               genotyped on its own, Interval restates the locus definition from the
               catalog, and is just the LocusId without the motif:

                   LocusId "1-10000-10108-TAACCC"  ->  Interval "1:10000-10108"

               For a TR genotyped inside a variation cluster, the record spans the
               whole cluster instead of this one repeat:

                   cluster TRID "VC:1:83829-84031" covers 6 repeats, so the row for
                   LocusId "1-83911-83922-AG" also gets Interval "1:83829-84031"

    VC       = the variation cluster's own span, "{chrom}:{POS}-{END}", when the
               row was genotyped as part of a cluster, or "" for an isolated TR.
               A cluster is recognized under any of the catalog conventions in
               circulation: STRUC starting with <VC, which covers both the bare
               counter <VC1> and <VC:chrom:start-end>, or TRID starting with
               VC:. For a cluster row this
               is the same string as Interval; the difference between the two columns
               is that VC is empty for an isolated TR.

    TRID     = the INFO/TRID of that VCF record, copied through from the LPS table.
               Two records can cover the same repeat over the same span under
               different TRIDs (e.g. one naming a repeat by gene and one by
               coordinates), which only this column tells apart.

These columns disambiguate the rows that share a LocusId because the same
LocusId was genotyped under multiple TRGT catalog intervals (e.g. once as a
standalone TR and once inside a VC).

Each LPS row's (trid, motif) key resolves to exactly one chunk of the pre-built
(trid, motif) -> chunk map, where a chunk groups all LocusIds genotyped by the
same VCF record (so a compound TRID with three LocusIds ending in ``-AGAA`` for
motif ``AGAA`` produces a single chunk containing three locus_ids, all sharing
the same interval/vc, and the script emits three output rows from the LPS row's
allele data). A key matching more than one VCF record is left out entirely,
since nothing in the LPS table says which record a row came from, and its LPS
rows are skipped with a warning. An LPS row whose key isn't in the metadata has no
LocusId to attach to, so it is skipped with a warning. A second LPS row for a key
an earlier row already claimed is an error, unless it repeats that row exactly, in
which case it carries no new data and is also skipped with a warning.

The script enforces a process-wide uniqueness invariant: no two output rows
share the same (LocusId, Interval, VC, TRID) tuple.
"""

import argparse
import collections
import gzip
import json
import os
import numpy as np
import tqdm


HEADER_FIELDS = [
    "LocusId",
    "Motif",
    "Interval",
    "VC",
    "TRID",
    "AlleleSizeHistogram",
    "BiallelicHistogram",
    "Min",
    "Mode",
    "Mean",
    "Stdev",
    "Median",
    "99thPercentile",
    "Max",
    "ShortAllele99thPercentile",
    "ShortAlleleMax",
    "HemiAllele99thPercentile",
    "HemiAlleleMax",
    "UniqueAlleleLengths",
    "NumCalledAlleles",
    "ShortAlleleMin",
    "ShortAlleleMode",
    "ShortAlleleStdev",
    "ShortAlleleMedian",
    "ShortAlleleNumCalledAlleles",
    "HemiAlleleMin",
    "HemiAlleleMode",
    "HemiAlleleStdev",
    "HemiAlleleMedian",
    "HemiAlleleNumCalledAlleles",
]

# The statistics that compute_allele_size_statistics returns, which the ShortAllele* and HemiAllele* columns repeat for
# the shorter allele of each sample and for the hemizygous alleles
ALLELE_SIZE_STATISTICS = ["Min", "Mode", "Stdev", "Median", "99thPercentile", "Max", "NumCalledAlleles"]


def load_vcf_trid_metadata(tsv_path):
    """Loads the small TRID-metadata TSV into ``(trid, motif) -> chunk``.

    The TSV is produced by ``str_analysis/extract_trid_metadata_from_TRGT_vcf.py``
    with columns ``trid, locus_id, motif, interval, vc``. Consecutive rows
    with the same ``(trid, motif, interval, vc)`` come from the same VCF
    record and are grouped into a single chunk
    ``(interval, vc, [locus_id, ...])``.

    A ``(trid, motif)`` key can match more than one VCF record, which happens when a variation
    cluster shares a TRID with a repeat it contains
    (https://github.com/PacificBiosciences/trgt-lps/issues/5). The LPS table holds one row per
    record for such a key, and nothing in those rows says which record each came from, so no row
    can be attached to a record without guessing. Those keys are left out of the returned map and
    listed in the second returned value, so the caller can skip their LPS rows with a warning.

    Args:
        tsv_path: Path to the gzipped or plain TSV.

    Returns:
        tuple: ``(dict[(trid, motif), (interval, vc, [locus_id, ...])], set of the (trid, motif)
        keys that match more than one VCF record)``.
    """
    opener = gzip.open if str(tsv_path).endswith((".gz", ".bgz")) else open
    metadata = {}
    multi_record_keys = set()
    num_records_dropped = 0
    current_key = None
    current_chunk_key = None
    current_locus_ids = None

    def flush():
        nonlocal num_records_dropped
        if current_key is None or current_chunk_key is None:
            return
        interval, vc = current_chunk_key
        if current_key in multi_record_keys:
            return
        if current_key not in metadata:
            metadata[current_key] = (interval, vc, current_locus_ids)
            return

        # A second record for this key: which LPS row belongs to which record can't be decided,
        # so drop the key and let the caller skip its rows.
        previous_interval, _, _ = metadata.pop(current_key)
        multi_record_keys.add(current_key)
        num_records_dropped += 1
        if num_records_dropped <= 10:
            trid, motif = current_key
            print(f"WARNING: (trid={trid!r}, motif={motif!r}) matches more than one VCF record "
                  f"({previous_interval!r} and {interval!r}), so no LPS row can be attached to either "
                  f"one; skipping this key")

    with opener(tsv_path, "rt") as f:
        header = next(f).rstrip("\n").split("\t")
        expected = ["trid", "locus_id", "motif", "interval", "vc"]
        if header != expected:
            raise ValueError(
                f"--vcf-trid-metadata-tsv header must be {expected!r}; got {header!r}"
            )
        for line in f:
            trid, locus_id, motif, interval, vc = line.rstrip("\n").split("\t")
            key = (trid, motif)
            chunk_key = (interval, vc)
            if key != current_key or chunk_key != current_chunk_key:
                flush()
                current_key = key
                current_chunk_key = chunk_key
                current_locus_ids = [locus_id]
            else:
                current_locus_ids.append(locus_id)
        flush()
    return metadata, multi_record_keys


def _format_decimal(value):
    """Format a numeric value as an integer if whole, otherwise round to 2 decimal places."""
    if value == int(value):
        return int(value)
    return round(float(value), 2)


def compute_allele_size_statistics(allele_sizes, column_prefix=""):
    """Returns the ALLELE_SIZE_STATISTICS of a list of allele sizes, formatted as in the output table.

    Args:
        allele_sizes (list): the allele sizes, at least one.
        column_prefix (str): prefix of the returned keys, e.g. "ShortAllele".

    Returns:
        dict: column name -> value. The mode is the smallest of the most common sizes, and the standard deviation is
        the population standard deviation.
    """
    allele_counts = collections.Counter(allele_sizes)
    highest_count = max(allele_counts.values())
    return {
        f"{column_prefix}Min": int(min(allele_sizes)),
        f"{column_prefix}Mode": min(size for size, count in allele_counts.items() if count == highest_count),
        f"{column_prefix}Stdev": f"{np.std(allele_sizes):.2f}",
        f"{column_prefix}Median": _format_decimal(np.median(allele_sizes)),
        f"{column_prefix}99thPercentile": _format_decimal(np.percentile(allele_sizes, 99)),
        f"{column_prefix}Max": int(max(allele_sizes)),
        f"{column_prefix}NumCalledAlleles": len(allele_sizes),
    }


def compute_histograms(allele_sizes, alleles_by_sample_id, partially_called_sample_ids=()):
    """Compute allele size and biallelic histogram strings.

    Args:
        allele_sizes: list of allele sizes
        alleles_by_sample_id: dict mapping sample_id to list of allele sizes
        partially_called_sample_ids: sample ids whose genotype at this locus had at least one
            allele written as "." in the LPS table. Their called allele still counts in the
            allele size histogram, but they are left out of the biallelic histogram because a
            single allele there means a hemizygous call, and doubling a partial call would
            invent a homozygous genotype that was never observed.

    Returns:
        tuple of (allele_size_histogram_str, biallelic_histogram_str), or ("", "") if empty
    """
    if not allele_sizes:
        return "", ""

    allele_counts = collections.Counter(allele_sizes)
    genotype_counts = collections.defaultdict(int)
    for sample_id, allele_list in alleles_by_sample_id.items():
        if sample_id in partially_called_sample_ids:
            continue
        if len(allele_list) == 1:
            allele_list = allele_list * 2
        genotype_counts[tuple(sorted(allele_list))] += 1

    return (
        ",".join(f"{size}x:{count}" for size, count in sorted(allele_counts.items())),
        ",".join(f"{g[0]}/{g[1]}:{count}" for g, count in sorted(genotype_counts.items(), key=lambda x: (x[0][0], x[0][1]))),
    )


def compute_row(locus_id, motif, allele_sizes, alleles_by_sample_id, interval="", vc="", trid="",
                sample_id_to_sex=None, partially_called_sample_ids=()):
    """Compute statistics for a group of allele sizes.

    Args:
        locus_id (str): the single LocusId (chrom-start-end-motif) for this row
        motif (str): the motif
        allele_sizes (list): the allele sizes for all samples
        alleles_by_sample_id (dict): the alleles for the current key by sample id
        interval (str): TRGT interval ``"{chrom}:{vcf_start_0based}-{vcf_end_1based}"`` or ``""``
        vc (str): inner ``<VC:...>`` span or ``""`` for an isolated TR
        trid (str): the ``INFO/TRID`` of the VCF record this row's genotypes came from
        sample_id_to_sex (dict): sample_id -> "male"/"female", or None/empty if unavailable
        partially_called_sample_ids (set): sample ids whose genotype at this locus had at least
            one allele written as "." in the LPS table. Their called allele still counts in the
            allele size histogram and the stats computed from it, but they are excluded from
            BiallelicHistogram, from ShortAllele*, which need a fully observed genotype, and from
            HemiAllele*, which needs a genotype known to be hemizygous. ShortAllele* is "" when no
            sample at this locus has a fully observed genotype.

    Returns:
        dict: a dictionary mapping HEADER_FIELDS keys to values, or None if allele_sizes is empty
    """

    if not allele_sizes:
        return None

    allele_sizes = sorted(allele_sizes)

    short_alleles = []
    for sample_id, allele_list in alleles_by_sample_id.items():
        if sample_id in partially_called_sample_ids:
            continue  # the other allele wasn't called, so which of the two is shorter is unknown
        if len(allele_list) == 1:
            short_alleles.append(allele_list[0])
        elif len(allele_list) == 2:
            short_alleles.append(min(allele_list))
        else:
            raise ValueError(f"Found {len(allele_list)} alleles for {sample_id} in {locus_id} {motif}")

    allele_histogram, biallelic_histogram = compute_histograms(
        allele_sizes, alleles_by_sample_id, partially_called_sample_ids)

    # ShortAllele* needs at least one fully observed genotype. Every sample at this locus
    # having a partial call leaves short_alleles empty, in which case these columns are ""
    # rather than a statistic computed from half-observed genotypes.
    short_allele_statistics = (compute_allele_size_statistics(short_alleles, "ShortAllele") if short_alleles
                               else {f"ShortAllele{statistic}": "" for statistic in ALLELE_SIZE_STATISTICS})

    # Hemi* columns cover hemizygous calls at chrX/chrY loci: male samples whose genotype was a
    # single measured allele. That leaves out a male diploid call in a pseudoautosomal region, and
    # a partial call, whose second allele just wasn't measured. This way they aren't diluted by the
    # female diploid calls that ShortAllele*/AlleleSize* mix in for chrX.
    hemi_alleles = []
    chrom = locus_id.split("-", 1)[0]
    if sample_id_to_sex and chrom in ("X", "Y"):
        hemi_alleles = [
            allele_list[0]
            for sample_id, allele_list in alleles_by_sample_id.items()
            if sample_id_to_sex.get(sample_id) == "male"
            and sample_id not in partially_called_sample_ids
            and len(allele_list) == 1
        ]
    hemi_allele_statistics = (compute_allele_size_statistics(hemi_alleles, "HemiAllele") if hemi_alleles
                              else {f"HemiAllele{statistic}": "" for statistic in ALLELE_SIZE_STATISTICS})

    return {
        "LocusId": locus_id,
        "Motif": motif,
        "Interval": interval,
        "VC": vc,
        "TRID": trid,
        "AlleleSizeHistogram": allele_histogram,
        "BiallelicHistogram": biallelic_histogram,
        "Mean": f"{np.mean(allele_sizes):.2f}",
        "UniqueAlleleLengths": len(set(allele_sizes)),
        **compute_allele_size_statistics(allele_sizes),
        **short_allele_statistics,
        **hemi_allele_statistics,
    }


"""
Example row in 1kgp metadata TSV file:

SampleId                                                            HG00459
Sex                                                                    male
BiosampleId                                                      SAME125269
Subpopulation                                                           CHS
SubpopulationName                                      Southern Han Chinese
Population                                                              EAS
PopulationName                                          East Asian Ancestry
SubpopulationElasticId                                                  CHS
DataSource                1000 Genomes 30x on GRCh38,1000 Genomes phase ...

Population counts:
   1427 AFR
    535 AMR
    623 EAS
    672 EUR
      1 EUR,AFR
    661 SAS


 2343 female
   2653 male

Input table example row:

trid       1-19175-19184-TCC
motif                    TCC
HG00096                  3,3
HG00097                  3,3
HG00099                  3,3
...


"""


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample-metadata-tsv", default="https://storage.googleapis.com/tandem-repeat-catalog/1kGP_metadata.tsv", help="Sample ancestry metadata TSV file (local path or URL)")
    parser.add_argument("--input-table", default="hprc-lps_2025-12-06/hprc-lps.txt.gz", help="Combine HPRC LPS dataset")
    parser.add_argument("--vcf-trid-metadata-tsv", help="Path to a small TSV.gz produced by str_analysis/extract_trid_metadata_from_TRGT_vcf.py (columns: trid, locus_id, motif, interval, vc). Required to populate the LocusId/Interval/VC output columns and resolve compound TRIDs.")
    parser.add_argument("--no-header", action="store_true", help="If set, assume the first row is data (not a header) and generate synthetic sample names (_s1, _s2, ...)")
    parser.add_argument("--population", choices=["AFR", "AMR", "EAS", "EUR", "SAS"], help="If specified, only process samples from this population")
    parser.add_argument("--sex", choices=["male", "female"], help="If specified, only process samples from this sex")
    parser.add_argument("--stratify-by-population", action="store_true", help="If set, add per-population histogram columns to the output")
    parser.add_argument("--stratify-by-sex", action="store_true", help="If set, add per-sex histogram columns to the output")
    parser.add_argument("--output-format", choices=["TSV", "JSON"], default="TSV", help="Output format (default: TSV)")
    parser.add_argument("-n", "--num-samples", type=int, default=None, help="Number of samples to process")
    parser.add_argument("-l", "--num-loci", type=int, default=None, help="Number of loci to process")
    args = parser.parse_args()

    if args.stratify_by_population and args.population:
        parser.error("--stratify-by-population and --population are mutually exclusive")
    if args.stratify_by_sex and args.sex:
        parser.error("--stratify-by-sex and --sex are mutually exclusive")
    if (args.stratify_by_population or args.stratify_by_sex) and args.no_header:
        parser.error("--stratify-by-population and --stratify-by-sex require a header row with real sample ids")

    if not os.path.isfile(args.input_table):
        parser.error(f"Input file {args.input_table} does not exist")

    if args.vcf_trid_metadata_tsv and not os.path.isfile(args.vcf_trid_metadata_tsv):
        parser.error(f"--vcf-trid-metadata-tsv {args.vcf_trid_metadata_tsv} does not exist")

    fopen = gzip.open if args.input_table.endswith((".gz", ".bgz")) else open

    if args.no_header:
        # Read first line to determine number of columns, then generate synthetic header
        with fopen(args.input_table, "rt") as infile:
            first_line = next(infile).strip().split("\t")
        num_sample_columns = len(first_line) - 2
        header_fields = ["trid", "motif"] + [f"_s{i+1}" for i in range(num_sample_columns)]
        sample_ids_in_input_table = header_fields[2:]
    else:
        with fopen(args.input_table, "rt") as infile:
            header_fields = next(infile).strip().split("\t")
            if header_fields[0:2] != ["trid", "motif"]:
                parser.error(f"Expected header to start with 'trid', 'motif' columns in {args.input_table}. Found: {header_fields}")
        sample_ids_in_input_table = header_fields[2:]
        print(f"Parsed {len(sample_ids_in_input_table):,d} sample ids from {args.input_table}")

    if args.no_header:
        if args.population or args.sex:
            parser.error("--population and --sex filters require a header row with real sample ids and a --sample-metadata-tsv")
        sample_ids_to_include_list = sample_ids_in_input_table
        if args.num_samples is not None and len(sample_ids_to_include_list) > args.num_samples:
            sample_ids_to_include_list = sample_ids_to_include_list[:args.num_samples]
        sample_id_to_strata = {}
        strata_labels = []
        sample_id_to_sex = {}
    else:
        import pandas as pd
        df_metadata = pd.read_table(args.sample_metadata_tsv, dtype={"SampleId": str})
        all_sample_ids = set(df_metadata.SampleId)
        unexpected_sample_ids = set(sample_ids_in_input_table) - all_sample_ids
        if unexpected_sample_ids:
            parser.error(f"{len(unexpected_sample_ids):,d} sample id(s) not found in {args.sample_metadata_tsv}: {', '.join(sorted(unexpected_sample_ids))}")

        df_metadata = df_metadata[df_metadata.SampleId.isin(set(sample_ids_in_input_table))]
        if args.population:
            df_metadata = df_metadata[df_metadata.Population == args.population]
            print(f"Kept {len(df_metadata):,d} samples from population {args.population}")
        if args.sex:
            df_metadata = df_metadata[df_metadata.Sex == args.sex]
            print(f"Kept {len(df_metadata):,d} samples from sex {args.sex}")

        valid_ids = set(df_metadata.SampleId)
        sample_ids_to_include_list = [s for s in sample_ids_in_input_table if s in valid_ids]
        if args.num_samples is not None and len(sample_ids_to_include_list) > args.num_samples:
            sample_ids_to_include_list = sample_ids_to_include_list[:args.num_samples]
            df_metadata = df_metadata[df_metadata.SampleId.isin(set(sample_ids_to_include_list))]

        sample_id_to_sex = dict(zip(df_metadata.SampleId, df_metadata.Sex))

        # Build sample_id -> list of stratum labels. When both stratify flags are
        # set, each sample contributes to its Pop_Sex cell plus the Pop row-marginal
        # (across both sexes) and the Sex column-marginal (across all populations).
        sample_id_to_strata = {}
        strata_labels = []
        if args.stratify_by_population or args.stratify_by_sex:
            df_included = df_metadata[df_metadata.SampleId.isin(set(sample_ids_to_include_list))]
            if args.stratify_by_population and args.stratify_by_sex:
                sample_id_to_strata = {
                    sid: [f"{pop}_{sex}", pop, sex]
                    for sid, pop, sex in zip(df_included.SampleId, df_included.Population, df_included.Sex)
                }
            elif args.stratify_by_population:
                sample_id_to_strata = {sid: [pop] for sid, pop in zip(df_included.SampleId, df_included.Population)}
            else:
                sample_id_to_strata = {sid: [sex] for sid, sex in zip(df_included.SampleId, df_included.Sex)}
            strata_labels = sorted({label for labels in sample_id_to_strata.values() for label in labels})

    sample_ids_to_include = set(sample_ids_to_include_list)

    # Build output header with stratified histogram columns
    output_header = list(HEADER_FIELDS)
    for label in strata_labels:
        output_header.append(f"AlleleSizeHistogram__{label}")
    for label in strata_labels:
        output_header.append(f"BiallelicHistogram__{label}")

    # Build output path
    output_dir = os.path.dirname(args.input_table)
    output_path = os.path.join(output_dir, os.path.basename(args.input_table).replace(".tsv", "").replace(".txt", "").replace(".gz", ""))
    output_path += ".per_locus_and_motif"
    if args.population:
        output_path += f".only_{args.population}"
    if args.sex:
        output_path += f".only_{args.sex}"
    if args.stratify_by_population:
        output_path += ".by_population"
    if args.stratify_by_sex:
        output_path += ".by_sex"
    output_path += f".{len(sample_ids_to_include_list)}_samples"
    if args.output_format == "JSON":
        output_path += ".json.gz"
    else:
        output_path += ".tsv.gz"

    # Build the full (trid, motif) -> chunk map from the small TRID metadata TSV when
    # --vcf-trid-metadata-tsv is given. Each chunk groups all LocusIds genotyped by one
    # VCF record (same interval/vc, differing locus_id).
    vcf_metadata = {}
    multi_record_keys = set()
    if args.vcf_trid_metadata_tsv:
        print(f"Loading TRID metadata from {args.vcf_trid_metadata_tsv}")
        vcf_metadata, multi_record_keys = load_vcf_trid_metadata(args.vcf_trid_metadata_tsv)
        print(f"Loaded {len(vcf_metadata):,d} VCF-record chunks, one per unique (trid, motif) key"
              + (f"; {len(multi_record_keys):,d} of those keys match more than one VCF record"
                 if multi_record_keys else ""))

    # Process-wide uniqueness check for emitted (LocusId, Interval, VC, TRID) tuples. Two VCF
    # records covering the same repeat over the same span differ in TRID, so each gets its own row.
    seen_output_keys = set()

    # Counts of skipped LPS rows, each printed as a summary at the end of the run. An LPS row that
    # is identical to an earlier row with the same (trid, motif), e.g. from the same LPS slice
    # concatenated twice, or from one VCF record listing the same motif twice in MOTIFS, which makes
    # trgt-lps write the row twice.
    num_duplicate_rows_skipped = 0
    # Every row whose (trid, motif) matches more than one VCF record, e.g. a variation cluster
    # sharing a TRID with a repeat it contains, where no row can be attributed to a record.
    num_multi_record_rows_skipped = 0
    # Rows whose (trid, motif) isn't in the TRID metadata at all, e.g. a motif in MOTIFS that no
    # repeat id in the TRID ends with, a gene-named repeat id the known loci catalog doesn't define,
    # or an LPS table and a TRID metadata TSV made from different VCFs.
    num_rows_missing_from_metadata = 0

    # Atomic write: stream into a .tmp path next to the destination so a
    # mid-run exception (malformed cell, end-of-input drain mismatch, etc.)
    # doesn't destroy a previous good output file. os.replace promotes it
    # at the end of the function, after the end-of-processing assertion has
    # passed. A try/finally guarantees the .tmp is removed on any failure
    # path, matching extract_trid_metadata_from_TRGT_vcf.py and the purity/methylation
    # script's pattern.
    tmp_output_path = output_path + ".tmp"
    print(f"Writing data from {len(sample_ids_to_include_list):,d} samples to {output_path}")
    promoted = False
    try:
     with fopen(args.input_table, "rt") as infile, gzip.open(tmp_output_path, "wt") as outfile:
        if not args.no_header:
            next(infile)  # skip header

        if args.output_format == "TSV":
            outfile.write("\t".join(output_header) + "\n")
        else:
            outfile.write("[\n")
            json_first_row = True

        line_count = 0
        rows_written = 0
        for line_number, line in tqdm.tqdm(enumerate(infile), unit=" lines", unit_scale=True):
            fields = line.strip().split("\t")
            if len(fields) < 2:
                continue  # skip blank or malformed lines
            if fields[0] == "trid" and fields[1] == "motif":
                continue  # skip internal header rows in concatenated files

            if args.num_loci is not None and line_count >= args.num_loci:
                break
            line_count += 1

            if len(fields) != len(header_fields):
                raise ValueError(f"Line {line_number + 1} has {len(fields)} fields, expected {len(header_fields)}: {line.strip()[:200]}")

            trid = fields[0]
            motif = fields[1]

            # Resolve the (trid, motif) key against the pre-loaded VCF metadata
            # to determine which LocusIds and which (interval, vc) this LPS row
            # represents. If --vcf-trid-metadata-tsv was not provided, fall back to
            # the legacy single-LocusId / empty Interval&VC behavior.
            if args.vcf_trid_metadata_tsv:
                if (trid, motif) in multi_record_keys:
                    # Several VCF records share this key, so which record this row's values came
                    # from is unknown and no output row can be written for it.
                    num_multi_record_rows_skipped += 1
                    if num_multi_record_rows_skipped <= 10:
                        print(f"WARNING: skipping line #{line_number + 1}: (trid={trid!r}, "
                              f"motif={motif!r}) matches more than one VCF record")
                    continue

                chunk = vcf_metadata.get((trid, motif))
                if chunk is None:
                    # There's no LocusId to attach this row's values to, so skip it. See the summary
                    # warning at the end for the usual causes.
                    num_rows_missing_from_metadata += 1
                    if num_rows_missing_from_metadata <= 10:
                        print(f"WARNING: skipping line #{line_number + 1}: (trid={trid!r}, "
                              f"motif={motif!r}) is not in --vcf-trid-metadata-tsv")
                    continue

                # The first LPS row for a VCF record claims it by replacing the record's
                # (interval, vc, locus_ids) entry with the row's line number and a hash of the line.
                # The record's own fields are only needed this once, so replacing them frees more
                # memory than the claim takes, and memory shrinks as rows are read. A later row with
                # the same key is then either an exact repeat (skipped with a warning) or a different
                # row competing for the same record (an error). Entries never replaced are the
                # records no LPS row claimed, which the drain check below looks for.
                if len(chunk) == 3:
                    interval, vc, chunk_locus_ids = chunk
                    vcf_metadata[(trid, motif)] = (line_number + 1, hash(line.strip()))
                else:
                    claiming_line_number, claiming_line_hash = chunk
                    if hash(line.strip()) != claiming_line_hash:
                        raise ValueError(
                            f"Line #{line_number + 1}: (trid={trid!r}, motif={motif!r}) was already "
                            f"used by line #{claiming_line_number}, and the two rows' values differ. "
                            f"The LPS table has two different rows for one record in "
                            f"--vcf-trid-metadata-tsv, so which one belongs to that record is "
                            f"unknown. This usually means the LPS table was made from a VCF with "
                            f"duplicate TRIDs, and the TRID metadata TSV from a deduplicated copy of "
                            f"it. Regenerate both from the same VCF."
                        )
                    # An exact repeat of the row that already claimed this record, e.g. from
                    # concatenating the same LPS slice twice, carries no new data, so skip it.
                    num_duplicate_rows_skipped += 1
                    if num_duplicate_rows_skipped <= 10:
                        print(f"WARNING: skipping line #{line_number + 1}: it repeats line "
                              f"#{claiming_line_number} for (trid={trid!r}, motif={motif!r}) exactly")
                    continue
            else:
                # Without the TRID metadata TSV the TRID has to double as the LocusId, which only
                # works when it already is one. A compound TRID lists several, and a variation
                # cluster TRID (VC:{chrom}:{start}-{end}, written by
                # data-prep/hprc-lps/rewrite_vc_trids_in_vcf.py) names the cluster rather than
                # any repeat -- writing either into the LocusId column would emit an id that
                # matches no catalog locus.
                if "," in trid or trid.startswith("VC:"):
                    raise ValueError(
                        f"Line #{line_number + 1}: TRID {trid!r} is not a single LocusId and "
                        f"cannot be resolved without --vcf-trid-metadata-tsv"
                    )
                interval = ""
                vc = ""
                chunk_locus_ids = [trid]

            alleles = []
            alleles_by_sample_id = collections.defaultdict(list)
            partially_called_sample_ids = set()
            stratum_alleles = collections.defaultdict(list)
            stratum_alleles_by_sample_id = collections.defaultdict(lambda: collections.defaultdict(list))
            for sample_id, allele_sizes in zip(header_fields[2:], fields[2:]):
                if sample_id not in sample_ids_to_include:
                    continue
                if allele_sizes == ".":
                    continue  # fast path for a whole-sample no-call; the per-allele check below also covers it
                for allele_size in allele_sizes.split(","):
                    # TRGT LPS marks an individual allele it couldn't measure with ".", so a
                    # partially called diploid genotype looks like "8,." and one where neither
                    # allele was measured looks like ".,.". Keep whatever was called and skip
                    # the missing alleles, recording which samples were only partially called so
                    # the genotype-level columns can leave them out.
                    if allele_size == ".":
                        partially_called_sample_ids.add(sample_id)
                        continue
                    try:
                        allele_size = int(allele_size)
                    except ValueError:
                        raise ValueError(f"Expected integer allele size, got {allele_size} in line #{line_number + 1}: {line}")
                    alleles.append(allele_size)
                    alleles_by_sample_id[sample_id].append(allele_size)
                    for stratum in sample_id_to_strata.get(sample_id, ()):
                        stratum_alleles[stratum].append(allele_size)
                        stratum_alleles_by_sample_id[stratum][sample_id].append(allele_size)

            # Emit one output row per LocusId in the chunk. All rows share the
            # same per-sample allele data (computed once from the LPS row) but
            # differ in LocusId. The (LocusId, Interval, VC) tuple must be
            # process-globally unique.
            stratified_columns = {}
            for label in strata_labels:
                allele_histogram, biallelic_histogram = compute_histograms(
                    stratum_alleles.get(label, []),
                    stratum_alleles_by_sample_id.get(label, {}),
                    partially_called_sample_ids,
                )
                stratified_columns[f"AlleleSizeHistogram__{label}"] = allele_histogram
                stratified_columns[f"BiallelicHistogram__{label}"] = biallelic_histogram

            for locus_id in chunk_locus_ids:
                row = compute_row(locus_id, motif, alleles, alleles_by_sample_id, interval=interval, vc=vc, trid=trid,
                                  sample_id_to_sex=sample_id_to_sex,
                                  partially_called_sample_ids=partially_called_sample_ids)
                if row is None:
                    continue
                row.update(stratified_columns)
                key = (row["LocusId"], row["Interval"], row["VC"], row["TRID"])
                if key in seen_output_keys:
                    raise ValueError(
                        f"Line #{line_number + 1}: duplicate output tuple "
                        f"(LocusId={key[0]!r}, Interval={key[1]!r}, VC={key[2]!r}, TRID={key[3]!r})"
                    )
                seen_output_keys.add(key)
                if args.output_format == "JSON":
                    if not json_first_row:
                        outfile.write(",\n")
                    json_first_row = False
                    outfile.write("  " + json.dumps(row, indent=2).replace("\n", "\n  "))
                else:
                    outfile.write("\t".join(str(row[field]) for field in output_header) + "\n")
                rows_written += 1

        if args.output_format == "JSON":
            outfile.write("\n]\n")

     # End-of-processing assertion: every VCF record must have been claimed by an LPS
     # row. An entry still holding (interval, vc, locus_ids) rather than a claiming line number
     # and hash describes a record the LPS table doesn't have, which means the two inputs came
     # from different VCFs.
     #
     # Skip the check when --num-loci is in effect: the main loop intentionally
     # breaks early, so leftover records are expected and not a sign of mismatch.
     if args.vcf_trid_metadata_tsv and args.num_loci is None:
         unclaimed_keys = [key for key, chunk in vcf_metadata.items() if len(chunk) == 3]
         if unclaimed_keys:
             raise ValueError(
                 f"{len(unclaimed_keys):,d} VCF records in --vcf-trid-metadata-tsv were "
                 f"never consumed by an LPS row (e.g. {unclaimed_keys[:3]!r}). The two "
                 f"inputs are out of sync; re-extract --vcf-trid-metadata-tsv from "
                 f"the same VCF the LPS table was generated from."
             )

     # Atomic promote: only if the run succeeded (no exception, drain check passed).
     os.replace(tmp_output_path, output_path)
     promoted = True
    finally:
        # Clean up the .tmp file on any failure path (mid-loop exception,
        # drain-check failure, anything else); the os.replace above only
        # fires when the full run succeeds.
        if not promoted and os.path.exists(tmp_output_path):
            try:
                os.remove(tmp_output_path)
            except OSError:
                pass
    if num_duplicate_rows_skipped:
        print(f"WARNING: skipped {num_duplicate_rows_skipped:,d} LPS rows that exactly repeated an earlier "
              f"row with the same (trid, motif)")
    if num_multi_record_rows_skipped:
        print(f"WARNING: skipped {num_multi_record_rows_skipped:,d} LPS rows for (trid, motif) keys that "
              f"match more than one VCF record. The LPS table doesn't say which record each of its rows "
              f"came from, so those loci are left out of this output")
    if num_rows_missing_from_metadata:
        print(f"WARNING: skipped {num_rows_missing_from_metadata:,d} LPS rows whose (trid, motif) is not in "
              f"--vcf-trid-metadata-tsv. extract_trid_metadata_from_TRGT_vcf.py writes no metadata row "
              f"when a VCF record's MOTIFS field lists a motif that doesn't end any repeat id in its "
              f"TRID, for example an extra motif, or a gene-named id such as TMEM185A_CGCCGT, whose "
              f"locus is then missing from this output. It also happens when the two inputs came "
              f"from different VCFs.")
    print(f"Wrote {rows_written:9,d} rows to {output_path}")

if __name__ == "__main__":
    main()
