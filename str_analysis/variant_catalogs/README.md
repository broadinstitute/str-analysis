This folder contains catalogs of known disease-associated TR loci in a format that can be used with [ExpansionHunter](https://github.com/Illumina/ExpansionHunter) or [TRGT](https://github.com/PacificBiosciences/trgt).
The catalogs also include loci that are not currently considered causal for any Mendelian disease, but that were historically listed as candidate disease loci and so were often included in publications that cataloged disease-associated STRs. These loci have an empty `Diseases` list. The GRCh38 and CHM13 catalogs include 7 such loci (BCLAF3, C11ORF80, CSNK1E, DMD, FRA10AC1, NOTCH2NLA, TMEM185A), while the GRCh37 catalogs include 5 of them (BCLAF3, C11ORF80, CSNK1E, DMD, FRA10AC1). NOTCH2NLA and TMEM185A are left out of the GRCh37 catalogs because they don't lift over cleanly from GRCh38: NOTCH2NLA maps onto the same GRCh37 bases as NOTCH2NLC, and part of the TMEM185A repeat is missing from GRCh37.

**TRGT catalogs:**

There are two versions of the TRGT catalog, each for GRCh38 and CHM13: one with, and one without adjacent repeats (such as the CCG repeat next to the main CAG repeat at the HTT locus). 

TRGT doesn't support ambiguity codes other than `N` in motifs, so where the ExpansionHunter catalogs have motifs like `TTTYA`, the TRGT catalogs have the reference motif (`TTTTA`), and at `RFC1` they list the known motifs instead of `AARRG`.


**ExpansionHunter catalogs:**

There are five versions of the ExpansionHunter catalog: for GRCh38 and GRCh37, with and without off-target regions, and for CHM13 (T2T-CHM13v2.0, also called hs1) without off-target regions.

The CHM13 catalogs have the same loci, motifs and locus structures as the GRCh38 catalogs. Their coordinates were lifted over from GRCh38 the same way as in the [TRExplorer catalog](https://github.com/broadinstitute/trexplorer-catalog), and then adjusted at these loci:
* `CNBP`, `FAM193B`, `FGF14` and `LRP12` - the boundaries were moved by 1 to 5 bases so that each repeat consists of whole copies of its motif
* the 2nd `RAI1` definition - the start was moved by 5 bases to the end of the interruption in the repeat, which is where it starts in GRCh38
* `NOTCH2NLA`, `NOTCH2NLC`, `TMEM185A` and `XYLT1` - these don't lift over cleanly, so they were located by aligning the sequence around them
* `XYLT1` - the CHM13 catalogs use the GCC repeat that expands (16 copies in CHM13). GRCh38 is missing this repeat, so the GRCh38 catalogs use the short GCC repeat just upstream of it (5 copies in GRCh38). Repeat counts at this locus therefore can't be compared between GRCh38 and CHM13.

[ExpansionHunter docs](https://github.com/Illumina/ExpansionHunter/blob/master/docs/04_VariantCatalogFiles.md) describe the `LocusId`, `LocusStructure`, `ReferenceRegion`, `VariantType`, `VariantId` and `OfftargetRegions` fields in more detail. 
These fields modify ExpansionHunter behavior for each locus. 

The catalogs without off-target regions set `"DiscoverOfftargetRegions": true` at each disease-associated locus whose smallest pathogenic allele (`PathogenicMin` × motif length) is at least 90 bp. At a locus with several repeats, the field is a list with one `true` or `false` per repeat, `true` for the repeat at `MainReferenceRegion`. With this flag, [bw2/ExpansionHunter](https://github.com/bw2/ExpansionHunter) finds off-target regions for each sample and adds a second genotype (`GenotypeWithOfftargetReads`) alongside the regular `Genotype`. Other ExpansionHunter versions ignore the field. 

ExpansionHunter ignores extra fields in the locus definition, so I added reference information to the catalog in the fields listed below:

* `Gene` - the name of the gene that contains the STR locus  
* `GeneId` - the Ensembl ESNG gene id
* `GeneRegion` - what part of the gene contains the STR locus 
* `DiscoveryYear` - year when the disease association was first established [source: [Depienne 2021](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8205997/)]
* `DiscoveryMethod` - how the disease association was originally discovered [source: [Depienne 2021](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8205997/)]. 
    * `cl` is `cloning` 
    * `CGA` is `candidate gene analysis`
    * `ExScr` is `expansion screening`
    * `L` is `linkage`
    * `RED` is `repeat expansion detection`
    * `WGS` is `whole-genome sequencing`
    * `LRS` is `long-read sequencing`
    * `GWAS` is `genome-wide association study`
* `Diseases` - list of 1 or more diseases associated with this locus
  * `Symbol` - disease symbol (ie. `DM1`)
  * `Name` - disease name (ie. `Myotonic dystrophy 1`)
  * `Inheritance` - the inheritance mode(s) of the disease(s) associated with this locus
    * `AR` is `autosomal recessive`
    * `AD` is `autosomal dominant`
    * `XR` is `x-linked recessive`
    * `XD` is `x-linked dominant`
  * `OMIM` - OMIM phenotype MIM number of the disease (ie. [`160900`](https://omim.org/entry/160900?search=160900&highlight=160900))
  * `NormalMin` - the minimum number of repeats in the normal range. Only specified for loci where repeat counts below the normal range are also pathogenic (ie. `PRE-MIR7-2`)
  * `NormalMax` - the maximum number of repeats at this locus that do not lead to a disease phenotype in the individual harboring this number of repeats
  * `PathogenicMin` - the smallest number of repeats that lead to fully-penetrant disease. This threshold is based on sources such as [[Depienne 2021](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8205997/)], [STRipy](https://stripy.org/database), [OMIM](https://www.omim.org/), and [GeneReviews](https://www.ncbi.nlm.nih.gov/books/NBK1116/). These thresholds should be considered approximate and subject to revision. 
  * `PathogenicMax` - the largest number of repeats that is pathogenic. Only specified for loci where contractions rather than expansions are pathogenic (ie. `PRE-MIR7-2`)
  * `IntermediateRange` - some of the disease-associated STR loci also have an intermediate range below the pathogenic threshold that is associated with milder disease or reduced penetrance. These ranges should be considered approximate and subject to revision. 
  * `Note` - any additional notes about this disease association
* `RepeatUnit` - the main repeat motif 
* `Inheritance` - the inheritance mode(s) of the disease(s) associated with this locus, using the same codes as `Diseases` > `Inheritance`. Not specified for some loci, including those with an empty `Diseases` list
* `PathogenicMotifs` - for loci such as RFC1 or DAB1 at which the reference genome motif is not the same as the pathogenic motif, this field reports the subset of  motif(s) that are known to be pathogenic when expanded
* `BenignMotifs` - for the same loci as `PathogenicMotifs`, this field reports the motif(s) that are known to be benign when expanded
* `TRExplorerV1`, `TRExplorerV2` - (GRCh38 catalogs only) the id of this locus in versions 1 and 2 of the TRExplorer catalog, in `chrom-start-end-motif` format with 0-based start coordinates
* `MainReferenceRegion` - some loci have adjacent repeat regions specified to improve genotyping accuracy. For example, the FXN locus definition includes an adjacent poly-A repeat. The MainReferenceRegion field provides the reference coordinates of the main disease-associated region. 

These variant catalogs were used to generate the [gnomAD STR callset](https://gnomad.broadinstitute.org/short-tandem-repeats?dataset=gnomad_r3)
described in more detail in this [blog post](https://gnomad.broadinstitute.org/news/2022-01-the-addition-of-short-tandem-repeat-calls-to-gnomad/).
