"""Functions for allele-selective accessibility at LCL cCREs and cCRE pairs."""

import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
from scipy.stats import fisher_exact

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "CRE_co-accessibility_FIRE"))
from LCL_coaccess_cres import CELLS, ROOT
from count_and_test_pairs import bh, count_pairs
import fiber_regions as fr
from fiber_regions import BEDTOOLS, CHROMS

BCFTOOLS = "/project/spott/cshan/envs/bedtools/bin/bcftools"
PHASED_METATABLE = "/project/spott/1_Shared_projects/LCL_Fiber_seq/Data/LCL_sample_metatable_merged_phased_27samples.csv"
AUTOSOMES = [c for c in CHROMS if c not in ("chrX", "chrY")]
FDR = 0.05
MIN_READS = 10  # REF and ALT reads per donor/unit, before testing or pooling

#################################################
# find overlaps in 2 bed files
#################################################
# Find every overlapping pair of intervals in two DataFrames using BED coordinates.
# The first three columns must be chromosome, 0-based start, and exclusive end.
# Return both rows with a_/b_ column prefixes; values parsed from bedtools are strings.
# Temporary BED files are deleted automatically, and a failed bedtools command raises an error.
def bedtools_overlaps(a, b):
    """bedtools intersect -wa -wb of two BED-like frames (first 3 columns = chrom, start, end)."""
    with tempfile.TemporaryDirectory(prefix="allele_specific-") as tmp:
        a_bed, b_bed = Path(tmp) / "a.bed", Path(tmp) / "b.bed"
        a.to_csv(a_bed, sep="\t", header=False, index=False)
        b.to_csv(b_bed, sep="\t", header=False, index=False)
        out = subprocess.run([BEDTOOLS, "intersect", "-a", str(a_bed), "-b", str(b_bed), "-wa", "-wb"],
                             check=True, capture_output=True, text=True).stdout
    cols = [f"a_{c}" for c in a.columns] + [f"b_{c}" for c in b.columns]
    if not out:
        return pd.DataFrame(columns=cols)
    rows = [line.split("\t") for line in out.rstrip("\n").split("\n")]
    return pd.DataFrame(rows, columns=cols)

#################################################
# heterozygous SNVs inside cCREs and the variant used per cCRE / pair
#################################################

# find the heterozygous SNVs of one sample that sit inside cCRE -> read genotype from VCF with bcftools, 
# then uses bedtools to link each SNV to its CRE

# Extract this donor’s PASS, heterozygous, biallelic SNVs from the multi-sample VCF.
# Subset the donor before testing heterozygosity so another donor’s genotype cannot qualify a site.
# Intersect the SNVs with cCREs and return one row per variant/cCRE overlap.

def focal_vcf_genotype(vcf, cell_line, chrom, pos, ref, alt):
    """Call an exact PASS biallelic SNV from donor GT, independent of read counts.

    Missing, filtered, non-SNV and allele-mismatched records are uncalled.
    Phased and unphased diploid GTs use the same heterozygosity rule as het_snvs.
    File/index errors and absent donor columns fail rather than falling back to reads.
    """
    if len(ref) != 1 or len(alt) != 1 or ref == alt:
        return "uncalled"
    with pysam.VariantFile(vcf) as variants:
        if cell_line not in variants.header.samples:
            raise ValueError(f"Donor {cell_line} is absent from VCF {vcf}")
        calls = set()
        for record in variants.fetch(chrom, int(pos) - 1, int(pos)):
            if (record.pos != int(pos) or record.ref != ref or record.alts != (alt,)
                    or "PASS" not in record.filter):
                continue
            gt = record.samples[cell_line].get("GT")
            calls.add({(0, 0): "hom_ref", (1, 1): "hom_alt",
                       (0, 1): "het", (1, 0): "het"}.get(gt, "uncalled"))
        if len(calls) > 1:
            raise ValueError(f"Conflicting GTs for {cell_line} at {chrom}:{pos}:{ref}:{alt}")
        return next(iter(calls), "uncalled")


def het_snvs(vcf, cell_line, cres):
    """PASS heterozygous biallelic SNVs of one sample that fall inside a cCRE.

    The VCFs hold all 120 YRI samples, and bcftools evaluates -i before -s, so the sample is
    subset first and then filtered (the paper's filter: -f PASS -i 'GT="HET"').
    """
    with tempfile.TemporaryDirectory(prefix="allele_specific-") as tmp:
        regions = Path(tmp) / "cres.bed"  # .bed suffix: bcftools reads it as 0-based
        cres[["chrom", "start", "end"]].to_csv(regions, sep="\t", header=False, index=False)
        # subset = keep regions inside the CRE, and the sample's genotype column, keep only sites has pass filter
        subset = subprocess.Popen([BCFTOOLS, "view", "-R", str(regions), "-s", cell_line, "-f", "PASS", "-Ou", vcf],
                                  stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
        # het (from subset piple) = keep sites where the remaining sample is heterozygous, keep SNPs and ref vs alt allele
        het = subprocess.Popen([BCFTOOLS, "view", "-i", 'GT="HET"', "-v", "snps", "-m2", "-M2", "-Ou"],
                               stdin=subset.stdout, stdout=subprocess.PIPE)
        subset.stdout.close()
        # print chrom, pos, ref, alt, one line per site
        query = subprocess.run([BCFTOOLS, "query", "-f", "%CHROM\t%POS\t%REF\t%ALT\n"],
                               stdin=het.stdout, capture_output=True, text=True, check=True)
        het.stdout.close()
        if het.wait() or subset.wait():
            raise RuntimeError(f"bcftools failed on {vcf}")
    rows = [line.split("\t") for line in query.stdout.splitlines()]
    # Converts pos to an integer and builds variant_id as chrom:pos:ref:alt
    snvs = pd.DataFrame(rows, columns=["chrom", "pos", "ref", "alt"]).drop_duplicates()
    if snvs.empty:
        return pd.DataFrame(columns=["CRE_ID", "variant_id", "chrom", "pos", "ref", "alt"])
      
    snvs["pos"] = snvs.pos.astype(int)
    snvs["variant_id"] = snvs.chrom + ":" + snvs.pos.astype(str) + ":" + snvs.ref + ":" + snvs.alt
    hits = bedtools_overlaps(snvs.assign(start=snvs.pos - 1)[["chrom", "start", "pos", "variant_id"]],
                             cres[["chrom", "start", "end", "CRE_ID"]])
    hits = pd.DataFrame({"variant_id": hits.a_variant_id, "CRE_ID": hits.b_CRE_ID})
    return hits.merge(snvs, on="variant_id")[["CRE_ID", "variant_id", "chrom", "pos", "ref", "alt"]]

#################################################
# picks one anchor SNV per cCRE, the het SNV shared by the most samples
#################################################

# Choose one common anchor SNP per cCRE for REF/ALT comparisons across samples.
# Rank by number of heterozygous samples, then distance to the cCRE centre, then variant ID.
# Retain the supporting sample count and semicolon-separated sample names for later filtering.
# cCREs with no candidate heterozygous SNP do not appear in the result.
def choose_cre_variants(het, cres):
    """Per cCRE, the het SNV shared by the most samples; ties go to the SNV nearest the cCRE centre."""
    counts = het.groupby(["CRE_ID", "variant_id", "chrom", "pos", "ref", "alt"], sort=False).sample_name.agg(
        n_het_samples="nunique", het_samples=lambda s: ";".join(sorted(set(s)))).reset_index()
    centre = cres.set_index("CRE_ID")[["start", "end"]].mean(axis=1)
    counts["dist_to_centre"] = (counts.pos - 0.5 - counts.CRE_ID.map(centre)).abs()
    counts = counts.sort_values(["CRE_ID", "n_het_samples", "dist_to_centre", "variant_id"],
                                ascending=[True, False, True, True])
    return counts.drop_duplicates("CRE_ID").reset_index(drop=True)

#################################################
# picks one anchor SNV for each cCRE pair, taken from whichever of the two cCREs has the better anchor
#################################################

# Choose one anchor SNP for each cCRE pair from the selected SNPs of its two members.
# Prefer the SNP heterozygous in more samples, then closer to its own cCRE centre;
# a remaining tie selects CRE1. variant_cre records which member supplied the SNP.
# A pair can qualify with a SNP in just one member; pairs with neither are omitted.

def choose_pair_variants(pairs, cre_variants):
    """Per pair, the same rule over the het SNVs of CRE1 and CRE2: the better of the two cCRE
    choices (most het samples, then nearest its cCRE centre, then CRE1)."""
    choice = cre_variants.set_index("CRE_ID")
    sides = []
    for side in ("CRE1", "CRE2"):
        s = pairs[["CRE_pair", "CRE1", "CRE2", "chrom"]].join(choice.drop(columns="chrom"), on=side, how="inner")
        sides.append(s.assign(variant_cre=side))
    both = pd.concat(sides).sort_values(["CRE_pair", "n_het_samples", "dist_to_centre", "variant_cre"],
                                        ascending=[True, False, True, True])
    return both.drop_duplicates("CRE_pair").reset_index(drop=True)

#################################################
# REF or ALT label of each read at each anchor SNP, by HiPhase read-level phasing
#################################################

# The same rule as lcl_focal_allele_reads() (haplotype_phasing/LCL_phasing.r), which labels the reads of the
# R molecule figures (pair_genotype_calls()):
# 1. find the one phase block of this sample (blocks.tsv) that holds the SNP; none or several -> no read is labelled
# 2. the donor's VCF GT at the SNP must be phased 0|1 or 1|0 with that block as its PS
# 3. a read with exactly one haplotag in that block (read-level-phasing.tsv) gets the allele of its haplotype
# The base the read carries at the SNP is not used.

def phasing_tables(sample):
    """This sample's HiPhase phase blocks and read haplotags (its own cell line only), read once per sample."""
    directory = Path(sample.phasing_dir)
    blocks = pd.read_csv(directory / "blocks.tsv", sep="\t", dtype=str,
                         usecols=["sample_name", "chrom", "phase_block_id", "start", "end"])
    blocks = blocks[blocks.sample_name == sample.cell_line].drop(columns="sample_name")
    blocks[["start", "end"]] = blocks[["start", "end"]].astype(int)
    tags = pd.read_csv(directory / "read-level-phasing.tsv", sep="\t", dtype=str,
                       usecols=["sample_name", "chrom", "phase_block_id", "read_name", "haplotag"])
    tags = tags[tags.sample_name == sample.cell_line].drop(columns="sample_name").drop_duplicates()
    if not tags.haplotag.isin(["1", "2"]).all():
        raise ValueError(f"{sample.sample_name}: haplotags other than 1 and 2 in read-level-phasing.tsv")
    return blocks, tags


def read_alleles(sample, chrom, variants, blocks, tags):
    """{variant_id: {read_name: "ref" | "alt"}} of one chromosome by HiPhase haplotag (rule above)."""
    blocks = blocks[blocks.chrom == chrom]
    tags = {ps: g for ps, g in tags[tags.chrom == chrom].groupby("phase_block_id", sort=False)}
    single = {}  # phase block -> reads with exactly one haplotag in it
    calls = {}
    with pysam.VariantFile(sample.phased_vcf_file) as vcf:
        for v in variants.itertuples(index=False):
            calls[v.variant_id] = {}
            block = blocks.loc[(blocks.start <= v.pos) & (blocks.end >= v.pos),
                               ["phase_block_id", "start", "end"]].drop_duplicates()
            if len(block) != 1:
                continue
            ps = block.phase_block_id.iloc[0]
            gts = set()
            for record in vcf.fetch(chrom, v.pos - 1, v.pos):
                call = record.samples[sample.cell_line]
                if (record.pos == v.pos and record.ref == v.ref and record.alts == (v.alt,) and call.phased
                        and str(call.get("PS")) == ps and call.get("GT") in ((0, 1), (1, 0))):
                    gts.add(call.get("GT"))
            if len(gts) != 1 or ps not in tags:
                continue
            gt = gts.pop()
            if ps not in single:
                t = tags[ps].drop_duplicates(["read_name", "haplotag"])
                single[ps] = t[~t.read_name.duplicated(keep=False)]
            reads = single[ps]
            calls[v.variant_id] = {r: "ref" if gt[int(h) - 1] == 0 else "alt"
                                   for r, h in zip(reads.read_name, reads.haplotag)}
    return calls

######################################
# counts, for each unit, how many REF and ALT reads are open vs closed
######################################


# CRE level:	One cCRE +	 CRE_ID	+ reads covering that cCRE	reads on which it is FIRE-accessible
# Pair level:	One cCRE pair	+ CRE_pair +	reads spanning both cCREs	reads on which both cCREs are accessible

# Build the REF/ALT by open/closed 2x2 counts for each supplied cCRE or cCRE pair


# Output:
# unit	CRE_ID or CRE_pair.
# variant_id	The anchor SNV used to split the reads.
# ref_open, ref_closed	REF-carrying reads that are open / not open
# alt_open, alt_closed	ALT-carrying reads that are open / not open

def allele_counts(units, calls):
    """ref_open, ref_closed, alt_open, alt_closed per unit.

    units: (unit_id, variant_id, reads, open_reads). For a cCRE, reads = reads covering it and
    open = FIRE-accessible; for a pair, reads = reads spanning both and open = both accessible.
    Reads are labelled REF or ALT by their HiPhase haplotag at the unit's SNV (read_alleles()).
    """
    rows = []
    for unit, variant, reads, open_reads in units:
        alleles = calls[variant]
        counts = [0, 0, 0, 0]
        for r in reads:
            allele = alleles.get(r)
            if allele is not None:
                counts[2 * (allele == "alt") + (r not in open_reads)] += 1
        rows.append((unit, variant, *counts))
    return pd.DataFrame(rows, columns=["unit", "variant_id", "ref_open", "ref_closed", "alt_open", "alt_closed"])

#################################################
# Fisher test + BH
#################################################

# 1. REF vs ALT within each donor, for a cCRE or a pair: allele_counts() supplies the cells.
# 2. REF vs ALT pooled across donors: pooled_alleles() sums the eligible donor cells.
# Both analyses require >= MIN_READS REF and ALT reads per donor/unit before testing or pooling.

def fisher_bh(table, cols, group=None, testable=None):
    """Two-sided Fisher on [[c0, c1], [c2, c3]] plus BH within each group
    """
    counts = table[cols].to_numpy(dtype=np.int64)
    unique, inverse = np.unique(counts, axis=0, return_inverse=True)
    p = np.array([fisher_exact([[a, b], [c, d]], alternative="two-sided").pvalue for a, b, c, d in unique])
    table = table.assign(p_value=p[inverse.ravel()] if len(unique) else np.empty(0))
    if testable is not None:
        table.loc[~np.asarray(testable), "p_value"] = np.nan


    def adjust(s):
        out = pd.Series(np.nan, index=s.index)
        ok = s.notna()
        out[ok] = bh(s[ok])
        return out
    table["p_adjust"] = table.p_value.groupby(table[group] if group else np.zeros(len(table))).transform(adjust)
  
    return table

#################################################
# lable fisher test result
#################################################

# Positive means group 1 is more open
# not significant results get ns

def call_status(diff, p_adjust, positive, negative):
    """positive/negative label by the sign of diff when p_adjust <= FDR, otherwise ns."""
    return np.where(p_adjust <= FDR, np.where(diff > 0, positive, negative), "ns")

#################################################
# build the manifest directly from the 27 phased samples
#################################################

# 1. Read the phased sheet, requiring exactly 27 distinct, nonempty sample identifiers
# 2. Reject another cohort or mismatched donor/phasing paths instead of silently dropping samples
# 3. Derive the FIRE and upstream per-sample paths used by the counting 

def phased_samples(sample_metatable=PHASED_METATABLE, root=ROOT):
    """Validated 27-sample allele-specific co-access manifest; independent of the 31-sample manifest loader."""
    samples = pd.read_csv(sample_metatable, dtype=str, keep_default_na=False)
    required = ["sample_name", "cell_line", "fire_dir", "phasing_dir", "phased_vcf_file"]
    if not set(required).issubset(samples.columns):
        raise ValueError(f"Phased sample CSV requires {required}")
    if len(samples) != 27 or samples.sample_name.nunique() != 27 or samples[required].eq("").any().any():
        raise ValueError("Allele-specific co-access requires exactly 27 unique phased samples with complete paths")
    canonical = pd.read_csv(PHASED_METATABLE, dtype=str, keep_default_na=False)
    if set(samples.sample_name) != set(canonical.sample_name):
        raise ValueError("Allele-specific co-access sample names must match the canonical 27 phased samples")
    expected = canonical.set_index("sample_name").loc[samples.sample_name, required[1:]]
    if not np.array_equal(samples[required[1:]].to_numpy(), expected.to_numpy()):
        raise ValueError("Allele-specific co-access donor and phasing paths must match the phased sheet")
    return fr.add_lcl_fire_paths(samples, root)
