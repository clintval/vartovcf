![Banner for vartovcf](https://raw.githubusercontent.com/clintval/vartovcf/main/.github/img/vartovcf_banner.svg)

---

[![Install with bioconda](https://img.shields.io/badge/Install%20with-bioconda-brightgreen.svg)](http://bioconda.github.io/recipes/vartovcf/README.html)
[![Anaconda Version](https://anaconda.org/bioconda/vartovcf/badges/version.svg)](http://bioconda.github.io/recipes/vartovcf/README.html)
[![Build Status](https://github.com/clintval/vartovcf/actions/workflows/rust.yml/badge.svg?branch=main)](https://github.com/clintval/vartovcf/actions/workflows/rust.yml?query=branch%3Amain)
[![Coverage Status](https://coveralls.io/repos/github/clintval/vartovcf/badge.svg?branch=main)](https://coveralls.io/github/clintval/vartovcf?branch=main)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Language](https://img.shields.io/badge/language-rust-dea588.svg)](https://www.rust-lang.org/)

Convert variants from VarDict/VarDictJava into VCF v4.2/v4.3 format.

Install with mamba, conda, or run directly with pixi:

```bash
pixi exec \
    -c conda-forge -c bioconda \
    vartovcf --help
```

## Features

- Output is always coordinate sorted and normalized, and indexed when bgzipped
- Accepts tumor-only and tumor-normal output, see [Tumor-Only](#tumor-only) and [Tumor-Normal](#tumor-normal)
- Applies FILTER labels only when asked, see [Filters](#filters)
- Folds leaked partial alleles back into their MNV, by their reads when given the BAM, see [Leaky MNVs](#leaky-mnvs)
- Writes gVCFs with a record and depth at every position, see [gVCFs](#gvcfs)

## Tumor-Only

Replace the call to `var2vcf_valid.pl` with `vartovcf`:

```bash
vardict-java \
    -b "input.bam" \
    -G "hg38.fa" \
    -N dna00001 \
    -p \
    -c1 -S2 -E3 -g4 -z1 -f0.05 \
    "calling-intervals.bed" \
  | vartovcf \
      --reference "hg38.fa" \
      --sample dna00001 \
      --fix-leaky-mnv \
      --reads "input.bam" \
      --context-3mer \
      --fill-gvcf \
      --fill-gvcf-bed "calling-intervals.bed" \
      --output "dna00001.g.vcf.gz"
```

With VarDict's pileup mode (`-p`) and `--fill-gvcf`, every position of the BED gets a record, so the output is a gVCF.
Leave out `-p`, `--fill-gvcf` and `--fill-gvcf-bed` for a VCF of VarDict's calls only.

## Tumor-Normal

Replace `var2vcf_paired.pl` the same way, naming the normal sample:

```bash
vardict-java \
    -b "tumor.bam|normal.bam" \
    -G "hg38.fa" \
    -N "dna00001|dna00002" \
    -c1 -S2 -E3 -g4 -z1 -f0.05 \
    "calling-intervals.bed" \
  | vartovcf \
      --reference "hg38.fa" \
      --sample dna00001 \
      --normal-sample dna00002 \
      --fix-leaky-mnv \
      --reads "tumor.bam|normal.bam" \
      --output "somatic.vcf.gz"
```

Each record gets INFO `VARDICT_STATUS`, VarDict's label such as `StrongSomatic` or `Germline`, and `TUMOR_NORMAL_FISHER_P`, the one-sided Fisher exact p-value that the allele makes up more of the tumor's reads than the normal's.
FILTER labels test the tumor only, so select somatic calls with these INFO fields:

```bash
bcftools view -f PASS -i 'INFO/VARDICT_STATUS ~ "Somatic" && INFO/TUMOR_NORMAL_FISHER_P < 0.05' "somatic.vcf.gz"
```

> [!WARNING]
> VarDictJava's tumor-normal mode walks a position's alleles from the best supported down and stops at the first that fails its call rules, so it never writes the alleles below that one, about 0.4% of rows.
> A fix is proposed in [joachimwolff/VarDictJava#4](https://github.com/joachimwolff/VarDictJava/pull/4).

## Regions

Run VarDict on regions that do not overlap.
VarDict piles up each region on its own, so a call inside two regions gets a row from each, and vartovcf writes the call once, from the row of the region VarDict wrote first, dropping the others.
Abutting regions are fine, such as the tiles a whole genome is split into for VarDict.
VarDict's `-x` widens each line of the BED by its value on both sides, so with it set, abutting lines overlap.
When VarDict's regions overlap, vartovcf warns and gives the first region that overlaps one before it.

One region can also write a call in more than one row, such as an indel in a repeat that some reads place at one position and others at another.
Then vartovcf writes the row with the most tumor ALT reads, and the ALT reads of the others are not counted.
The run's log gives how many rows were dropped, by whether another region or the same region wrote the call, and with `RUST_LOG=debug` each row dropped within a region.

## Filters

FILTER stays missing (`.`) until a filter option is given.
Then each call gets the labels it fails, or `PASS` when it fails none, while a record with no ALT allele, or whose tumor (or only) sample has no ALT reads, stays missing.

These filter options use the thresholds `var2vcf_valid.pl` applies by default, without the script's extra conditions, such as applying its mapping-quality label `Q10` only below an `AF` of 0.8, and its strand-bias label `Bias` only when VarDict flags the ALT reads, but not the REF reads, as strand biased (`2;1`):

```bash
vartovcf \
    --reference "hg38.fa" \
    --sample dna00001 \
    --filter-near-read-end 8 \
    --filter-low-mean-mapq 10 \
    --filter-homopolymer-indel 13 --filter-homopolymer-indel-max-af 0.275 \
    --filter-tandem-repeat-indel 13 --filter-tandem-repeat-indel-max-af 0.2 \
    --filter-high-mean-mismatches 5.25 \
    --filter-same-read-position 0.35 \
    --filter-strand-bias 0.01 --filter-strand-bias-min-odds-ratio 5 --filter-strand-bias-max-af 0.25 \
    --output "variants.vcf.gz"
```

In pileup mode (`-p`), VarDict keeps every candidate variant call, so add these filter options too:

```bash
    --filter-low-af 0.05 \
    --filter-low-qmean 22.5 \
    --filter-low-hicnt 2 \
    --filter-low-dp 3
```

In pileup mode or not, two more labels mark calls whose support comes from soft clips, see [Recounting an SNV's Reads From Soft Clips](#recounting-an-snvs-reads-from-soft-clips) and [Labelling Long Insertions With Few Reads](#labelling-long-insertions-with-few-reads).
Give `--reads` the BAMs VarDict read, with the `--reads-*` options at the values it ran with, give `--filter-low-hicnt` VarDict's `-r` outside pileup mode, and choose the long-insertion values from your own data:

```bash
    --reads "input.bam" \
    --filter-low-hicnt 2 \
    --filter-foreign-clip-support \
    --filter-low-support-long-insertion 8 \
    --filter-low-support-long-insertion-min-length 50
```

Six of the labels are patterns in the reads:

![The six FILTER labels that are patterns in the reads: NEAR_READ_END, where the ALT base sits near each read's end; SAME_READ_POSITION, where every ALT read has it at one read position; STRAND_BIAS, where only forward reads carry the ALT base; HOMOPOLYMER_INDEL, a read one A short in a long run of A; TANDEM_REPEAT_INDEL, a read one CA unit short in a CA repeat; and HIGH_MEAN_MISMATCHES, where the ALT reads carry other mismatches.](.github/img/filter-signatures.svg)

| Label | Applied when |
|---|---|
| `NEAR_READ_END` | `MEAN_DIST_TO_READ_END` is below the threshold |
| `LOW_MEAN_MAPQ` | `MEAN_MAPQ` is below the threshold |
| `HOMOPOLYMER_INDEL` | An indel or Complex call one base longer or shorter than REF sits in a homopolymer of at least the threshold's copies |
| `TANDEM_REPEAT_INDEL` | An indel or Complex call one unit longer or shorter than REF sits in a 2-6 bp tandem repeat of at least the threshold's copies |
| `HIGH_MEAN_MISMATCHES` | `MEAN_MISMATCHES` is above the threshold |
| `SAME_READ_POSITION` | 2 or more ALT reads all place the variant at one read position, at an `AF` below the threshold |
| `STRAND_BIAS` | `STRAND_BIAS_FISHER_P` is below the threshold |
| `LOW_AF` | `AF` is below the threshold |
| `LOW_QMEAN` | `QMEAN` is below the threshold |
| `LOW_HICNT` | `HICNT` is below the threshold |
| `LOW_DP` | `DP` is below the threshold |
| `FOREIGN_CLIP_SUPPORT` | An SNV with `HICNT` at or above the `LOW_HICNT` threshold, which its reassigned reads could have lifted there, has fewer high-quality ALT reads than that in `--reads`, aligned or in a soft clip that matches the reference past the ALT base |
| `LOW_SUPPORT_LONG_INSERTION` | An insertion, or a Complex call longer than its REF, adding at least the length's bases has fewer high-quality ALT reads than the threshold and at least one REF read, and no read in `--reads`, when given, carries it whole |

#### Recounting an SNV's Reads From Soft Clips

VarDict adds the reads of a soft clip to an SNV when the clip starts at the SNV with its ALT base, is 5 bases or shorter, and its second base matches the reference, however the rest of the clip reads.
A read end that is foreign to the site, such as a chimeric template end, can so lift a one-read SNV over VarDict's `-r` floor.
With `--reads`, `--filter-foreign-clip-support` recounts each SNV's high-quality ALT reads from the BAM, as the reads carrying the ALT base aligned at the site, once VarDict's clipping of mismatches at read ends is replayed, and the reads whose soft clip starts at the site with the ALT base and matches the reference past it, by VarDict's own test.
The floor is the `--filter-low-hicnt` threshold, so a call kept by that label is held to the same count.
Only an SNV whose `HICNT` is at the floor or above, and less than the floor plus the reads VarDict reassigned to it, is recounted: VarDict adds soft clips to an SNV only as reassigned reads, and `REALIGNED_FRAC_OF_DP` bounds their number from above, so an SNV that reached the floor without them is never read.
An SNV that falls short of the floor in the recount is labelled `FOREIGN_CLIP_SUPPORT`; every count stays as VarDict wrote it.
Set the `--reads-*` options to the values VarDict ran with, as for [deciding partials by their reads](#deciding-partials-by-their-reads):

```bash
vartovcf \
    --reference "hg38.fa" \
    --sample dna00001 \
    --reads "input.bam" \
    --reads-base-quality 30 \
    --filter-low-hicnt 2 \
    --filter-foreign-clip-support \
    --output "variants.vcf.gz"
```

The recount reads each soft clip on its own, where VarDict reads the consensus of the clips at a position, and it does not replay VarDict's turning of an indel near a read end into a soft clip, which the recount never counts as support either way.

#### Labelling Long Insertions With Few Reads

With `--filter-low-support-long-insertion` and `--filter-low-support-long-insertion-min-length`, given together, an insertion that adds at least the length's bases with fewer high-quality ALT reads than the threshold, and at least one REF read, is labelled `LOW_SUPPORT_LONG_INSERTION`.
A Complex call whose ALT is longer than its REF counts by the bases it adds, as VarDict writes an insertion beside a changed base.
This is a rule on length and support alone: an aligner soft-clips a read at an insertion too long to open as a gap, VarDict then assembles the insertion from the soft clips at its ends (`VariationRealigner.realignlgins`), and the label marks such a call when few high-quality reads back it.
A pipeline chooses both values from its own data, the length from where its aligner stops writing an insertion operation and the threshold from the support its true insertions reach, so neither has a default.
With `--reads`, a read carrying the call whole, in one insertion operation of its bases or, for a Complex call, by spelling its ALT, exempts it; with a short-read aligner this rarely applies, as such a read is what the assembly from clips lacks.
Every count stays as VarDict wrote it.
This repository's test data has three 60-base copies on clipped reads, one of them beside a changed base, one copy carried whole by two reads, and a 16-base copy:

```bash
vartovcf --reference "tests/reference.fa" --input "tests/calls.low-support-long-insertion.var" --filter-low-support-long-insertion 8 --filter-low-support-long-insertion-min-length 50 --output "calls.vcf.gz"
bcftools query -i 'STRLEN(ALT)-STRLEN(REF)>=50' -f '%POS\t%INFO/TYPE\t%FILTER[\t%AD\t%HICNT]\n' "calls.vcf.gz"
```

```text
1400	Insertion	LOW_SUPPORT_LONG_INSERTION	5,4	4
1700	Insertion	LOW_SUPPORT_LONG_INSERTION	3,2	2
2300	Insertion	PASS	0,4	4
2661	Complex	LOW_SUPPORT_LONG_INSERTION	.,3	3
```

The insertion at 1700 passes once `--reads` shows the two reads carrying it whole, and the one at 2300 is never labelled, as no read there carries the reference.

## Leaky MNVs

VarDict builds a multi-nucleotide variant (MNV) from a read's mismatches that are at most `-X` matching bases apart.
A read that ends inside the MNV, or has a no-call or low-quality base there, counts toward a shorter allele instead, a partial allele of the MNV.
Here reads 3 and 4 each leave a partial allele of the MNV `GG>CA`.
VarDict folds read 4's `G>A` back itself, as it ends at the MNV's last base, but writes read 3's `G>C` as a call of its own:

![A leaky MNV: four reads carry the MNV GG>CA, and reads 3 and 4 have a no-call (N) inside it, so each leaves a partial allele. VarDict folds read 4's partial G>A back itself, as it ends at the MNV's last base, but writes read 3's partial G>C as a call of its own, and --fix-leaky-mnv folds it back into the MNV.](.github/img/leaky-mnv.svg)

With `--fix-leaky-mnv`, each partial allele folds back into its MNV, whose record counts the partial alleles folded in INFO `MNV_PARTIALS` and their reads in FORMAT `MNV_PARTIAL_READS`.

> [!WARNING]
> VarDictJava folds a partial allele ending at the MNV's last base whenever the partial has fewer reads than the MNV, even an SNV of another haplotype, and writes no row for the SNV, so `--fix-leaky-mnv` cannot undo it.

#### Deciding Partials by Their Reads

Give `--fix-leaky-mnv` the BAM VarDict read with `--reads` whenever you can.
Each template of a partial allele, a read and its mate, is then examined at the MNV's changed positions outside the partial allele:

![Deciding a partial allele by its reads: each template of the partial allele G>C is examined at the other changed base of the MNV GG>CA, which has 10 reads. Template 1's mate reads the MNV's A, so read 1 moves to the MNV; template 2's mate reads the reference G, so template 2 is another allele and stays; neither read of template 3 calls the base, so it is unknown, and read 3 moves, as only template 2 of the 12 molecules, the MNV's 10 reads and templates 1 and 2, is another allele's.](.github/img/reads-decision.svg)

A partial allele with reads left keeps only those reads, and FORMAT `MNV_MOVED_READS` counts the reads that moved.
Set these options to the values VarDict ran with:

| Option | VarDict's | Default |
|---|---|---|
| `--reads-base-quality` | `-q` | 22.5 |
| `--reads-min-mapq` | `-Q` | 0 |
| `--reads-exclude-flags` | `-F` | `0x504` |
| `--reads-max-mismatches` | `-m` | 8 |
| `--reads-mnv-gap` | `-X` | 2 |

#### Deciding Partials by Their Count

Without `--reads`, a partial allele folds when it carries the MNV's ALT bases and has few enough reads to be the MNV's leakage at `--leaky-mnv-rate`, 0.05 by default.
At that rate, an MNV folds a 1-read partial allele once the MNV has 2 reads, a 2-read partial allele at 6, and a 10-read partial allele at 101.
A partial allele with too many reads to fold becomes an MNV of its own, and takes in the partial alleles that fit it more closely:

![Deciding a partial allele by its count: the partial allele GG>CA at 1100 with 8 reads folds into the MNV GGGT>CATC with 200 reads, while GG>AT at 1101, with 40 reads, has too many reads to fold and becomes an MNV of its own, taking in G>A at 1101 with 3 reads. Each call is shown over the MNV's 4 bases, with a dot where it has none. A partial allele folds when its reads fall below a line that rises with the MNV's reads, shaded by the chance the MNV leaks that many reads or more at the rate 0.05.](.github/img/count-decision.svg)

Judged by its count alone, a real allele with few reads beside a deep MNV folds too.
The figure's calls are in this repository's test data:

```bash
vartovcf --reference "tests/reference.fa" --input "tests/calls.leaky-mnv.nested.var" --output "calls.vcf.gz"
bcftools query -f '%POS\t%REF\t%ALT[\t%AD]\n' "calls.vcf.gz"
```

```text
1100	GG	CA	.,8
1100	GGGT	CATC	.,200
1101	G	A	196,3
1101	GG	AT	.,40
```

With `--fix-leaky-mnv`, `GG>CA` folds into `GGGT>CATC`, and `G>A` into `GG>AT`:

```bash
vartovcf --reference "tests/reference.fa" --input "tests/calls.leaky-mnv.nested.var" --fix-leaky-mnv --output "folded.vcf.gz"
bcftools query -f '%POS\t%REF\t%ALT\t%MNV_PARTIALS[\t%AD\t%MNV_PARTIAL_READS]\n' "folded.vcf.gz"
```

```text
1100	GGGT	CATC	1	.,208	8
1101	GG	AT	1	.,43	3
```

> [!TIP]
> To estimate your library's rate, run without `--fix-leaky-mnv` and, for MNVs with a few hundred reads, take each partial allele's `AD[1]` over the sum of its `AD[1]` and the MNV's.
> Set the rate at a high quantile of those fractions, such as the 99th.

## gVCFs

In pileup mode (`-p`), VarDict leaves some positions of its regions without a record.
With `--fill-gvcf`, each such position gets a reference-only record.
Here a homozygous deletion and reads that end at 1111 leave four positions to fill:

![Filling a gVCF: reads carry a homozygous 3-base deletion after position 1106 and end by 1111, so --fill-gvcf writes position 1107 as ROWS, where VarDict counted the deletion it wrote at 1106, 1108 and 1109 as SPANNED, inside the deletion, and 1112 as NO_READS, with each position's SITE_DP below. VarDict counts a deletion's reads at its first deleted base, 1107, but writes the deletion at 1106.](.github/img/gvcf-fill.svg)

A filled record's INFO `GVCF_FILL` says where its depth came from:

- `ROWS`: reads VarDict counted there but wrote at another position, as for a deletion
- `SPANNED`: the reads of a deletion, MNV or Complex call spanning the position
- `NO_READS`: no reads

The figure is drawn from this repository's test data:

```bash
vartovcf --reference "tests/reference.fa" --input "tests/calls.fill-gvcf.var" --fill-gvcf --context-3mer --output "calls.g.vcf.gz"
bcftools query -r chr1:1106-1112 -f '%POS\t%REF\t%ALT\t%CONTEXT_3mer\t%GVCF_FILL[\t%AD\t%SITE_DP]\n' "calls.g.vcf.gz"
```

```text
1106	C	.	GCG	.	280	280
1106	CGGA	C	GCG	.	0,280	280
1107	G	.	CGG	ROWS	0	280
1108	G	.	GGA	SPANNED	0	280
1109	A	.	GAC	SPANNED	0	280
1110	C	.	ACC	.	250	250
1111	C	.	CCT	.	240	240
1112	T	.	CTC	NO_READS	0	0
```

With `--fill-gvcf-bed`, the regions of VarDict's BED that no read covers are filled too.
Run VarDict with `-z1` so it reads the BED's starts as 0-based, and set `--fill-gvcf-bed-extend` to VarDict's `-x`; a mismatched region fails the run, naming the options that would match it.
Each fill is placed where VarDict counted its rows' reads, so VarDict must run without `-3`, which writes indels at their 3′-most position instead.

## Site Depth

Every record carries FORMAT `SITE_DP`, the depth at its POS: the reads VarDict counted there as REF or any allele, plus those of deletions, MNVs and Complex calls spanning it.
Every record at a position has the same `SITE_DP`, so `uniq` leaves one line per position.
Site depth is complete only for pileup (`-p`) output.
Unlike `DP`, `SITE_DP` never counts the `N` bases VarDict's `-K` adds.

With `--context-3mer`, every record gets INFO `CONTEXT_3mer`, the reference bases at POS-1, POS and POS+1, which the two 3-mer recipes below need.
Take depths from the whole file, before leaving out any record.

Write the depth at each position:

```bash
bcftools query -f '%CHROM\t%POS[\t%SITE_DP]\n' "calls.g.vcf.gz" | uniq
```

Sum the depth over every position:

```bash
bcftools query -f '%CHROM\t%POS[\t%SITE_DP]\n' "calls.g.vcf.gz" | uniq | awk '{n += $3} END {print n}'
```

Sum the depth by reference 3-mer, the denominators of a mutation spectrum:

```bash
bcftools query -f '%CHROM\t%POS\t%CONTEXT_3mer[\t%SITE_DP]\n' "calls.g.vcf.gz" | uniq | awk '{n[$3] += $4} END {for (c in n) print c, n[c]}'
```

List the mutations with their reference 3-mer and ALT reads:

```bash
bcftools query -i 'ALT!="."' -f '%CHROM\t%POS\t%REF\t%ALT\t%CONTEXT_3mer[\t%AD{1}]\n' "calls.g.vcf.gz"
```

## Allele Frequency

FORMAT `AF` is `AD[1]` over `DP`, except when VarDict ran with `-K`, which adds `N` calls to `DP`.
Every record then carries FORMAT `DP_N`, the `N` calls counted where VarDict counted its row, and `AF` is `AD[1]` over `DP` minus `DP_N`, never below `AD[1]`, so it matches a run without `-K` wherever VarDict's rows account for every other read.
`DP` keeps VarDict's count, and `GT` and the FILTER labels held to an `AF` follow `AF`.
Where VarDict's rows do not account for `DP`, as where it counted an insertion, a Complex call other than an MNV or a symbolic allele or a call spans the position, `DP_N` is missing and `AF` stays `AD[1]` over `DP`, as VarDict's counts there differ from `DP` by more than `N` calls.

vartovcf finds `-K` in VarDict's pileup (`-p`) output: at a position whose only row is reference-only, with no deletion, MNV or Complex call spanning it, `DP` exceeds the REF reads only by `N` calls.
Without `-K`, or without pileup output, `DP_N` is missing (`.`), never 0, as nothing was measured.

## HTSJDK Tools

On MNVs and other Complex calls, `AD[0]` is missing (`.`), as VarDict also counts reads carrying part of the ALT as REF there.
This is valid VCF, but HTSJDK, and so fgbio, GATK and Picard, drops a sample's whole `AD` when any of its values is `.`.
Before such a tool, fill `AD[0]` with `AF`'s denominator, `AD[1]` over `AF` rounded, or `DP` when `AF` is 0, minus `AD[1]`, at least 0, so `AD[1]` over the sum of `AD` is still `AF`:

```bash
bcftools view "calls.vcf.gz" \
  | awk 'BEGIN{FS=OFS="\t"} !/^#/{a=d=f=0; n=split($9,k,":"); for(i=1;i<=n;i++){if(k[i]=="AD")a=i; if(k[i]=="DP")d=i; if(k[i]=="AF")f=i} for(s=10;s<=NF;s++){m=split($s,v,":"); if(a && v[a]~/^\.,/){x=substr(v[a],3); t=(f && v[f]>0 ? int(x/v[f]+0.5) : v[d]); r=t-x; v[a]=(r>0?r:0) substr(v[a],2); $s=v[1]; for(i=2;i<=m;i++)$s=$s":"v[i]}}} 1' \
  | bcftools view -Oz -W -o "calls.htsjdk.vcf.gz"
```

## MutSeqR

[MutSeqR](https://github.com/EHSRB-BSRSE-Bioinformatics/MutSeqR) 1.1.1 and later read a tumor-only gVCF directly, taking `SITE_DP` as each record's `total_depth`.
Make the gVCF as in [Tumor-Only](#tumor-only):

- Pileup mode (`-p`) with `--fill-gvcf` and `--fill-gvcf-bed` gives every position of the BED a record, so a mutation frequency counts the depth at every position, not only where VarDict made a call.
- With `--context-3mer`, MutSeqR takes each record's `context` from `CONTEXT_3mer`, so a mutation spectrum needs no BSgenome.
- With the labels of [Filters](#filters), such as `FOREIGN_CLIP_SUPPORT` and `LOW_SUPPORT_LONG_INSERTION`, MutSeqR keeps each record's FILTER in its `filter` column, and `filter_mut()` leaves the labelled calls out of a mutation frequency, also where a call carries other labels.

```r
BiocManager::install("EHSRB-BSRSE-Bioinformatics/MutSeqR")

library(MutSeqR)

mutations <- import_vcf_data("dna00001.g.vcf.gz")
mutations <- filter_mut(
  mutations,
  custom_filter_col = "filter",
  custom_filter_val = c("FOREIGN_CLIP_SUPPORT", "LOW_SUPPORT_LONG_INSERTION")
)
mf <- calculate_mf(mutations, subtype_resolution = "base_96")
```

## Development and Testing

See the [contributing guide](./CONTRIBUTING.md) for more information.
