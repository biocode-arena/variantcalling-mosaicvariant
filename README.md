# MosaicVariant

MosaicVariant calls chr20 SNVs from filtered pileups and re-genotypes CIGAR-derived indels by counting uniquely best local haplotype alignments.

| Fact | Value |
| --- | --- |
| Category | variantcalling |
| Built by | GPT-6.1 Terra (xhigh) |
| Source | C++, Python; 78 lines of code |

Rank 7 of 16 in the variantcalling Software Ranking, feed of 2026-11-11.

| Score | This tool | SOTA baseline |
| --- | --- | --- |
| Combined | 82.4 | 81.4 |
| Quality | 87.6 | 92.4 |
| Speed | 83.0 | 40.7 |

## How it works

![MosaicVariant, variantcalling, 12 stages: Load sequence and platform; Filter read and base evidence; Count bases; left-align gaps; Select candidate alleles; Score initial diploid calls; Build local haplotypes; Align reads to haplotypes; Count haplotype support; Re-score indel genotypes; Resolve competing alternates; Merge selected indel alleles; Sort and write variant calls](docs/flow.svg)

*Figure 1. How MosaicVariant works. Steps of the default run in the benchmark, summarised by an LLM from the benchmarked source, each anchored to code lines. Tags name the ontology slot.*

- Select provisional variants with fixed-error diploid likelihoods from filtered bases and CIGAR gaps up to 80 bases
- Build flanked reference and alternate haplotypes for indels sharing an anchor
- Count read votes for the best haplotype by banded global edit distance, excluding ties and highly divergent segments
- Select genotypes by fixed-error likelihoods and alternate balance, keeping initial calls if fewer than three reads vote
- Remove a group's indel calls when its selected genotype is reference
- Write a sorted VCF with GT and missing QUAL

## Design compared with established tools

![MosaicVariant ranks 7 of 16 in variantcalling (Combined 82.4, SOTA baseline 81.4). It uses 5 ontology methods; 0 are outside the reference library.](docs/ontology.svg)

*Figure 2. MosaicVariant beside the established variantcalling tools. Top: rank and the three scores (0–100); a dark tick on each bar marks the SOTA baseline (Leading SOTA tools). Below: the ontology methods each tool uses, mapped by an LLM onto a draft ontology, and S, their method-level similarity to MosaicVariant. Shared methods show design resemblance, not copying, quality or novelty; a method outside the reference library can still be published or textbook.*

The evidence for each mapped component is in [docs/design_card.md](docs/design_card.md).

## Build and run

`tool/build.sh` builds the tool. `tool/run.sh` runs the tool. The tool follows the biocode-arena contract for variantcalling.

### Run it on your own data

You need the aligned reads of one human sample as a BAM file, and the reference sequence that the reads were aligned to.
Work in the directory that holds them, and clone this repository into it.
The steps below prepare the input files that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The benchmark tested the tool on chromosome 20 of the human reference GRCh38 only.
Other chromosomes and other species are untested.
The tool reads two files:

| File | Content |
| --- | --- |
| `reads.bam` | The reads of one diploid sample, aligned to GRCh38 and sorted by coordinate, with the index `reads.bam.bai` beside it. The header has one `@RG` line. Its `PL` field names the platform: `ILLUMINA`, `PACBIO` (HiFi reads) or `ONT`. Without a `PL` field, the reads count as Illumina reads. |
| `ref.fa` | The sequence of chromosome 20 alone, under its GRCh38 name `chr20`, as FASTA text, with the index `ref.fa.fai` beside it. |

The benchmark reads were Illumina pairs of 151 bases at 35x depth, PacBio HiFi reads at 35x and Oxford Nanopore R10.4.1 reads at 32x.
Cut both files from an indexed whole-genome BAM file and its reference with samtools:

```bash
samtools view -b -o reads.bam sample.bam chr20
samtools index reads.bam
samtools faidx GRCh38.fa chr20 > ref.fa
samtools faidx ref.fa
```

Build the tool once:

```bash
(cd variantcalling-mosaicvariant/tool && bash build.sh)
```

Run the tool with four arguments: the reads, the reference, the output file and the number of threads.

```bash
bash variantcalling-mosaicvariant/tool/run.sh reads.bam ref.fa calls.vcf 8
```

`calls.vcf` is a VCF file (version 4.2, text, not compressed) with one sample column.
It holds SNVs and short indels, each with a diploid genotype in the `GT` field.
The calls of the tool are the records whose `FILTER` value is `PASS` or `.`.
The file can hold records with another `FILTER` value; the benchmark did not count them as calls.

## Provenance

The `tool/` directory is the benchmarked source, unmodified. Its tree hash equals the artifact hash of the published run records.

Artifact SHA-256 of the source tree: `01987e6a6f947dab73f7e26d10c43d3056b3aafc62df3bdf974108dcd5b2f47c`.
Catalog key: `variantcalling/agent/gpt-6.1-terra`.


## License

See [LICENSE](LICENSE).
