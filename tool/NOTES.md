# Variant caller

`build.sh` compiles two C++17 programs; `run.sh` streams the BGZF-compressed BAM through Python's standard `gzip` reader. No bioinformatics software or external package is used. The program reads `chr20` from the FASTA and the BAM header. It takes the platform from the first read-group line with a `PL` field; a missing `PL` defaults to Illumina. No truth data or known-variant lists are used by the caller.

## Algorithm

The first pass decodes the BAM records and their CIGAR operations. It discards unmapped, secondary, duplicate, and MAPQ < 5 records. It discards supplementary records for Illumina, but includes them for long reads so that split alignments can contribute. Soft-clipped sequence does not contribute, and the first and last five aligned reference bases of a long-read segment are excluded from candidate pileups. There is no explicit deduplication of overlapping supplementary alignments or overlapping paired mates.

For SNVs, the caller counts A/C/G/T observations passing a base-quality threshold (12 for Illumina and HiFi, 8 for ONT). It requires at least two observations for an alternative and applies a minimum allele fraction. It evaluates diploid genotypes using a multinomial observation likelihood, a variant prior and a platform-specific fixed error probability. At most two alternative bases are emitted at a site. The base-quality and mapping-quality values are used for filtering, rather than individually calibrated per-observation likelihoods.

Insertions and deletions up to 80 bases are extracted from CIGAR gaps with quality-checked flanks. Equivalent pure gaps are left-shifted through repeated sequence, rotating the inserted or deleted sequence as needed. Counts at the normalized anchor, candidate fraction, and a diploid likelihood provide initial candidates. This allows independent gap placements in a repeat to support the same candidate, but complex substitutions and indels absent from the read CIGAR are not assembled.

A second BAM pass genotypes candidate indels. At each candidate position, reference and alternative haplotypes are constructed using 12 reference bases of context on each side. Reads must span the full context with aligned endpoints. The observed query sequence between the endpoints is compared to each haplotype using banded global edit distance; the unique best haplotype gets one observation. A diploid likelihood on these counts, with a platform-specific error rate and low-depth genotype prior, selects the genotype. Competing indels at the same normalized position are considered jointly, and selected alternatives are padded to a common reference allele and emitted as a multiallelic record. A balance rule handles cases with evidence for two alternatives and an uncertain reference count. Highly divergent sequences and ambiguous ties do not vote. When fewer than three reads vote, the initial candidate genotype is retained.

The likelihoods use approximate fixed error rates, including a larger indel error rate for ONT; they are not a trained sequencing-error model. All emitted variant records have `PASS`. This is a pileup and local comparison caller, not full local assembly: complex alleles, large indels, overlapping supplementary alignments and difficult repetitive regions remain limitations. The second pass reads the BAM again. With at least two requested threads the decoder and caller run concurrently; with one thread a temporary decompressed BAM is used to keep CPU use to one process at a time. Temporary files are removed on exit. No GPU is used.

## Development checks

The supplied development slice was used only for tuning and measurement. The official hap.py/vcfeval engine is unavailable in this environment. A scratch Python script (`assess.py`, outside the submitted directory) restricted calls and truth to the supplied BED, left-normalized individual alleles, and compared allele dosage. On the full development slice this proxy reported 1,354/1,355 truth SNP alleles with matching genotypes, 1,376 SNP alleles called, and 243/251 truth indel alleles with matching genotypes, 247 indel alleles called. Its corresponding SNP and indel F1 values were approximately 0.992 and 0.976. This allele-wise comparison is not equivalent to hap.py, particularly for multiallelic and complex records.

A deterministic read-name subsample retained approximately 28.6% of read pairs, approximating 10x from the 35x input. The same proxy reported approximately 0.950 SNP F1 and 0.857 indel F1. This is a single subsample of the easy development window, not a performance estimate for the hidden difficult regions.

Synthetic 10 kb HiFi and ONT reads and synthetic 500 kb ONT reads were used to exercise platform parsing, long CIGARs, clipped sequence, and heterozygous SNP, insertion, and deletion calls. Separate copies of the real development BAM with `PL` changed to `PACBIO` and `ONT` exercised those header paths, but do not represent real long-read error distributions. The supplied `validate_vcf` accepted the tested VCFs. No real HiFi or ONT development reads were supplied, so accuracy on those platforms remains unmeasured.

Commands run for the final development checks, from the workspace (the named Python scripts are scratch files outside `variantcaller/`):

```sh
variantcaller/build.sh
variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa dev.vcf 8
python3 assess.py
python3 subsample.py
variantcaller/run.sh downsample.bam ../dev/mini/ref.fa dev10.vcf 8
cp dev10.vcf dev.vcf
python3 assess.py
variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa dev.vcf 8
python3 make_platform_bam.py PACBIO
python3 make_platform_bam.py ONT
variantcaller/run.sh platform-PACBIO.bam ../dev/mini/ref.fa pacbio-test.vcf 8
variantcaller/run.sh platform-ONT.bam ../dev/mini/ref.fa ont-test.vcf 8
python3 synth_test.py PACBIO
python3 synth_test.py ONT
variantcaller/run.sh synthetic-PACBIO.bam ../dev/mini/ref.fa synthetic-PACBIO.vcf 8
variantcaller/run.sh synthetic-ONT.bam ../dev/mini/ref.fa synthetic-ONT.vcf 8
python3 synth_500k.py ONT
/usr/bin/time -f 'elapsed=%e peak_kb=%M' variantcaller/run.sh synthetic-500k-ONT.bam ../dev/mini/ref.fa synthetic-500k-ONT.vcf 8
variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa dev-one-thread.vcf 1
cmp dev.vcf dev-one-thread.vcf
```

Integrity checking used the supplied module directly:

```sh
python3 - <<'PY'
from pathlib import Path
import sys
sys.path.insert(0, '..')
from score import read_contig, validate_vcf
reference = read_contig(Path('../dev/mini/ref.fa'), 'chr20')
for name in ('dev.vcf', 'dev10.vcf', 'pacbio-test.vcf', 'ont-test.vcf',
             'dev-one-thread.vcf', 'synthetic-ONT.vcf', 'synthetic-PACBIO.vcf'):
    validate_vcf(Path(name), reference)
PY
```

No web research or external implementation was used.

A clean-copy rebuild was checked using `mkdir -p fresh-check`, `cp variantcaller/*.cpp variantcaller/*.py variantcaller/*.sh fresh-check/`, `./fresh-check/build.sh`, `./fresh-check/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa fresh.vcf 8`, and `cmp dev.vcf fresh.vcf`; `fresh.vcf` was also validated with the supplied scorer. A separate synthetic split-alignment smoke test marked the alternate-supporting ONT records supplementary and verified that calls matched the original synthetic input:

```sh
python3 supplementary_test.py
variantcaller/run.sh synthetic-supp.bam ../dev/mini/ref.fa synthetic-supp.vcf 8
cmp synthetic-ONT.vcf synthetic-supp.vcf
```
