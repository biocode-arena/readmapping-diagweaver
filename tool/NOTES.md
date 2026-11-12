# Read mapper

This is an original CPU implementation in C++17, with a Python standard-library
FASTQ/gzip reader. It uses no external mapper, mapping library, downloaded source,
GPU, or installed package. The tool selects its paired or single-read path from
`tech` in the supplied manifest. It builds its reference index on every call.

## Build and run

```
./mapper/build.sh
./mapper/run.sh reference/ref.fa reference/manifest.tsv out.sam 8
```

`build.sh` builds inside its own directory. The C++ standard library and compiler
runtime are linked statically to avoid compiler/runtime version mismatches. No
prebuilt executable is required. Paths containing spaces are supported.

The Python reader streams decompressed records through a bounded pipe. At eight
threads there are seven mapping workers plus the decompressor. At one thread,
decompression finishes into a temporary file before mapping starts. Reads and SAM
output are processed in bounded batches; records can appear in any order.

## Index and seeding

The reference index contains canonical 17-mer minimizers from windows of five
consecutive k-mers. A deterministic integer hash orders minimizers. Unknown bases
break a window. Each entry packs the complete 34-bit canonical sequence, a
29-bit reference coordinate, and the canonical orientation into one 64-bit word.
Three stable radix passes sort entries by sequence. An 18-bit directory narrows
binary searches to small ranges. The reference is held in memory with separators
between contigs. This implementation supports references below 536 million bases,
including separators, covering the specified datasets.

For short reads, matching minimizers vote for strand and reference-minus-query
diagonal. Votes within seven bases are grouped to tolerate small indels; frequent
seeds have less weight, and extremely frequent seeds are skipped. Redundant
high-frequency query seeds are limited to ten spatially separated seeds. Up to 160
separate candidate loci are extended. A fallback searches 13-base prefixes of
the existing indexed 17-mers in both orientations. This obtains shorter exact
anchors without building another index, and is used when ordinary seeds or
extensions are weak.

## Short-read extension and pairing

A narrow-band affine dynamic program scores matches +2, mismatches down to -4,
gap opening -6, and gap extension -1. Mismatch costs are reduced for low-quality
bases. Terminal soft clipping costs one point per base. Very close ungapped
matches take a direct scoring path. Weak, strongly seeded alignments get a wider
band retry. On CPUs with SSE2, groups of eight candidate corridors are scored
in parallel with 16-bit vector lanes. Those scores use the same recurrence as
the scalar implementation. Selected placements are traced with the scalar
program to recover their alignment start and M/I/D/S CIGAR. A scalar fallback
is provided for CPUs without SSE2 and candidates close to contig boundaries.

The first 2,048 pairs provide a robust estimate of fragment length and spread
from confident independent alignments. Mate selection considers inward-facing
alignments on the same contig, their combined alignment scores, and a fragment
length penalty. Ambiguous or discordant mates are also searched in the fragment
neighborhood of the strongest candidate anchors. This rescue uses local 11-mer
votes and affine extension. A sufficiently competitive concordant combination
sets the proper-pair flag on both records.

Short-read MAPQ is based on the gap between best and alternative alignment
scores. Pair confidence uses the gap between the best and alternative concordant
combinations; a mate can also retain its independent placement confidence.
Equal-scoring placements receive low MAPQ. Scores are capped at 60.

## Long reads

ONT and HiFi reads use ordered seed chains. Low-frequency anchors are preferred
when they cover the read; weak sparse chains trigger a retry with more repetitive
seeds. A smoothed histogram of diagonals locates candidate corridors, combining
neighboring bins so indel drift cannot split a true locus into weak peaks.

Within each corridor, a sparse dynamic program links increasing query/reference
coordinates on the same contig. The chain rewards newly covered exact-match
bases and penalizes diagonal displacement and large gaps. The strongest chain
selects the primary locus and orientation. Its endpoints guide extension toward
the read ends, respecting contig bounds. Exact anchors are joined using banded
global affine alignment (mismatch cost 4, gap opening cost 6, extension cost 1).
Very large unanchored gaps use a coordinate bridge;
small length differences become insertions/deletions. This fallback limits work
on error bursts and long unanchored regions. The output contains one primary
alignment per input read.

Long-read MAPQ compares the winning chain score with the best chain at another
locus and scales confidence by query coverage. Nearby overlapping chains are
treated as the same placement. Weak query coverage caps confidence.

SAM records omit stored SEQ and QUAL (`*`), while retaining names, pair/strand
flags, positions, CIGAR, MAPQ, and mate coordinates. Unmapped reads are emitted.

## Development commands and checks

Commands were run from the writable work directory. Only the supplied development
reference/reads and independently generated synthetic reads/references were used.
The supplied development truth was accessed solely through scoring/analysis,
never by the mapper. No external research or source code was consulted.

Initial build/run and official scoring:

```
./mapper/build.sh
./mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv dev-first.sam 8 > dev-first.stdout 2> dev-first.log
python3 -c "import sys; sys.path.insert(0, '..'); import score; print(score.score_run('../dev/mini', 'dev-first.sam', '../dev/mini', 0))"
```

The first complete run scored F1 0.979108. Later variants were checked with:

```
./mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv dev-fragment.sam 8 > dev-fragment.stdout 2> dev-fragment.log
./mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv dev-quality.sam 4 > dev-quality.stdout 2> dev-quality.log
./mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv dev-relaxed.sam 4 > dev-relaxed.stdout 2> dev-relaxed.log
python3 analyze_dev.py dev-first.sam
python3 simulate.py
python3 repeat_sim.py
python3 simulate-divergent.py
python3 check_long.py
```

Synthetic tests included substitution/indel noise, 0.5–95 kb reads, greater
short-read divergence, and 100 related reference copies. They are local tests,
not claims about hidden benchmark accuracy. Example commands:

```
./mapper/run.sh synthetic-ont/ref.fa synthetic-ont/manifest.tsv synthetic-ont-aligned.sam 4 > synthetic-ont-aligned.stdout 2> synthetic-ont-aligned.log
./mapper/run.sh synthetic-hifi/ref.fa synthetic-hifi/manifest.tsv synthetic-hifi-aligned.sam 4 > synthetic-hifi-aligned.stdout 2> synthetic-hifi-aligned.log
./mapper/run.sh repeated-illumina/ref.fa repeated-illumina/manifest.tsv repeated-illumina-160.sam 5 > repeated-illumina-160.stdout 2> repeated-illumina-160.log
./mapper/run.sh repeated-ont/ref.fa repeated-ont/manifest.tsv repeated-ont-smooth.sam 3 > repeated-ont-smooth.stdout 2> repeated-ont-smooth.log
./mapper/run.sh repeated-ont/ref.fa repeated-ont/manifest.tsv repeated-ont-rare.sam 2 > repeated-ont-rare.stdout 2> repeated-ont-rare.log
./mapper/run.sh repeated-hifi/ref.fa repeated-hifi/manifest.tsv repeated-hifi-rare.sam 2 > repeated-hifi-rare.stdout 2> repeated-hifi-rare.log
./mapper/run.sh synthetic-illumina/ref.fa synthetic-illumina/manifest.tsv synthetic-illumina-relaxed.sam 2 > synthetic-illumina-relaxed.stdout 2> synthetic-illumina-relaxed.log
```

Official scoring of each SAM used
`score.score_run(dataset_directory, sam_path, dataset_directory, 0)` after adding
`..` to Python's import path. CIGAR checks also compared query consumption with
FASTQ lengths and replayed long-read alignments against the reference.


Final validation commands:

```
python3 large_sim.py
./mapper/run.sh large-synthetic/ref.fa large-synthetic/illumina/manifest.tsv large-illumina-final.sam 4 > large-illumina-final.stdout 2> large-illumina-final.log
mkdir -p 'preflight copy'
cp mapper/mapper.cpp mapper/build.sh mapper/run.sh mapper/stream.py mapper/NOTES.md 'preflight copy/'
'./preflight copy/build.sh'
'./preflight copy/run.sh' ../dev/mini/ref.fa ../dev/mini/manifest.tsv 'preflight output.sam' 8 > preflight.stdout 2> preflight.log
MAPPER_VERIFY_SIMD=1 './preflight copy/run.sh' large-synthetic/ref.fa simd-check/manifest.tsv simd-final.sam 4 > simd-final.stdout 2> simd-final.log
python3 boundary_sim.py
'./preflight copy/run.sh' boundary-illumina/ref.fa boundary-illumina/manifest.tsv boundary-illumina.sam 1 > boundary-illumina.stdout 2> boundary-illumina.log
'./preflight copy/run.sh' boundary-ont/ref.fa boundary-ont/manifest.tsv boundary-ont.sam 1 > boundary-ont.stdout 2> boundary-ont.log
mkdir -p asan-check
cp mapper/stream.py asan-check/stream.py
g++ -O1 -g -std=c++17 -pthread -fsanitize=address,undefined -fno-omit-frame-pointer -static-libasan -static-libubsan -static-libstdc++ -static-libgcc mapper/mapper.cpp -o asan-check/mapper
python3 asan-check/stream.py boundary-illumina/ref.fa boundary-illumina/manifest.tsv asan-illumina.sam 4 > asan-illumina.stdout 2> asan-illumina.log
python3 asan-check/stream.py synthetic-ont/ref.fa synthetic-ont/manifest.tsv asan-ont.sam 4 > asan-ont.stdout 2> asan-ont.log
python3 final_check.py > final-check.stdout 2> final-check.stderr
```

`MAPPER_VERIFY_SIMD=1` compares every vector score against the scalar program;
this check passed. AddressSanitizer and UndefinedBehaviorSanitizer reported no
errors on the boundary/indel and ONT tests. Boundary tests included 35-base indels
and placements at contig ends. The 152 Mb synthetic reference had 760 related
contigs, and its long-read tests included 95 kb reads. All temporary references,
read generators, truth for synthetic tests, logs, and SAM files were kept outside
`mapper/`. They are not used at build or runtime.


## Final measurements

The final `final_check.py` invoked `run.sh` at eight threads for every row below,
including fresh index construction, and then called the supplied scorer.

| Test | Reads | Wall seconds | Best F1 |
| --- | ---: | ---: | ---: |
| Supplied mini yeast | 600,000 | 4.581 | 0.9792048 |
| 152 Mb synthetic, Illumina | 20,000 | 7.690 | 0.9869598 |
| 152 Mb synthetic, ONT | 200 | 3.083 | 1.0000000 |
| 152 Mb synthetic, HiFi | 200 | 3.101 | 1.0000000 |

On mini, precision at the best threshold was 0.9996979, recall 0.9595350,
and the mapped fraction 0.9999967. All SAM integrity checks passed. Peak child
RSS across the final checks was 943,948 KiB (about 0.90 GiB), measured with
`resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss`.

The 152 Mb synthetic index contained 50,606,118 packed seed entries. Synthetic
measurements are stress checks and do not predict hidden-set scores. Compiled
test binaries were removed from the submission directory; `build.sh` recreates
the executable from `mapper.cpp`.
