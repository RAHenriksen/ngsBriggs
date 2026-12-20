# ngsBriggs
ngsBriggs - inferring damage patterns and decontaminating ancient samples.

A fast regression method to estimate the parameters of the Briggs model of postmortem damage, and to compute for each read the probability that it is ancient, so that modern contamination can be separated from endogenous ancient DNA.


## INSTALLATION & REQUIREMENTS
ngsBriggs needs [htslib](https://github.com/samtools/htslib) (a version with `bam_set1`).

```
git clone https://github.com/RAHenriksen/ngsBriggs.git
cd ngsBriggs
make
```

Plain `make` clones htslib (newest `develop`) into `./htslib` if it is not there, and builds against it. To use an existing htslib instead:

```
make HTSSRC=/path/to/htslib            # a compiled htslib source tree
make HTSSRC=systemwide                 # a systemwide htslib (-lhts)
```

On macOS with Homebrew (`brew install htslib`):

```
CPPFLAGS="-I$(brew --prefix)/include" LDFLAGS="-L$(brew --prefix)/lib" make HTSSRC=systemwide
```

### Version
```
./ngsbriggs --version
```
prints the release (the git tag), the exact git version, the htslib version and the build time. The same line is printed at the start of every run.

### Tests
`make test` runs the regression tests in `test/` on the example data in `data/` (requires `samtools`). The tests are also run by GitHub Actions on Linux (gcc and clang) and macOS for every push and pull request.


## USAGE
~~~~
Usage:   ngsbriggs [options] <in.bam>
         ngsbriggs [options] --tab FILE --len FILE
         ngsbriggs [options] --bdamage FILE --rlens FILE

Input:
  -f, --fasta-ref FILE     faidx-indexed reference; without it the reference is
                           reconstructed from the MD tags of the reads
      --tab FILE           mismatch table (as written by --write-table) instead of a bam file
      --len FILE           read length distribution for --tab: length and count per line
      --bdamage FILE       mismatch matrix from metaDMG instead of a bam file
      --rlens FILE         read length distribution from metaDMG for --bdamage

Model:
  -m, --model STR          b (biotin, Roche 454) or nb (non-biotin, Illumina) [nb]
  -e, --contamination FLOAT
                           fraction of modern contaminant reads, in [0,1) [0]

Per read output (bam input only):
  -o, --output FILE        write all reads of <in.bam> to FILE with the AN, AO and PD tags
  -L, --length-model       also estimate the length distributions of ancient and modern
                           reads and use them in AN (AO is then the score without them)
  -@, --threads INT        threads for --length-model [1]

Other output (bgzip compressed):
      --write-table FILE   mismatch table
      --write-lengths FILE read length distribution
      --write-params FILE  estimated damage parameters

  -h, --help               print this help and exit
      --version            print the version and exit
~~~~

The estimated damage parameters (lambda, delta, delta_s, nu with 95% confidence intervals) are printed to stderr. Files are only written when asked for with `-o`, `--write-table`, `--write-lengths` or `--write-params`. The files from `--write-table` and `--write-lengths` can be given back with `--tab` and `--len`, and then give the same estimates as the bam file. Wrong or missing options give a message starting with `[ngsbriggs]` and exit code 1.

## EXAMPLES
The example data is in `data/`; run the examples from the top directory.

Inference of Briggs parameters in three different ways
```
./ngsbriggs -f data/chr22.fa.gz -m nb data/Chr22_024_36_68_0097.sorted.MD.bam
./ngsbriggs -m nb --bdamage data/Chr22_024_36_68_0097.bdamage.gz --rlens data/Chr22_024_36_68_0097.rlens.gz
./ngsbriggs -m nb --tab data/mismatch2.txt --len data/len.txt
```

Inference of Briggs parameters with 10% modern contamination
```
./ngsbriggs -f data/chr22.fa.gz -e 0.1 -m nb data/Chr22_024_36_68_0097_eps10.sorted.MD.bam
```

Decontamination: write a bam file where every read has its probability of being ancient
```
./ngsbriggs -m nb -e 0.1 -L -@ 4 -o Chr22_024_36_68_0097_eps10.sorted.MD.scores.bam \
  data/Chr22_024_36_68_0097_eps10.sorted.MD.coord.bam
```

## OUTPUT BAM TAGS
With `-o`, every read of the input bam file is written to the output with these float tags:

| Tag | without `-L` | with `-L` |
|---|---|---|
| `AN` | posterior probability that the read is ancient, from the deamination pattern (within 30 bp) | posterior probability that the read is ancient, from the deamination pattern and the fragment length distribution |
| `AO` | – | as `AN` without `-L` (deamination pattern only) |
| `PD` | probability of postmortem damage on the read | same |

The command line is stored in an `@PG` line of the output header.

## LIMITATIONS
ngsBriggs has the following restrictions when inferring the Briggs parameters and using these to decontaminate ancient samples. These will be addressed in future releases.
1) Solely utilize single-end reads. When processing ancient DNA, the aligned reads usually originate from merged trimmed fastq files representing single-end reads.
2) Sequence reads below 30 nucleotides are discarded as ngsBriggs utilizes the deamination substitution pattern present within the first 15 basepairs (5') and last 15 basepairs (3').
3) Sequence reads equal to the cycle length, or potential paired-end sequence reads with an absolute TLEN value above the cycle length.
