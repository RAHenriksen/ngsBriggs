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
./ngsbriggs -bam -tab -ref -len -bdamage -rlens -ibam -iref -obam -otab -oinf -olen -model -eps -isrecal -nthread
	-> -bam: The bam file for inference;
	-> -tab: The table file for inference;
	-> -ref: The reference file for inference;
	-> -len: The length mass probability distribution file for inference;
	-> -bdamage: The mismatch matrix in bdamage format for metagenomic framework;
	-> -rlens: The read length distributions for metagenomic framework;
	-> -ibam: The bam file for ancient strand fishing;
	-> -iref: The reference file for ancient strand fishing;
	-> -obam: The output bam file name;
	-> -otab: The output table file name;
	-> -oinf: The output inferred parameters file name;
	-> -olen: The output length mass probability distribution file name;
	-> -model: Specifying the model, either b (the biotin model) or nb (the non-biotin model);
	-> -eps: The overall modern contamination rate, the value should be within the interval [0,1);
	-> -isrecal: Choose 1 if recalibration based on length is needed, otherwise 0 (default);
	-> -nthread: Choose the number of threads to speed up the recalibration process;
	-> -v|--version: Print ngsBriggs version, git commit and htslib version.
~~~~

If no reference is given with `-bam`/`-ibam`, the reference is reconstructed from the MD tags of the reads.

The inferred parameters (lambda, delta, delta_s, nu with 95% confidence intervals) are printed to the terminal. Files are only written when asked for with `-obam`, `-otab`, `-oinf` or `-olen`; `-otab`, `-oinf` and `-olen` are bgzip-compressed.

## EXAMPLES
The example data is in `data/`; run the examples from the top directory.

Inference of Briggs parameters in three different ways
```
./ngsbriggs -bam data/Chr22_024_36_68_0097.sorted.MD.bam -ref data/chr22.fa.gz -model nb
./ngsbriggs -model nb -bdamage data/Chr22_024_36_68_0097.bdamage.gz -rlens data/Chr22_024_36_68_0097.rlens.gz
./ngsbriggs -tab data/mismatch2.txt -len data/len.txt -model nb
```

Inference of Briggs parameters with 10% modern contamination
```
./ngsbriggs -bam data/Chr22_024_36_68_0097_eps10.sorted.MD.bam -ref data/chr22.fa.gz -eps 0.1 -model nb
```

Decontamination: write a bam file where every read has its probability of being ancient
```
./ngsbriggs -bam data/Chr22_024_36_68_0097_eps10.sorted.MD.coord.bam -model nb -eps 0.1 \
  -ibam data/Chr22_024_36_68_0097_eps10.sorted.MD.coord.bam \
  -obam Chr22_024_36_68_0097_eps10.sorted.MD.scores.bam -isrecal 1 -nthread 4
```

## OUTPUT BAM TAGS
With `-ibam` and `-obam`, every read of the `-ibam` file is written to `-obam` with these float tags:

| Tag | `-isrecal 0` | `-isrecal 1` |
|---|---|---|
| `AN` | posterior probability that the read is ancient, from the deamination pattern (within 30 bp) | posterior probability that the read is ancient, from the deamination pattern and the fragment length distribution |
| `AO` | – | as `AN` with `-isrecal 0` (deamination pattern only) |
| `PD` | probability of postmortem damage on the read | same |


## LIMITATIONS
ngsBriggs has the following restrictions when inferring the Briggs parameters and using these to decontaminate ancient samples. These will be addressed in future releases.
1) Solely utilize single-end reads. When processing ancient DNA, the aligned reads usually originate from merged trimmed fastq files representing single-end reads.
2) Sequence reads below 30 nucleotides are discarded as ngsBriggs utilizes the deamination substitution pattern present within the first 15 basepairs (5') and last 15 basepairs (3').
3) Sequence reads equal to the cycle length, or potential paired-end sequence reads with an absolute TLEN value above the cycle length.
