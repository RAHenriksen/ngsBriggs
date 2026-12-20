#ifndef NGSBRIGGSCLI_H
#define NGSBRIGGSCLI_H
#include <cstdio>
void help_page(FILE *fp);
typedef struct{
  //filenames
  char *hts; // bam/cram/sam input, used for the mismatch table and, with -o, scored read by read
  char *tab; // mismatch table input
  char *len; // length distribution file for -tab, mass probability distribution, not the cdf
  char *ref;  // input reference file
  char *ihts; // bam/cram/sam to score read by read; the same file as hts when -o is given
  char *ohts; // bam output with the per read tags
  char *otab; // mismatch table output
  char *oinf; // model parameter output
  char *olen; // fragment len dist output
  int model; // model specific, either zero or one. zero=b one=nb
  double eps; // contamination rate provided by external software
  int dorecal; // should we recalibrate the PD with the information of length as well as PMD model
  int nthread;
  char *bdamage; // mismatch matrix in metaDMG bdamage format
  char *rlens; // read length distribution in metaDMG rlens format
}arg_struct;
// Parses the command line. Returns NULL after printing an error, or exits with 0
// after printing the help page or the version.
arg_struct *pars_briggs(int argc,char ** argv);
void arg_struct_destroy(arg_struct *mypars);
#endif
