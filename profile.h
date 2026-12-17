#pragma once
#include <vector>
#include <map>

#include <htslib/sam.h>
#include <htslib/faidx.h>
#include <htslib/kstring.h>


#define bam_is_sec(b)         (((b)->core.flag&BAM_FSECONDARY)        != 0)
#define bam_is_supp(b)        (((b)->core.flag&BAM_FSUPPLEMENTARY)    != 0)
#define bam_is_paired(b)      (((b)->core.flag&BAM_FPAIRED)     != 0)
#define bam_is_rmdup(b)       (((b)->core.flag&BAM_FDUP)        != 0)
#define bam_is_qcfailed(b)    (((b)->core.flag&BAM_FQCFAIL)     != 0)
#define bam_is_unmapped(b)    (((b)->core.flag&BAM_FUNMAP)      != 0)
#define bam_is_read1(b)       (((b)->core.flag&BAM_FREAD1)      != 0)
#define bam_is_failed(b)      ( bam_is_qcfailed(b) || bam_is_rmdup(b) || bam_is_supp(b) )

extern const char to_index[4][4];


typedef struct{
  int nreads;//this is nalignements
  double *fw_d;
  double *bw_d;
}bdamage_data;

void wrapper(const bam1_t *b,const char * reconstructed_reference,const std::vector<int> &  reconstructed_reference_pos,const int & min_qual_base, int max_length,float **mm5p,float **mm3p,float incval,char myread[512],char myref[512]);
std::map<int, bdamage_data> load_bdamage_full(const char* fname,int &printlength);
void  reconstruct_ref_with_pos_hts(const bam1_t   * b,std::pair< kstring_t *, std::vector<int> > &pp,char *reconstructed_temp);
extern const char ref_to_char[256];
extern const char com[5];
void wrapper_with_ref(const bam1_t   * b,const bam_hdr_t  *hdr, char myread[512], char myref[512],faidx_t *seq_ref);
