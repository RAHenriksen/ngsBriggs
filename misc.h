#ifndef MISC_H
#define MISC_H

#include <cmath>
#include <string>
#include <vector>
#include <cstdlib>
#include <ctime>
#include <htslib/hts.h>
#include <htslib/sam.h>
#include <htslib/kstring.h>
#include <htslib/faidx.h>
#include <zlib.h>

double normal_cdf(double x);
double normal_pdf(double x);
double normal_pdf_grad(double x);
double normal_inc(double y, double x, double x_max, double x_min);
double normal_inc_grad_mu(double y, double x, double x_max, double x_min, double mu, double sigma);
double normal_inc_grad_si(double y, double x, double x_max, double x_min,double mu, double sigma);
double normal_inc_hess_mu2(double y, double x, double x_max, double x_min,double mu, double sigma);
double normal_inc_hess_si2(double y, double x, double x_max, double x_min,double mu, double sigma);
double normal_inc_hess_mu_si(double y, double x, double x_max, double x_min,double mu, double sigma);
void frag_array_bin(int number, int &bin_num, int*& length, double *& freq, double*& bin_length, double*& bin_freq);
void frag_array_reader(int len_limit, int& number, int*& length, double *& freq, const char* filename,int strlens);
int tab_reader(char *tabname,int strlens,double** mm5p, double **mm3p,int ncycle);
void parse_table_data(const char* filename,double** table,int strlens,int ncycle);
int bam_reader(char *fname, faidx_t * seq_ref, int len_limit, int &len_min,int *frag_len, double *frag_freq,int &number,double **mm5p,double **mm3p,int ncycle);

void calc_deam_rate_b(double lambda, double delta, double delta_s, double nu, int len_limit,double **deam_rate_ct,double **deam_rate_ga,int ncycle);
void calc_deam_rate_nb(double lambda, double delta, double delta_s, double nu, int len_limit,double **deam_rate_ct,double **deam_rate_ga,int ncycle);
void parse_sequencing_data(char *ref_name,char *fname,int mapped_only,int se_only,int mapq, faidx_t *seq_ref,int len_limit, int & len_min,int *frag_len, double *frag_freq,int &number,double** mm5p, double **mm3p,int ncycle);

//B = -inverse(A) for a 4x4 matrix (covariance from the Hessian of the log likelihood)
void neg_inv4x4(const double A[4][4], double B[4][4]);
#endif
