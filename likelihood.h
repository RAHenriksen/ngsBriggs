#ifndef LIKELIHOOD_H
#define LIKELIHOOD_H
#include <vector>
#include <htslib/sam.h>
#include <htslib/faidx.h>

#include "read_all_reads.h"

extern double phred_error[255];
extern double phred_error_a_third[255];


typedef struct{
  double *freq_ct;
  double *freq_ga;
  double *scale_ct;
  double *scale_ga;
  double *seq_error;
  int bin_num;
  double *bin_frag_len;
  double *bin_frag_freq;
  double contam_eps;
  int counter[2];//<- ncall,ncall_gradient
  int ncycle;
}wrap_one;

//below are naive versions with out the nick. 
double naive_b_loglike(const double *x, const void *);
void naive_b_loglike_grad(const double *x,double *y,const void*);

//advanced versions that consider nicks
double b_loglike_complex3_full(const double *x, const void *);
double nb_loglike_complex3_full(const double *x, const void *);
void b_loglike_complex3_grad_full(const double *x,double *y,const void *);
void nb_loglike_complex3_grad_full(const double *x,double *y,const void *);

void loglike_complex3_hessian_full_b(const double *x, double ** z, double * freq_ct, double * freq_ga, double * scale_ct, double * scale_ga, double * seq_error, int bin_num, double * len, double * freq_len, double eps,int ncycle);
void loglike_complex3_hessian_full_nb(const double *x, double ** z, double * freq_ct, double * freq_ga, double * scale_ct, double * scale_ga, double * seq_error, int bin_num, double * len, double * freq_len, double eps,int ncycle);

double error_lik(char reffrag[], char frag[], int L, uint8_t seq_error[],int l_check);
double pmd_lik_b(char reffrag[], char frag[], int L, double lambda, double delta, double delta_s, double nv, uint8_t seq_error[],double tol,int l_check);
double pmd_lik_nb(char reffrag[], char frag[], int L, double lambda, double delta, double delta_s, double nv, uint8_t  seq_error[],double tol,int l_check);

#endif
