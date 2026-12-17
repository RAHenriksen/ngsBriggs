
#include <cstring>
#include <cstdlib>
#include <cstdio>
#include <cassert>
#include <zlib.h>
#include <cmath>
#include <ctime>

#include "profile.h"
#include "bfgs.h"
#include "htslib/bgzf.h"
#include "likelihood.h"
#include "misc.h"
#include "recalibration.h"

//probability of a sequencing error, and a third of it, for each phred quality score
struct phred_table{
  double error[255];
  double error_a_third[255];
  phred_table(){
    for(int i=0;i<255;i++){
      double di = i;
      error[i] = pow(10,-di/10.0);
      error_a_third[i] = error[i]/3.0;
    }
  }
};
static const phred_table PHRED;

const double MAX0 = 1-1e-8;
const double MIN0 = 1e-8;

 // Naive likelihood without nick frequencies
double naive_loglike(const double *x, double * freq_ct, double * freq_ga, double * scale_ct, double * scale_ga,int &counter,int ncycle){
  counter++;
  double lambda = x[0];
  double delta = x[1];
  double delta_s = x[2];
  double ll = 0;
  
  for(int i=0; i<ncycle; i++){
    ll += scale_ct[i]*(freq_ct[i]*log(delta+pow(1-lambda,i+1)/2*(delta_s-delta))+(1-freq_ct[i])*log(1-delta-pow(1-lambda,i+1)/2*(delta_s-delta)))+scale_ga[i]*(freq_ga[i]*log(pow(1-lambda,i+1)/2*delta_s)+(1-freq_ga[i])*log(1-pow(1-lambda,i+1)/2*delta_s));
  }
  return -ll;
}

double naive_b_loglike(const double *x, const void *ptr){
  wrap_one *wo =(wrap_one *) ptr;
  return naive_loglike(x, wo->freq_ct, wo->freq_ga, wo->scale_ct, wo->scale_ga,wo->counter[0],wo->ncycle);
}

void naive_loglike_grad(const double *x,double *y, double * freq_ct, double * freq_ga, double * scale_ct, double * scale_ga,int &counter,int ncycle){
  counter++;
  double lambda = x[0];
  double delta = x[1];
  double delta_s = x[2];
  y[0] = 0;
  y[1] = 0;
  y[2] = 0;
  for(int i=0; i<ncycle; i++){
    y[0] -= scale_ct[i]*(freq_ct[i]*(-(i+1)*pow(1-lambda,i)/2*(delta_s-delta))/(delta+pow(1-lambda,i+1)/2*(delta_s-delta))+(1-freq_ct[i])*((i+1)*pow(1-lambda,i)/2*(delta_s-delta))/(1-delta-pow(1-lambda,i+1)/2*(delta_s-delta)))+scale_ga[i]*(freq_ga[i]*(-(i+1))/(1-lambda)+(1-freq_ga[i])*((i+1)*pow(1-lambda,i)/2*delta_s)/(1-pow(1-lambda,i+1)/2*delta_s));
    y[1] -= scale_ct[i]*(freq_ct[i]*(1-pow(1-lambda,i+1)/2)/(delta+pow(1-lambda,i+1)/2*(delta_s-delta))+(1-freq_ct[i])*(-1+pow(1-lambda,i+1)/2)/(1-delta-pow(1-lambda,i+1)/2*(delta_s-delta)));
    y[2] -= scale_ct[i]*(freq_ct[i]*(pow(1-lambda,i+1)/2)/(delta+pow(1-lambda,i+1)/2*(delta_s-delta))+(1-freq_ct[i])*(-pow(1-lambda,i+1)/2)/(1-delta-pow(1-lambda,i+1)/2*(delta_s-delta)))+scale_ga[i]*(freq_ga[i]*1/(delta_s)+(1-freq_ga[i])*(-pow(1-lambda,i+1)/2)/(1-pow(1-lambda,i+1)/2*delta_s));
  }
}

void naive_b_loglike_grad(const double *x,double *y,const void*ptr){
  wrap_one *wo =(wrap_one *) ptr;
  naive_loglike_grad(x,y, wo->freq_ct, wo->freq_ga, wo->scale_ct, wo->scale_ga,wo->counter[1],wo->ncycle);
}


//Consider contamination rate eps + sequencing error
double loglike_complex3_full_b(const double *x, double * freq_ct, double * freq_ga, double * scale_ct, double * scale_ga, double * seq_error, int bin_num, double* len, double* freq_len, double eps,int &counter,int ncycle){
  counter++;
    double lambda = x[0];
    double delta = x[1];
    double delta_s = x[2];
    double nu = x[3];
    // Change the length from a fixed value to a distribution
    double ll = 0;
    for(int n=0; n<ncycle; n++){
        double freq_ct1 = 0;
        double freq_ga1 = 0;
        double freq_ct2 = 0;
        double freq_ga2 = 0;
        for(int i=0; i<bin_num; i++){
            double L = len[i];
            double f = freq_len[i];
            double p1_l = pow(1+lambda,2)*n*nu/(1+(L-2)*nu);
            for(int l=1;l<=std::min(ncycle,n);l++){
                p1_l += lambda*(1+lambda)*pow(1-lambda,l)*(n-l)*nu/(1+(L-2-l)*nu);
                for (int r=1;r<=std::min((double)ncycle,(double)(L-n-1));r++){
                    if (l+r<=ncycle){
                        p1_l += pow(lambda,2)*pow(1-lambda,l+r)*(n-l)*nu/(1+(L-2-l-r)*nu);
                    }
                }
            }
            for(int r=1;r<=std::min((double)ncycle,(double)(L-n-1));r++){
                p1_l += lambda*(1+lambda)*pow(1-lambda,r)*n*nu/(1+(L-2-r)*nu);
            }
            p1_l = p1_l/4;
            double p3_l = 1 - pow(1-lambda,n+1)/2-p1_l;
            double p4_l = pow(1-lambda,n+1)/2;
            
            double p1_r = pow(1+lambda,2)*(L-n-1)*nu/(1+(L-2)*nu);
            for(int r=1;r<=std::min(ncycle,n);r++){
                p1_r += lambda*(1+lambda)*pow(1-lambda,r)*(L-n-1)*nu/(1+(L-2-r)*nu);
                for (int l=1;l<=std::min((double)ncycle,(double)(L-n-1));l++){
                    if (l+r<=ncycle){
                        p1_r += pow(lambda,2)*pow(1-lambda,l+r)*(L-n-1-l)*nu/(1+(L-2-l-r)*nu);
                    }
                }
            }
            for(int l=1;l<=std::min((double)ncycle,(double)(L-n-1));l++){
                p1_r += lambda*(1+lambda)*pow(1-lambda,l)*(L-n-1-l)*nu/(1+(L-2-l)*nu);
            }
            p1_r = p1_r/4;
            double p2_r = pow(1-lambda,n+1)/2;
            double p3_r = 1 - pow(1-lambda,n+1)/2-p1_r;
            freq_ct1 += (p3_l*delta+p4_l*delta_s)*f;
            freq_ga1 += (p1_r*delta+p2_r*delta_s)*f;
            freq_ct2 += (p3_r*delta)*f;
            freq_ga2 += (p1_l*delta)*f;
        }
        freq_ct1 = (1-eps)*freq_ct1;
        freq_ga1 = (1-eps)*freq_ga1;
        freq_ct2 = (1-eps)*freq_ct2;
        freq_ga2 = (1-eps)*freq_ga2;
        double freq_ct3 = freq_ct1*(1-seq_error[n]) + (1-freq_ct1)*seq_error[n]/3;
        double freq_cc3 = (1-freq_ct1)*(1-seq_error[n]) + freq_ct1*seq_error[n]/3;
        double freq_ct4 = freq_ct2*(1-seq_error[2*ncycle-1-n]) + (1-freq_ct2)*seq_error[2*ncycle-1-n]/3;
        double freq_cc4 = (1-freq_ct2)*(1-seq_error[2*ncycle-1-n]) + freq_ct2*seq_error[2*ncycle-1-n]/3;
        double freq_ga3 = freq_ga1*(1-seq_error[2*ncycle-1-n]) + (1-freq_ga1)*seq_error[2*ncycle-1-n]/3;
        double freq_gg3 = (1-freq_ga1)*(1-seq_error[2*ncycle-1-n]) + freq_ga1*seq_error[2*ncycle-1-n]/3;
        double freq_ga4 = freq_ga2*(1-seq_error[n]) + (1-freq_ga2)*seq_error[n]/3;
        double freq_gg4 = (1-freq_ga2)*(1-seq_error[n]) + freq_ga2*seq_error[n]/3;
        double freq[8], count[8];
        freq[0] = freq_ct3; freq[1] = freq_cc3; freq[2] = freq_ct4; freq[3] = freq_cc4;
        freq[4] = freq_ga3; freq[5] = freq_gg3; freq[6] = freq_ga4; freq[7] = freq_gg4;
        count[0] = scale_ct[n]*freq_ct[n]; count[1] = scale_ct[n]*(1-freq_ct[n]);
        count[2] = scale_ct[2*ncycle-1-n]*freq_ct[2*ncycle-1-n]; count[3] = scale_ct[2*ncycle-1-n]*(1-freq_ct[2*ncycle-1-n]);
        count[4] = scale_ga[n]*freq_ga[n]; count[5] = scale_ga[n]*(1-freq_ga[n]);
        count[6] = scale_ga[2*ncycle-1-n]*freq_ga[2*ncycle-1-n]; count[7] = scale_ga[2*ncycle-1-n]*(1-freq_ga[2*ncycle-1-n]);
        for (int j=0;j<8;j++){
            if (freq[j]>0){
                ll += count[j]*log(freq[j]);
            }
	}
    }
    return -ll;
}


// Considering Seq Error + Non-biotin model: symmetric pattern
double loglike_complex3_full_nb(const double *x, double * freq_ct, double * freq_ga, double * scale_ct, double * scale_ga, double * seq_error, int bin_num, double* len, double* freq_len, double eps,int &counter,int ncycle){
  counter++;
    double lambda = x[0];
    double delta = x[1];
    double delta_s = x[2];
    double nu = x[3];
    // Change the length from a fixed value to a distribution
    double ll = 0;
    for(int n=0; n<ncycle; n++){
        double freq_ct1 = 0;
        //double freq_ga1 = 0;
        double freq_ct2 = 0;
        // double freq_ga2 = 0;
        for(int i=0; i<bin_num; i++){
            double L = len[i];
            double f = freq_len[i];
            double p1_l = pow(1+lambda,2)*n*nu/(1+(L-2)*nu);
            for(int l=1;l<=std::min(ncycle,n);l++){
                p1_l += lambda*(1+lambda)*pow(1-lambda,l)*(n-l)*nu/(1+(L-2-l)*nu);
                for (int r=1;r<=std::min((double)ncycle,(double)(L-n-1));r++){
                    if (l+r<=ncycle){
                        p1_l += pow(lambda,2)*pow(1-lambda,l+r)*(n-l)*nu/(1+(L-2-l-r)*nu);
                    }
                }
            }
            for(int r=1;r<=std::min((double)ncycle,(double)(L-n-1));r++){
                p1_l += lambda*(1+lambda)*pow(1-lambda,r)*n*nu/(1+(L-2-r)*nu);
            }
            p1_l = p1_l/4;
            double p3_l = 1 - pow(1-lambda,n+1)/2-p1_l;
            double p4_l = pow(1-lambda,n+1)/2;
            
            double p1_r = pow(1+lambda,2)*(L-n-1)*nu/(1+(L-2)*nu);
            for(int r=1;r<=std::min(ncycle,n);r++){
                p1_r += lambda*(1+lambda)*pow(1-lambda,r)*(L-n-1)*nu/(1+(L-2-r)*nu);
                for (int l=1;l<=std::min((double)ncycle,(double)(L-n-1));l++){
                    if (l+r<=ncycle){
                        p1_r += pow(lambda,2)*pow(1-lambda,l+r)*(L-n-1-l)*nu/(1+(L-2-l-r)*nu);
                    }
                }
            }
            for(int l=1;l<=std::min((double)ncycle,(double)(L-n-1));l++){
                p1_r += lambda*(1+lambda)*pow(1-lambda,l)*(L-n-1-l)*nu/(1+(L-2-l)*nu);
            }
            p1_r = p1_r/4;
            double p2_r = pow(1-lambda,n+1)/2;
            double p3_r = 1 - pow(1-lambda,n+1)/2-p1_r;
            double dd1 = ((p1_r+p3_l)/2*delta+(p2_r+p4_l)/2*delta_s)*f; //Lateral increments 1 for C to T (5') and G to A (3')
            double dd2 = (p1_l+p3_r)/2*delta*f; //Lateral increments 2 for C to T (3') and G to A (5')
            //freq_ct1 += (p3_l*delta+p4_l*delta_s)*f;
            //freq_ga1 += (p1_r*delta+p2_r*delta_s)*f;
            // freq_ct2 += (p3_r*delta)*f;
            // freq_ga2 += (p1_l*delta)*f;
            freq_ct1 += dd1;
            freq_ct2 += dd2;
        }
        freq_ct1 = (1-eps)*freq_ct1;
        freq_ct2 = (1-eps)*freq_ct2;
        double freq_ga1 = freq_ct1;
        double freq_ga2 = freq_ct2;
        double freq_ct3 = freq_ct1*(1-seq_error[n]) + (1-freq_ct1)*seq_error[n]/3;
        double freq_cc3 = (1-freq_ct1)*(1-seq_error[n]) + freq_ct1*seq_error[n]/3;
        double freq_ct4 = freq_ct2*(1-seq_error[2*ncycle-1-n]) + (1-freq_ct2)*seq_error[2*ncycle-1-n]/3;
        double freq_cc4 = (1-freq_ct2)*(1-seq_error[2*ncycle-1-n]) + freq_ct2*seq_error[2*ncycle-1-n]/3;
        double freq_ga3 = freq_ga1*(1-seq_error[2*ncycle-1-n]) + (1-freq_ga1)*seq_error[2*ncycle-1-n]/3;
        double freq_gg3 = (1-freq_ga1)*(1-seq_error[2*ncycle-1-n]) + freq_ga1*seq_error[2*ncycle-1-n]/3;
        double freq_ga4 = freq_ga2*(1-seq_error[n]) + (1-freq_ga2)*seq_error[n]/3;
        double freq_gg4 = (1-freq_ga2)*(1-seq_error[n]) + freq_ga2*seq_error[n]/3;
        double freq[8], count[8];
        freq[0] = freq_ct3; freq[1] = freq_cc3; freq[2] = freq_ct4; freq[3] = freq_cc4;
        freq[4] = freq_ga3; freq[5] = freq_gg3; freq[6] = freq_ga4; freq[7] = freq_gg4;
        count[0] = scale_ct[n]*freq_ct[n]; count[1] = scale_ct[n]*(1-freq_ct[n]);
        count[2] = scale_ct[2*ncycle-1-n]*freq_ct[2*ncycle-1-n]; count[3] = scale_ct[2*ncycle-1-n]*(1-freq_ct[2*ncycle-1-n]);
        count[4] = scale_ga[n]*freq_ga[n]; count[5] = scale_ga[n]*(1-freq_ga[n]);
        count[6] = scale_ga[2*ncycle-1-n]*freq_ga[2*ncycle-1-n]; count[7] = scale_ga[2*ncycle-1-n]*(1-freq_ga[2*ncycle-1-n]);
        for (int j=0;j<8;j++){
            if (freq[j]>0){
                ll += count[j]*log(freq[j]);
            }
	}
    }
    return -ll;
}

double b_loglike_complex3_full(const double *x, const void *ptr){
  
  wrap_one *wo =(wrap_one *) ptr;
  return loglike_complex3_full_b(x, wo->freq_ct, wo->freq_ga, wo->scale_ct, wo->scale_ga, wo->seq_error, wo->bin_num, wo->bin_frag_len, wo->bin_frag_freq, wo->contam_eps,wo->counter[0],wo->ncycle);
}

double nb_loglike_complex3_full(const double *x, const void *ptr){
  wrap_one *wo =( wrap_one *) ptr;
  return loglike_complex3_full_nb(x, wo->freq_ct, wo->freq_ga, wo->scale_ct, wo->scale_ga, wo->seq_error, wo->bin_num, wo->bin_frag_len, wo->bin_frag_freq, wo->contam_eps,wo->counter[0],wo->ncycle);
}

void loglike_complex3_grad_full_b(const double *x,double *y, double * freq_ct, double * freq_ga, double * scale_ct, double * scale_ga, double * seq_error, int bin_num, double* len, double* freq_len, double eps,int &counter,int ncycle){
  counter++;
    double lambda = x[0];
    double delta = x[1];
    double delta_s = x[2];
    double nu = x[3];
    y[0] = 0;
    y[1] = 0;
    y[2] = 0;
    y[3] = 0;
    for(int n=0; n<ncycle; n++){
        double freq_ct1= 0;
        double freq_ct1_lambda= 0;
        double freq_ct1_nv= 0;
        double freq_ga1 = 0;
        double freq_ga1_lambda = 0;
        double freq_ga1_nv = 0;
        double freq_ct2= 0;
        double freq_ct2_lambda = 0;
        double freq_ct2_nv = 0;
        double freq_ga2= 0;
        double freq_ga2_lambda = 0;
        double freq_ga2_nv = 0;
        double pf3_l = 0;
        double pf4_l = 0;
        double pf1_r = 0;
        double pf2_r = 0;
        double pf3_r = 0;
        double pf1_l = 0;
        for(int i=0; i<bin_num; i++){
            double L = len[i];
            double f = freq_len[i];
            double p1_l = pow(1+lambda,2)*n*nu/(1+(L-2)*nu); //double p1_l = pow(1+lambda,2)*(n+1)*nu/(1+(L-2)*nu);
            double p1_l_lambda = 2*(1+lambda)*n*nu/(1+(L-2)*nu);
            double p1_l_nv = pow(1+lambda,2)*n/pow(1+(L-2)*nu,2);
            for(int l=1;l<=std::min(ncycle,n);l++){
                p1_l += lambda*(1+lambda)*pow(1-lambda,l)*(n-l)*nu/(1+(L-2-l)*nu); //p1_l += lambda*(1+lambda)*pow(1-lambda,l)*(n-l)*nu/(1+(L-2-l)*nu);
                p1_l_lambda += ((1+2*lambda)*pow(1-lambda,l)-l*lambda*(1+lambda)*pow(1-lambda,l-1))*(n-l)*nu/(1+(L-2-l)*nu);
                p1_l_nv += lambda*(1+lambda)*pow(1-lambda,l)*(n-l)/pow(1+(L-2-l)*nu,2);
                for (int r=1;r<=std::min((double)ncycle,(double)(L-n-1));r++){
                    if (l+r<=ncycle){
                        p1_l += pow(lambda,2)*pow(1-lambda,l+r)*(n-l)*nu/(1+(L-2-l-r)*nu); //p1_l += pow(lambda,2)*pow(1-lambda,l+r)*(n-l)*nu/(1+(L-2-l-r)*nu);
                        p1_l_lambda += (2*lambda*pow(1-lambda,l+r)-(l+r)*pow(lambda,2)*pow(1-lambda,l+r-1))*(n-l)*nu/(1+(L-2-l-r)*nu);
                        p1_l_nv += pow(lambda,2)*pow(1-lambda,l+r)*(n-l)/pow(1+(L-2-l-r)*nu,2);
                    }
                }
            }
            for(int r=1;r<=std::min((double)ncycle,(double)(L-n-1));r++){
                p1_l += lambda*(1+lambda)*pow(1-lambda,r)*n*nu/(1+(L-2-r)*nu); // p1_l += lambda*(1+lambda)*pow(1-lambda,r)*n*nu/(1+(L-2-r)*nu);
                p1_l_lambda += ((1+2*lambda)*pow(1-lambda,r)-r*lambda*(1+lambda)*pow(1-lambda,r-1))*n*nu/(1+(L-2-r)*nu);
                p1_l_nv += lambda*(1+lambda)*pow(1-lambda,r)*n/pow(1+(L-2-r)*nu,2);
            }
            p1_l = p1_l/4;
            p1_l_lambda = p1_l_lambda/4;
            p1_l_nv = p1_l_nv/4;
            double p3_l = 1 - pow(1-lambda,n+1)/2-p1_l;
            double p3_l_lambda = (n+1)*pow(1-lambda,n)/2-p1_l_lambda;
            double p3_l_nv = -p1_l_nv;
            double p4_l = pow(1-lambda,n+1)/2;
            double p4_l_lambda = -(n+1)*pow(1-lambda,n)/2;
            double p4_l_nv = 0;
            
            double p1_r = pow(1+lambda,2)*(L-n-1)*nu/(1+(L-2)*nu); // p1_r = pow(1+lambda,2)*(L-n)*nu/(1+(L-2)*nu);
            double p1_r_lambda = 2*(1+lambda)*(L-n-1)*nu/(1+(L-2)*nu);
            double p1_r_nv = pow(1+lambda,2)*(L-n-1)/pow(1+(L-2)*nu,2);
            for(int r=1;r<=std::min(ncycle,n);r++){
                p1_r += lambda*(1+lambda)*pow(1-lambda,r)*(L-n-1)*nu/(1+(L-2-r)*nu); // p1_r += lambda*(1+lambda)*pow(1-lambda,r)*(L-n-1-r)*nu/(1+(L-2-r)*nu);
                p1_r_lambda += ((1+2*lambda)*pow(1-lambda,r)-r*lambda*(1+lambda)*pow(1-lambda,r-1))*(L-n-1)*nu/(1+(L-2-r)*nu);
                p1_r_nv += lambda*(1+lambda)*pow(1-lambda,r)*(L-n-1)/pow(1+(L-2-r)*nu,2);
                for (int l=1;l<=std::min((double)ncycle,(double)(L-n-1));l++){
                    if (l+r<=ncycle){
                        p1_r += pow(lambda,2)*pow(1-lambda,l+r)*(L-n-1-l)*nu/(1+(L-2-l-r)*nu); // p1_r += pow(lambda,2)*pow(1-lambda,l+r)*(L-n-1-r)*nu/(1+(L-2-l-r)*nu);
                        p1_r_lambda += (2*lambda*pow(1-lambda,l+r)-(l+r)*pow(lambda,2)*pow(1-lambda,l+r-1))*(L-n-1-l)*nu/(1+(L-2-l-r)*nu);
                        p1_r_nv += pow(lambda,2)*pow(1-lambda,l+r)*(L-n-1-l)/pow(1+(L-2-l-r)*nu,2);
                    }
                }
            }
            for(int l=1;l<=std::min((double)ncycle,(double)(L-n-1));l++){
                p1_r += lambda*(1+lambda)*pow(1-lambda,l)*(L-n-1-l)*nu/(1+(L-2-l)*nu); // p1_r += lambda*(1+lambda)*pow(1-lambda,l)*(L-n-1)*nu/(1+(L-2-l)*nu);
                p1_r_lambda += ((1+2*lambda)*pow(1-lambda,l)-l*lambda*(1+lambda)*pow(1-lambda,l-1))*(L-n-1-l)*nu/(1+(L-2-l)*nu);
                p1_r_nv += lambda*(1+lambda)*pow(1-lambda,l)*(L-n-1-l)/pow(1+(L-2-l)*nu,2);
            }
            p1_r = p1_r/4;
            p1_r_lambda = p1_r_lambda/4;
            p1_r_nv = p1_r_nv/4;
            double p2_r = pow(1-lambda,n+1)/2;
            double p2_r_lambda = -(n+1)*pow(1-lambda,n)/2;
            double p2_r_nv = 0;
            double p3_r = 1 - pow(1-lambda,n+1)/2-p1_r;
            double p3_r_lambda = (n+1)*pow(1-lambda,n)/2-p1_r_lambda;
            double p3_r_nv = -p1_r_nv;
            pf3_l += p3_l*f;
            pf4_l += p4_l*f;
            pf1_r += p1_r*f;
            pf2_r += p2_r*f;
            pf3_r += p3_r*f;
            pf1_l += p1_l*f;
            freq_ct1 += (p3_l*delta+p4_l*delta_s)*f;
            freq_ct1_lambda += (p3_l_lambda*delta+p4_l_lambda*delta_s)*f;
            freq_ct1_nv += (p3_l_nv*delta+p4_l_nv*delta_s)*f;
            freq_ga1 += (p1_r*delta+p2_r*delta_s)*f;
            freq_ga1_lambda += (p1_r_lambda*delta+p2_r_lambda*delta_s)*f;
            freq_ga1_nv += (p1_r_nv*delta+p2_r_nv*delta_s)*f;
            freq_ct2 += (p3_r*delta)*f;
            freq_ct2_lambda += (p3_r_lambda*delta)*f;
            freq_ct2_nv += (p3_r_nv*delta)*f;
            freq_ga2 += (p1_l*delta)*f;
            freq_ga2_lambda += (p1_l_lambda*delta)*f;
            freq_ga2_nv += (p1_l_nv*delta)*f;
        }
        freq_ct1 = (1-eps)*freq_ct1;
        freq_ct1_lambda = (1-eps)*freq_ct1_lambda;
        freq_ct1_nv = (1-eps)*freq_ct1_nv;
        freq_ct2 = (1-eps)*freq_ct2;
        freq_ct2_lambda = (1-eps)*freq_ct2_lambda;
        freq_ct2_nv = (1-eps)*freq_ct2_nv;
        freq_ga1 = (1-eps)*freq_ga1;
        freq_ga1_lambda = (1-eps)*freq_ga1_lambda;
        freq_ga1_nv = (1-eps)*freq_ga1_nv;
        freq_ga2 = (1-eps)*freq_ga2;
        freq_ga2_lambda = (1-eps)*freq_ga2_lambda;
        freq_ga2_nv = (1-eps)*freq_ga2_nv;
        pf3_l = (1-eps)*pf3_l;
        pf4_l = (1-eps)*pf4_l;
        pf1_r = (1-eps)*pf1_r;
        pf2_r = (1-eps)*pf2_r;
        pf3_r = (1-eps)*pf3_r;
        pf1_l = (1-eps)*pf1_l;
        
        double freq_ct3 = freq_ct1*(1-seq_error[n]) + (1-freq_ct1)*seq_error[n]/3;
        double freq_cc3 = (1-freq_ct1)*(1-seq_error[n]) + freq_ct1*seq_error[n]/3;
        double freq_ct4 = freq_ct2*(1-seq_error[2*ncycle-1-n]) + (1-freq_ct2)*seq_error[2*ncycle-1-n]/3;
        double freq_cc4 = (1-freq_ct2)*(1-seq_error[2*ncycle-1-n]) + freq_ct2*seq_error[2*ncycle-1-n]/3;
        double freq_ga3 = freq_ga1*(1-seq_error[2*ncycle-1-n]) + (1-freq_ga1)*seq_error[2*ncycle-1-n]/3;
        double freq_gg3 = (1-freq_ga1)*(1-seq_error[2*ncycle-1-n]) + freq_ga1*seq_error[2*ncycle-1-n]/3;
        double freq_ga4 = freq_ga2*(1-seq_error[n]) + (1-freq_ga2)*seq_error[n]/3;
        double freq_gg4 = (1-freq_ga2)*(1-seq_error[n]) + freq_ga2*seq_error[n]/3;
        double freq_ct3_lambda = freq_ct1_lambda*(1-4.0/3.0*seq_error[n]); //double freqCC3_lambda =-freq_ct1_lambda*(1-4.0/3.0*seq_error[n]);
        double freq_ct4_lambda = freq_ct2_lambda*(1-4.0/3.0*seq_error[2*ncycle-1-n]); //double freqCC4_lambda =-freq_ct2_lambda*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double freq_ga3_lambda = freq_ga1_lambda*(1-4.0/3.0*seq_error[2*ncycle-1-n]); //double freqGG3_lambda =-freq_ga1_lambda*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double freq_ga4_lambda = freq_ga2_lambda*(1-4.0/3.0*seq_error[n]); //double freqGG4_lambda =-freq_ga2_lambda*(1-4.0/3.0*seq_error[n]);
        double freq_ct3_nv = freq_ct1_nv*(1-4.0/3.0*seq_error[n]); //double freqCC3_nv =-freq_ct1_nv*(1-4.0/3.0*seq_error[n]);
        double freq_ct4_nv = freq_ct2_nv*(1-4.0/3.0*seq_error[2*ncycle-1-n]); //double freqCC4_nv =-freq_ct2_nv*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double freq_ga3_nv = freq_ga1_nv*(1-4.0/3.0*seq_error[2*ncycle-1-n]); //double freqGG3_nv =-freq_ga1_nv*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double freq_ga4_nv = freq_ga2_nv*(1-4.0/3.0*seq_error[n]); //double freqGG4_nv =-freq_ga2_nv*(1-4.0/3.0*seq_error[n]);
        
        
        double pf3_l1 = pf3_l*(1-4.0/3.0*seq_error[n]); // d freq_ct3/d delta
        double pf3_r1 = pf3_r*(1-4.0/3.0*seq_error[2*ncycle-1-n]); // d freq_ct4/d delta
        double pf1_r1 = pf1_r*(1-4.0/3.0*seq_error[2*ncycle-1-n]); // d freq_ga3/d delta
        double pf1_l1 = pf1_l*(1-4.0/3.0*seq_error[n]); // d freq_ga4/d delta
        double pf4_l1 = pf4_l*(1-4.0/3.0*seq_error[n]); // d freq_ct3/d delta_s
        double pf2_r1 = pf2_r*(1-4.0/3.0*seq_error[2*ncycle-1-n]); // d freq_ga3/ d delta_s
        
        double freq[8], freq_lambda[8], freq_delta[8], freq_deltas[8], freq_nv[8], count[8];
        freq[0] = freq_ct3; freq[1] = freq_cc3; freq[2] = freq_ct4; freq[3] = freq_cc4;
        freq[4] = freq_ga3; freq[5] = freq_gg3; freq[6] = freq_ga4; freq[7] = freq_gg4;
        freq_lambda[0] = freq_ct3_lambda; freq_lambda[1] = -freq_ct3_lambda; freq_lambda[2] = freq_ct4_lambda; freq_lambda[3] = -freq_ct4_lambda;
        freq_lambda[4] = freq_ga3_lambda; freq_lambda[5] = -freq_ga3_lambda; freq_lambda[6] = freq_ga4_lambda; freq_lambda[7] = -freq_ga4_lambda;
        freq_delta[0] = pf3_l1; freq_delta[1] = -pf3_l1; freq_delta[2] = pf3_r1; freq_delta[3] = -pf3_r1;
        freq_delta[4] = pf1_r1; freq_delta[5] = -pf1_r1; freq_delta[6] = pf1_l1; freq_delta[7] = -pf1_l1;
        freq_deltas[0] = pf4_l1; freq_deltas[1] = -pf4_l1; freq_deltas[2] = 0; freq_deltas[3] = 0;
        freq_deltas[4] = pf2_r1; freq_deltas[5] = -pf2_r1; freq_deltas[6] = 0; freq_deltas[7] = 0;
        freq_nv[0] = freq_ct3_nv; freq_nv[1] = -freq_ct3_nv; freq_nv[2] = freq_ct4_nv; freq_nv[3] = -freq_ct4_nv;
        freq_nv[4] = freq_ga3_nv; freq_nv[5] = -freq_ga3_nv; freq_nv[6] = freq_ga4_nv; freq_nv[7] = -freq_ga4_nv;
        count[0] = scale_ct[n]*freq_ct[n]; count[1] = scale_ct[n]*(1-freq_ct[n]);
        count[2] = scale_ct[2*ncycle-1-n]*freq_ct[2*ncycle-1-n]; count[3] = scale_ct[2*ncycle-1-n]*(1-freq_ct[2*ncycle-1-n]);
        count[4] = scale_ga[n]*freq_ga[n]; count[5] = scale_ga[n]*(1-freq_ga[n]);
        count[6] = scale_ga[2*ncycle-1-n]*freq_ga[2*ncycle-1-n]; count[7] = scale_ga[2*ncycle-1-n]*(1-freq_ga[2*ncycle-1-n]);
        for (int j=0;j<8;j++){
            if (freq[j]>0){
                y[0] -= count[j]/freq[j]*freq_lambda[j]; // Derivative of lambda
                y[1] -= count[j]/freq[j]*freq_delta[j]; // Derivative of delta
                y[2] -= count[j]/freq[j]*freq_deltas[j]; // Derivative of delta_s
                y[3] -= count[j]/freq[j]*freq_nv[j]; // Derivative of nv
            }
        }
    }
}

void loglike_complex3_grad_full_nb(const double *x,double *y, double * freq_ct, double * freq_ga, double * scale_ct, double * scale_ga, double * seq_error, int bin_num, double* len, double* freq_len, double eps,int &counter,int ncycle){
  counter++;
    double lambda = x[0];
    double delta = x[1];
    double delta_s = x[2];
    double nu = x[3];
    y[0] = 0;
    y[1] = 0;
    y[2] = 0;
    y[3] = 0;
    for(int n=0; n<ncycle; n++){
        double freq_ct1= 0;
        double freq_ct1_lambda= 0;
        double freq_ct1_nv= 0;
        double freq_ct2= 0;
        double freq_ct2_lambda = 0;
        double freq_ct2_nv = 0;
        // double freq_ga1 = 0;
        // double freq_ga1_lambda = 0;
        // double freq_ga1_nv = 0;
        // double freq_ga2= 0;
        // double freq_ga2_lambda = 0;
        // double freq_ga2_nv = 0;
        double pf3_l = 0;
        double pf4_l = 0;
        double pf1_r = 0;
        double pf2_r = 0;
        double pf3_r = 0;
        double pf1_l = 0;
        for(int i=0; i<bin_num; i++){
            double L = len[i];
            double f = freq_len[i];
            double p1_l = pow(1+lambda,2)*n*nu/(1+(L-2)*nu); //double p1_l = pow(1+lambda,2)*(n+1)*nu/(1+(L-2)*nu);
            double p1_l_lambda = 2*(1+lambda)*n*nu/(1+(L-2)*nu);
            double p1_l_nv = pow(1+lambda,2)*n/pow(1+(L-2)*nu,2);
            for(int l=1;l<=std::min(ncycle,n);l++){
                p1_l += lambda*(1+lambda)*pow(1-lambda,l)*(n-l)*nu/(1+(L-2-l)*nu); //p1_l += lambda*(1+lambda)*pow(1-lambda,l)*(n-l)*nu/(1+(L-2-l)*nu);
                p1_l_lambda += ((1+2*lambda)*pow(1-lambda,l)-l*lambda*(1+lambda)*pow(1-lambda,l-1))*(n-l)*nu/(1+(L-2-l)*nu);
                p1_l_nv += lambda*(1+lambda)*pow(1-lambda,l)*(n-l)/pow(1+(L-2-l)*nu,2);
                for (int r=1;r<=std::min((double)ncycle,(double)(L-n-1));r++){
                    if (l+r<=ncycle){
                        p1_l += pow(lambda,2)*pow(1-lambda,l+r)*(n-l)*nu/(1+(L-2-l-r)*nu); //p1_l += pow(lambda,2)*pow(1-lambda,l+r)*(n-l)*nu/(1+(L-2-l-r)*nu);
                        p1_l_lambda += (2*lambda*pow(1-lambda,l+r)-(l+r)*pow(lambda,2)*pow(1-lambda,l+r-1))*(n-l)*nu/(1+(L-2-l-r)*nu);
                        p1_l_nv += pow(lambda,2)*pow(1-lambda,l+r)*(n-l)/pow(1+(L-2-l-r)*nu,2);
                    }
                }
            }
            for(int r=1;r<=std::min((double)ncycle,(double)(L-n-1));r++){
                p1_l += lambda*(1+lambda)*pow(1-lambda,r)*n*nu/(1+(L-2-r)*nu); // p1_l += lambda*(1+lambda)*pow(1-lambda,r)*n*nu/(1+(L-2-r)*nu);
                p1_l_lambda += ((1+2*lambda)*pow(1-lambda,r)-r*lambda*(1+lambda)*pow(1-lambda,r-1))*n*nu/(1+(L-2-r)*nu);
                p1_l_nv += lambda*(1+lambda)*pow(1-lambda,r)*n/pow(1+(L-2-r)*nu,2);
            }
            p1_l = p1_l/4;
            p1_l_lambda = p1_l_lambda/4;
            p1_l_nv = p1_l_nv/4;
            double p3_l = 1 - pow(1-lambda,n+1)/2-p1_l;
            double p3_l_lambda = (n+1)*pow(1-lambda,n)/2-p1_l_lambda;
            double p3_l_nv = -p1_l_nv;
            double p4_l = pow(1-lambda,n+1)/2;
            double p4_l_lambda = -(n+1)*pow(1-lambda,n)/2;
            double p4_l_nv = 0;
            
            double p1_r = pow(1+lambda,2)*(L-n-1)*nu/(1+(L-2)*nu); // p1_r = pow(1+lambda,2)*(L-n)*nu/(1+(L-2)*nu);
            double p1_r_lambda = 2*(1+lambda)*(L-n-1)*nu/(1+(L-2)*nu);
            double p1_r_nv = pow(1+lambda,2)*(L-n-1)/pow(1+(L-2)*nu,2);
            for(int r=1;r<=std::min(ncycle,n);r++){
                p1_r += lambda*(1+lambda)*pow(1-lambda,r)*(L-n-1)*nu/(1+(L-2-r)*nu); // p1_r += lambda*(1+lambda)*pow(1-lambda,r)*(L-n-1-r)*nu/(1+(L-2-r)*nu);
                p1_r_lambda += ((1+2*lambda)*pow(1-lambda,r)-r*lambda*(1+lambda)*pow(1-lambda,r-1))*(L-n-1)*nu/(1+(L-2-r)*nu);
                p1_r_nv += lambda*(1+lambda)*pow(1-lambda,r)*(L-n-1)/pow(1+(L-2-r)*nu,2);
                for (int l=1;l<=std::min((double)ncycle,(double)(L-n-1));l++){
                    if (l+r<=ncycle){
                        p1_r += pow(lambda,2)*pow(1-lambda,l+r)*(L-n-1-l)*nu/(1+(L-2-l-r)*nu); // p1_r += pow(lambda,2)*pow(1-lambda,l+r)*(L-n-1-r)*nu/(1+(L-2-l-r)*nu);
                        p1_r_lambda += (2*lambda*pow(1-lambda,l+r)-(l+r)*pow(lambda,2)*pow(1-lambda,l+r-1))*(L-n-1-l)*nu/(1+(L-2-l-r)*nu);
                        p1_r_nv += pow(lambda,2)*pow(1-lambda,l+r)*(L-n-1-l)/pow(1+(L-2-l-r)*nu,2);
                    }
                }
            }
            for(int l=1;l<=std::min((double)ncycle,(double)(L-n-1));l++){
                p1_r += lambda*(1+lambda)*pow(1-lambda,l)*(L-n-1-l)*nu/(1+(L-2-l)*nu); // p1_r += lambda*(1+lambda)*pow(1-lambda,l)*(L-n-1)*nu/(1+(L-2-l)*nu);
                p1_r_lambda += ((1+2*lambda)*pow(1-lambda,l)-l*lambda*(1+lambda)*pow(1-lambda,l-1))*(L-n-1-l)*nu/(1+(L-2-l)*nu);
                p1_r_nv += lambda*(1+lambda)*pow(1-lambda,l)*(L-n-1-l)/pow(1+(L-2-l)*nu,2);
            }
            p1_r = p1_r/4;
            p1_r_lambda = p1_r_lambda/4;
            p1_r_nv = p1_r_nv/4;
            double p2_r = pow(1-lambda,n+1)/2;
            double p2_r_lambda = -(n+1)*pow(1-lambda,n)/2;
            double p2_r_nv = 0;
            double p3_r = 1 - pow(1-lambda,n+1)/2-p1_r;
            double p3_r_lambda = (n+1)*pow(1-lambda,n)/2-p1_r_lambda;
            double p3_r_nv = -p1_r_nv;
            pf3_l += p3_l*f;
            pf4_l += p4_l*f;
            pf1_r += p1_r*f;
            pf2_r += p2_r*f;
            pf3_r += p3_r*f;
            pf1_l += p1_l*f;
            double dd1 = ((p1_r+p3_l)/2*delta+(p2_r+p4_l)/2*delta_s)*f;
            double dd1_lambda = ((p1_r_lambda+p3_l_lambda)/2*delta+(p2_r_lambda+p4_l_lambda)/2*delta_s)*f;
            double dd1_nv = ((p1_r_nv+p3_l_nv)/2*delta+(p2_r_nv+p4_l_nv)/2*delta_s)*f;
            double dd2 = (p1_l+p3_r)/2*delta*f;
            double dd2_lambda = (p1_l_lambda+p3_r_lambda)/2*delta*f;
            double dd2_nv = (p1_l_nv+p3_r_nv)/2*delta*f;
            freq_ct1 += dd1;
            freq_ct1_lambda += dd1_lambda;
            freq_ct1_nv += dd1_nv;
            freq_ct2 += dd2;
            freq_ct2_lambda += dd2_lambda;
            freq_ct2_nv += dd2_nv;
          
        }
        freq_ct1 = (1-eps)*freq_ct1;
        freq_ct1_lambda = (1-eps)*freq_ct1_lambda;
        freq_ct1_nv = (1-eps)*freq_ct1_nv;
        freq_ct2 = (1-eps)*freq_ct2;
        freq_ct2_lambda = (1-eps)*freq_ct2_lambda;
        freq_ct2_nv = (1-eps)*freq_ct2_nv;
        pf3_l = (1-eps)*pf3_l;
        pf4_l = (1-eps)*pf4_l;
        pf1_r = (1-eps)*pf1_r;
        pf2_r = (1-eps)*pf2_r;
        pf3_r = (1-eps)*pf3_r;
        pf1_l = (1-eps)*pf1_l;
        
        double freq_ga1 = freq_ct1;
        double freq_ga1_lambda = freq_ct1_lambda;
        double freq_ga1_nv = freq_ct1_nv;
        double freq_ga2 = freq_ct2;
        double freq_ga2_lambda = freq_ct2_lambda;
        double freq_ga2_nv = freq_ct2_nv;
        // double freq_ga2 = 0;
        // double freq_ga2_lambda = 0;
        // double freq_ga2_nv = 0;
        double freq_ct3 = freq_ct1*(1-seq_error[n]) + (1-freq_ct1)*seq_error[n]/3;
        double freq_cc3 = (1-freq_ct1)*(1-seq_error[n]) + freq_ct1*seq_error[n]/3;
        double freq_ct4 = freq_ct2*(1-seq_error[2*ncycle-1-n]) + (1-freq_ct2)*seq_error[2*ncycle-1-n]/3;
        double freq_cc4 = (1-freq_ct2)*(1-seq_error[2*ncycle-1-n]) + freq_ct2*seq_error[2*ncycle-1-n]/3;
        double freq_ga3 = freq_ga1*(1-seq_error[2*ncycle-1-n]) + (1-freq_ga1)*seq_error[2*ncycle-1-n]/3;
        double freq_gg3 = (1-freq_ga1)*(1-seq_error[2*ncycle-1-n]) + freq_ga1*seq_error[2*ncycle-1-n]/3;
        double freq_ga4 = freq_ga2*(1-seq_error[n]) + (1-freq_ga2)*seq_error[n]/3;
        double freq_gg4 = (1-freq_ga2)*(1-seq_error[n]) + freq_ga2*seq_error[n]/3;
        double freq_ct3_lambda = freq_ct1_lambda*(1-4.0/3.0*seq_error[n]); //double freqCC3_lambda =-freq_ct1_lambda*(1-4.0/3.0*seq_error[n]);
        double freq_ct4_lambda = freq_ct2_lambda*(1-4.0/3.0*seq_error[2*ncycle-1-n]); //double freqCC4_lambda =-freq_ct2_lambda*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double freq_ga3_lambda = freq_ga1_lambda*(1-4.0/3.0*seq_error[2*ncycle-1-n]); //double freqGG3_lambda =-freq_ga1_lambda*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double freq_ga4_lambda = freq_ga2_lambda*(1-4.0/3.0*seq_error[n]); //double freqGG4_lambda =-freq_ga2_lambda*(1-4.0/3.0*seq_error[n]);
        double freq_ct3_nv = freq_ct1_nv*(1-4.0/3.0*seq_error[n]); //double freqCC3_nv =-freq_ct1_nv*(1-4.0/3.0*seq_error[n]);
        double freq_ct4_nv = freq_ct2_nv*(1-4.0/3.0*seq_error[2*ncycle-1-n]); //double freqCC4_nv =-freq_ct2_nv*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double freq_ga3_nv = freq_ga1_nv*(1-4.0/3.0*seq_error[2*ncycle-1-n]); //double freqGG3_nv =-freq_ga1_nv*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double freq_ga4_nv = freq_ga2_nv*(1-4.0/3.0*seq_error[n]); //double freqGG4_nv =-freq_ga2_nv*(1-4.0/3.0*seq_error[n]);
        
        double pf3_l1 = (pf1_r+pf3_l)/2*(1-4.0/3.0*seq_error[n]); // d freq_ct3/d delta
        double pf3_r1 = (pf1_l+pf3_r)/2*(1-4.0/3.0*seq_error[2*ncycle-1-n]); // d freq_ct4/d delta
        double pf1_r1 = (pf1_r+pf3_l)/2*(1-4.0/3.0*seq_error[2*ncycle-1-n]); // d freq_ga3/d delta
        double pf1_l1 = (pf1_l+pf3_r)/2*(1-4.0/3.0*seq_error[n]); // d freq_ga4/d delta
        double pf4_l1 = (pf2_r+pf4_l)/2*(1-4.0/3.0*seq_error[n]); // d freq_ct3/d delta_s
        double pf2_r1 = (pf2_r+pf4_l)/2*(1-4.0/3.0*seq_error[2*ncycle-1-n]); // d freq_ga3/ d delta_s
        
        double freq[8], freq_lambda[8], freq_delta[8], freq_deltas[8], freq_nv[8], count[8];
        freq[0] = freq_ct3; freq[1] = freq_cc3; freq[2] = freq_ct4; freq[3] = freq_cc4;
        freq[4] = freq_ga3; freq[5] = freq_gg3; freq[6] = freq_ga4; freq[7] = freq_gg4;
        freq_lambda[0] = freq_ct3_lambda; freq_lambda[1] = -freq_ct3_lambda; freq_lambda[2] = freq_ct4_lambda; freq_lambda[3] = -freq_ct4_lambda;
        freq_lambda[4] = freq_ga3_lambda; freq_lambda[5] = -freq_ga3_lambda; freq_lambda[6] = freq_ga4_lambda; freq_lambda[7] = -freq_ga4_lambda;
        freq_delta[0] = pf3_l1; freq_delta[1] = -pf3_l1; freq_delta[2] = pf3_r1; freq_delta[3] = -pf3_r1;
        freq_delta[4] = pf1_r1; freq_delta[5] = -pf1_r1; freq_delta[6] = pf1_l1; freq_delta[7] = -pf1_l1;
        freq_deltas[0] = pf4_l1; freq_deltas[1] = -pf4_l1; freq_deltas[2] = 0; freq_deltas[3] = 0;
        freq_deltas[4] = pf2_r1; freq_deltas[5] = -pf2_r1; freq_deltas[6] = 0; freq_deltas[7] = 0;
        freq_nv[0] = freq_ct3_nv; freq_nv[1] = -freq_ct3_nv; freq_nv[2] = freq_ct4_nv; freq_nv[3] = -freq_ct4_nv;
        freq_nv[4] = freq_ga3_nv; freq_nv[5] = -freq_ga3_nv; freq_nv[6] = freq_ga4_nv; freq_nv[7] = -freq_ga4_nv;
        count[0] = scale_ct[n]*freq_ct[n]; count[1] = scale_ct[n]*(1-freq_ct[n]);
        count[2] = scale_ct[2*ncycle-1-n]*freq_ct[2*ncycle-1-n]; count[3] = scale_ct[2*ncycle-1-n]*(1-freq_ct[2*ncycle-1-n]);
        count[4] = scale_ga[n]*freq_ga[n]; count[5] = scale_ga[n]*(1-freq_ga[n]);
        count[6] = scale_ga[2*ncycle-1-n]*freq_ga[2*ncycle-1-n]; count[7] = scale_ga[2*ncycle-1-n]*(1-freq_ga[2*ncycle-1-n]);
        for (int j=0;j<8;j++){
            if (freq[j]>0){
                y[0] -= count[j]/freq[j]*freq_lambda[j]; // Derivative of lambda
                y[1] -= count[j]/freq[j]*freq_delta[j]; // Derivative of delta
                y[2] -= count[j]/freq[j]*freq_deltas[j]; // Derivative of delta_s
                y[3] -= count[j]/freq[j]*freq_nv[j]; // Derivative of nv
            }
        }
       
    }
}


void b_loglike_complex3_grad_full(const double *x,double *y,const void *ptr){
  wrap_one *wo =( wrap_one *) ptr;
  loglike_complex3_grad_full_b(x, y, wo->freq_ct, wo->freq_ga, wo->scale_ct, wo->scale_ga, wo->seq_error, wo->bin_num, wo->bin_frag_len, wo->bin_frag_freq, wo->contam_eps,wo->counter[1],wo->ncycle);
}

void nb_loglike_complex3_grad_full(const double *x,double *y,const void *ptr){
  wrap_one *wo =(wrap_one *) ptr;
  loglike_complex3_grad_full_nb(x, y, wo->freq_ct, wo->freq_ga, wo->scale_ct, wo->scale_ga, wo->seq_error, wo->bin_num, wo->bin_frag_len, wo->bin_frag_freq, wo->contam_eps,wo->counter[1],wo->ncycle);
}

void loglike_complex3_hessian_full_b(const double *x, double ** z, double * freq_ct, double * freq_ga, double * scale_ct, double * scale_ga, double * seq_error, int bin_num, double * len, double * freq_len, double eps,int ncycle){
    double A[4][4] = {{0}}, B[4][4];
    double lambda = x[0];
    double delta = x[1];
    double delta_s = x[2];
    double nu = x[3];
    
    for(int n=0; n<ncycle; n++){
        double freq_ct1 = 0;
        double freq_ct1_lambda = 0;
        double freq_ct1_nv = 0;
        double freq_ct1_lambda2 = 0;
        double freq_ct1_lambda_nv= 0;
        double freq_ct1_nv2= 0;
        double freq_ga1 = 0;
        double freq_ga1_lambda = 0;
        double freq_ga1_nv = 0;
        double freq_ga1_lambda2 = 0;
        double freq_ga1_lambda_nv = 0;
        double freq_ga1_nv2 = 0;
        double freq_ct2 = 0;
        double freq_ct2_lambda = 0;
        double freq_ct2_nv = 0;
        double freq_ct2_lambda2 = 0;
        double freq_ct2_lambda_nv= 0;
        double freq_ct2_nv2= 0;
        double freq_ga2 = 0;
        double freq_ga2_lambda = 0;
        double freq_ga2_nv = 0;
        double freq_ga2_lambda2 = 0;
        double freq_ga2_lambda_nv = 0;
        double freq_ga2_nv2 = 0;
        double pf3_l = 0;
        double pf3_l_lambda = 0;
        double pf3_l_nv = 0;
        double pf4_l = 0;
        double pf4_l_lambda = 0;
        double pf4_l_nv = 0;
        double pf1_r = 0;
        double pf1_r_lambda = 0;
        double pf1_r_nv = 0;
        double pf2_r = 0;
        double pf2_r_lambda = 0;
        double pf2_r_nv = 0;
        double pf3_r = 0;
        double pf3_r_lambda = 0;
        double pf3_r_nv = 0;
        double pf1_l = 0;
        double pf1_l_lambda = 0;
        double pf1_l_nv = 0;
        for(int i=0; i<bin_num; i++){
            double L = len[i];
            double f = freq_len[i];
            double p1_l = pow(1+lambda,2)*n*nu/(1+(L-2)*nu); //double p1_l = pow(1+lambda,2)*(n+1)*nu/(1+(L-2)*nu);
            double p1_l_lambda = 2*(1+lambda)*n*nu/(1+(L-2)*nu);
            double p1_l_nv = pow(1+lambda,2)*n/pow(1+(L-2)*nu,2);
            double p1_l_lambda2 = 2*n*nu/(1+(L-2)*nu);
            double p1_l_lambda_nv = 2*(1+lambda)*n/pow(1+(L-2)*nu,2);
            double p1_l_nv2 = -2*pow(1+lambda,2)*n*(L-2)/pow(1+(L-2)*nu,3);
            for(int l=1;l<=std::min(ncycle,n);l++){
                p1_l += lambda*(1+lambda)*pow(1-lambda,l)*(n-l)*nu/(1+(L-2-l)*nu); //p1_l += lambda*(1+lambda)*pow(1-lambda,l)*(n-l)*nu/(1+(L-2-l)*nu);
                p1_l_lambda += ((1+2*lambda)*pow(1-lambda,l)-l*lambda*(1+lambda)*pow(1-lambda,l-1))*(n-l)*nu/(1+(L-2-l)*nu);
                p1_l_nv += lambda*(1+lambda)*pow(1-lambda,l)*(n-l)/pow(1+(L-2-l)*nu,2);
                p1_l_lambda2 += (2*pow(1-lambda,l)-2*l*(1+2*lambda)*pow(1-lambda,l-1)+l*(l-1)*lambda*(1+lambda)*pow(1-lambda,l-2))*(n-l)*nu/(1+(L-2-l)*nu);
                p1_l_lambda_nv += ((1+2*lambda)*pow(1-lambda,l)-l*lambda*(1+lambda)*pow(1-lambda,l-1))*(n-l)/pow(1+(L-2-l)*nu,2);
                p1_l_nv2 += -2*lambda*(1+lambda)*pow(1-lambda,l)*(n-l)*(L-2-l)/pow(1+(L-2-l)*nu,3);
                for (int r=1;r<=std::min((double)ncycle,(double)(L-n-1));r++){
                    if (l+r<=ncycle){
                        p1_l += pow(lambda,2)*pow(1-lambda,l+r)*(n-l)*nu/(1+(L-2-l-r)*nu); //p1_l += pow(lambda,2)*pow(1-lambda,l+r)*(n-l)*nu/(1+(L-2-l-r)*nu);
                        p1_l_lambda += (2*lambda*pow(1-lambda,l+r)-(l+r)*pow(lambda,2)*pow(1-lambda,l+r-1))*(n-l)*nu/(1+(L-2-l-r)*nu);
                        p1_l_nv += pow(lambda,2)*pow(1-lambda,l+r)*(n-l)/pow(1+(L-2-l-r)*nu,2);
                        p1_l_lambda2 += (2*pow(1-lambda,l+r)-4*(l+r)*lambda*pow(1-lambda,l+r-1)+(l+r)*(l+r-1)*pow(lambda,2)*pow(1-lambda,l+r-2))*(n-l)*nu/(1+(L-2-l-r)*nu);
                        p1_l_lambda_nv += (2*lambda*pow(1-lambda,l+r)-(l+r)*pow(lambda,2)*pow(1-lambda,l+r-1))*(n-l)/pow(1+(L-2-l-r)*nu,2);
                        p1_l_nv2 += -2*pow(lambda,2)*pow(1-lambda,l+r)*(n-l)*(L-2-l-r)/pow(1+(L-2-l-r)*nu,3);
                    }
                }
            }
            for(int r=1;r<=std::min((double)ncycle,(double)(L-n-1));r++){
                p1_l += lambda*(1+lambda)*pow(1-lambda,r)*n*nu/(1+(L-2-r)*nu); // p1_l += lambda*(1+lambda)*pow(1-lambda,r)*n*nu/(1+(L-2-r)*nu);
                p1_l_lambda += ((1+2*lambda)*pow(1-lambda,r)-r*lambda*(1+lambda)*pow(1-lambda,r-1))*n*nu/(1+(L-2-r)*nu);
                p1_l_nv += lambda*(1+lambda)*pow(1-lambda,r)*n/pow(1+(L-2-r)*nu,2);
                p1_l_lambda2 += (2*pow(1-lambda,r)-2*r*(1+2*lambda)*pow(1-lambda,r-1)+r*(r-1)*lambda*(1+lambda)*pow(1-lambda,r-2))*n*nu/(1+(L-2-r)*nu);
                p1_l_lambda_nv += ((1+2*lambda)*pow(1-lambda,r)-r*lambda*(1+lambda)*pow(1-lambda,r-1))*n/pow(1+(L-2-r)*nu,2);
                p1_l_nv2 += -2*lambda*(1+lambda)*pow(1-lambda,r)*n*(L-2-r)/pow(1+(L-2-r)*nu,3);
            }
            p1_l = p1_l/4;
            p1_l_lambda = p1_l_lambda/4;
            p1_l_nv = p1_l_nv/4;
            p1_l_lambda2 = p1_l_lambda2/4;
            p1_l_lambda_nv = p1_l_lambda_nv/4;
            p1_l_nv2 = p1_l_nv2/4;
            double p3_l = 1 - pow(1-lambda,n+1)/2-p1_l;
            double p3_l_lambda = (n+1)*pow(1-lambda,n)/2-p1_l_lambda;
            double p3_l_nv = -p1_l_nv;
            double p3_l_lambda2 = -(n+1)*n*pow(1-lambda,n-1)/2-p1_l_lambda2;
            double p3_l_lambda_nv = -p1_l_lambda_nv;
            double p3_l_nv2 = -p1_l_nv2;
            double p4_l = pow(1-lambda,n+1)/2;
            double p4_l_lambda = -(n+1)*pow(1-lambda,n)/2;
            double p4_l_nv = 0;
            double p4_l_lambda2 = (n+1)*n*pow(1-lambda,n-1)/2;
            double p4_l_lambda_nv = 0;
            double p4_l_nv2 = 0;
            
            double p1_r = pow(1+lambda,2)*(L-n-1)*nu/(1+(L-2)*nu); // p1_r = pow(1+lambda,2)*(L-n)*nu/(1+(L-2)*nu);
            double p1_r_lambda = 2*(1+lambda)*(L-n-1)*nu/(1+(L-2)*nu);
            double p1_r_nv = pow(1+lambda,2)*(L-n-1)/pow(1+(L-2)*nu,2);
            double p1_r_lambda2 = 2*(L-n-1)*nu/(1+(L-2)*nu);
            double p1_r_lambda_nv = 2*(1+lambda)*(L-n-1)/pow(1+(L-2)*nu,2);
            double p1_r_nv2 = -2*pow(1+lambda,2)*(L-n-1)*(L-2)/pow(1+(L-2)*nu,3);
            for(int r=1;r<=std::min(ncycle,n);r++){
                p1_r += lambda*(1+lambda)*pow(1-lambda,r)*(L-n-1)*nu/(1+(L-2-r)*nu); // p1_r += lambda*(1+lambda)*pow(1-lambda,r)*(L-n-1-r)*nu/(1+(L-2-r)*nu);
                p1_r_lambda += ((1+2*lambda)*pow(1-lambda,r)-r*lambda*(1+lambda)*pow(1-lambda,r-1))*(L-n-1)*nu/(1+(L-2-r)*nu);
                p1_r_nv += lambda*(1+lambda)*pow(1-lambda,r)*(L-n-1)/pow(1+(L-2-r)*nu,2);
                p1_r_lambda2 += (2*pow(1-lambda,r)-2*r*(1+2*lambda)*pow(1-lambda,r-1)+r*(r-1)*lambda*(1+lambda)*pow(1-lambda,r-2))*(L-n-1)*nu/(1+(L-2-r)*nu);
                p1_r_lambda_nv += ((1+2*lambda)*pow(1-lambda,r)-r*lambda*(1+lambda)*pow(1-lambda,r-1))*(L-n-1)/pow(1+(L-2-r)*nu,2);
                p1_r_nv2 += -2*lambda*(1+lambda)*pow(1-lambda,r)*(L-n-1)*(L-2-r)/pow(1+(L-2-r)*nu,3);
                for (int l=1;l<=std::min((double)ncycle,(double)(L-n-1));l++){
                    if (l+r<=ncycle){
                        p1_r += pow(lambda,2)*pow(1-lambda,l+r)*(L-n-1-l)*nu/(1+(L-2-l-r)*nu); // p1_r += pow(lambda,2)*pow(1-lambda,l+r)*(L-n-1-r)*nu/(1+(L-2-l-r)*nu);
                        p1_r_lambda += (2*lambda*pow(1-lambda,l+r)-(l+r)*pow(lambda,2)*pow(1-lambda,l+r-1))*(L-n-1-l)*nu/(1+(L-2-l-r)*nu);
                        p1_r_nv += pow(lambda,2)*pow(1-lambda,l+r)*(L-n-1-l)/pow(1+(L-2-l-r)*nu,2);
                        p1_r_lambda2 += (2*pow(1-lambda,l+r)-4*(l+r)*lambda*pow(1-lambda,l+r-1)+(l+r)*(l+r-1)*pow(lambda,2)*pow(1-lambda,l+r-2))*(L-n-1-l)*nu/(1+(L-2-l-r)*nu);
                        p1_r_lambda_nv += (2*lambda*pow(1-lambda,l+r)-(l+r)*pow(lambda,2)*pow(1-lambda,l+r-1))*(L-n-1-l)/pow(1+(L-2-l-r)*nu,2);
                        p1_r_nv2 += -2*pow(lambda,2)*pow(1-lambda,l+r)*(L-n-1-l)*(L-2-l-r)/pow(1+(L-2-l-r)*nu,3);
                    }
                }
            }
            for(int l=1;l<=std::min((double)ncycle,(double)(L-n-1));l++){
                p1_r += lambda*(1+lambda)*pow(1-lambda,l)*(L-n-1-l)*nu/(1+(L-2-l)*nu); // p1_r += lambda*(1+lambda)*pow(1-lambda,l)*(L-n-1)*nu/(1+(L-2-l)*nu);
                p1_r_lambda += ((1+2*lambda)*pow(1-lambda,l)-l*lambda*(1+lambda)*pow(1-lambda,l-1))*(L-n-1-l)*nu/(1+(L-2-l)*nu);
                p1_r_nv += lambda*(1+lambda)*pow(1-lambda,l)*(L-n-1-l)/pow(1+(L-2-l)*nu,2);
                p1_r_lambda2 += (2*pow(1-lambda,l)-2*l*(1+2*lambda)*pow(1-lambda,l-1)+l*(l-1)*lambda*(1+lambda)*pow(1-lambda,l-2))*(L-n-1-l)*nu/(1+(L-2-l)*nu);
                p1_r_lambda_nv += ((1+2*lambda)*pow(1-lambda,l)-l*lambda*(1+lambda)*pow(1-lambda,l-1))*(L-n-1-l)/pow(1+(L-2-l)*nu,2);
                p1_r_nv2 += -2*lambda*(1+lambda)*pow(1-lambda,l)*(L-n-1-l)*(L-2-l)/pow(1+(L-2-l)*nu,3);
            }
            p1_r = p1_r/4;
            p1_r_lambda = p1_r_lambda/4;
            p1_r_nv = p1_r_nv/4;
            p1_r_lambda2 = p1_r_lambda2/4;
            p1_r_lambda_nv = p1_r_lambda_nv/4;
            p1_r_nv2 = p1_r_nv2/4;
            double p2_r = pow(1-lambda,n+1)/2;
            double p2_r_lambda = -(n+1)*pow(1-lambda,n)/2;
            double p2_r_nv = 0;
            double p2_r_lambda2 = (n+1)*n*pow(1-lambda,n-1)/2;
            double p2_r_lambda_nv = 0;
            double p2_r_nv2 = 0;
            double p3_r = 1 - pow(1-lambda,n+1)/2-p1_r;
            double p3_r_lambda = (n+1)*pow(1-lambda,n)/2-p1_r_lambda;
            double p3_r_nv = -p1_r_nv;
            double p3_r_lambda2 = -(n+1)*n*pow(1-lambda,n-1)/2-p1_r_lambda2;
            double p3_r_lambda_nv = -p1_r_lambda_nv;
            double p3_r_nv2 = -p1_r_nv2;
            //        cout<<p1_l<<" "<<p2_l<<" "<<p3_l<<" "<<p4_l<<"\n";
            //        cout<<p1_r<<" "<<p2_r<<" "<<p3_r<<" "<<p4_r<<"\n";
            freq_ct1 += (p3_l*delta+p4_l*delta_s)*f;
            freq_ct1_lambda += (p3_l_lambda*delta+p4_l_lambda*delta_s)*f;
            freq_ct1_nv += (p3_l_nv*delta+p4_l_nv*delta_s)*f;
            freq_ct1_lambda2 += (p3_l_lambda2*delta+p4_l_lambda2*delta_s)*f;
            freq_ct1_lambda_nv += (p3_l_lambda_nv*delta+p4_l_lambda_nv*delta_s)*f;
            freq_ct1_nv2 += (p3_l_nv2*delta+p4_l_nv2*delta_s)*f;
            freq_ga1 += (p1_r*delta+p2_r*delta_s)*f;
            freq_ga1_lambda += (p1_r_lambda*delta+p2_r_lambda*delta_s)*f;
            freq_ga1_nv += (p1_r_nv*delta+p2_r_nv*delta_s)*f;
            freq_ga1_lambda2 += (p1_r_lambda2*delta+p2_r_lambda2*delta_s)*f;
            freq_ga1_lambda_nv += (p1_r_lambda_nv*delta+p2_r_lambda_nv*delta_s)*f;
            freq_ga1_nv2 += (p1_r_nv2*delta+p2_r_nv2*delta_s)*f;
            freq_ct2 += (p3_r*delta)*f;
            freq_ct2_lambda += (p3_r_lambda*delta)*f;
            freq_ct2_nv += (p3_r_nv*delta)*f;
            freq_ct2_lambda2 += (p3_r_lambda2*delta)*f;
            freq_ct2_lambda_nv += (p3_r_lambda_nv*delta)*f;
            freq_ct2_nv2 += (p3_r_nv2*delta)*f;
            freq_ga2 += (p1_l*delta)*f;
            freq_ga2_lambda += (p1_l_lambda*delta)*f;
            freq_ga2_nv += (p1_l_nv*delta)*f;
            freq_ga2_lambda2 += (p1_l_lambda2*delta)*f;
            freq_ga2_lambda_nv += (p1_l_lambda_nv*delta)*f;
            freq_ga2_nv2 += (p1_l_nv2*delta)*f;
            
            pf3_l += p3_l*f;
            pf3_l_lambda += p3_l_lambda*f;
            pf3_l_nv += p3_l_nv*f;
            pf4_l += p4_l*f;
            pf4_l_lambda += p4_l_lambda*f;
            pf4_l_nv += pf4_l_nv*f;
            pf1_r += p1_r*f;
            pf1_r_lambda += p1_r_lambda*f;
            pf1_r_nv += p1_r_nv*f;
            pf2_r += p2_r*f;
            pf2_r_lambda += p2_r_lambda*f;
            pf2_r_nv += p2_r_nv*f;
            pf3_r += p3_r*f;
            pf3_r_lambda += p3_r_lambda*f;
            pf3_r_nv += p3_r_nv*f;
            pf1_l += p1_l*f;
            pf1_l_lambda += p1_l_lambda*f;
            pf1_l_nv += p1_l_nv*f;
        }
        freq_ct1 = (1-eps)*freq_ct1;
        freq_ct1_lambda = (1-eps)*freq_ct1_lambda;
        freq_ct1_nv = (1-eps)*freq_ct1_nv;
        freq_ct2 = (1-eps)*freq_ct2;
        freq_ct2_lambda = (1-eps)*freq_ct2_lambda;
        freq_ct2_nv = (1-eps)*freq_ct2_nv;
        freq_ga1 = (1-eps)*freq_ga1;
        freq_ga1_lambda = (1-eps)*freq_ga1_lambda;
        freq_ga1_nv = (1-eps)*freq_ga1_nv;
        freq_ga2 = (1-eps)*freq_ga2;
        freq_ga2_lambda = (1-eps)*freq_ga2_lambda;
        freq_ga2_nv = (1-eps)*freq_ga2_nv;
        pf3_l = (1-eps)*pf3_l;
        pf4_l = (1-eps)*pf4_l;
        pf1_r = (1-eps)*pf1_r;
        pf2_r = (1-eps)*pf2_r;
        pf3_r = (1-eps)*pf3_r;
        pf1_l = (1-eps)*pf1_l;
        freq_ct1_lambda2 = (1-eps)*freq_ct1_lambda2;
        freq_ct1_lambda_nv = (1-eps)*freq_ct1_lambda_nv;
        freq_ct1_nv2 = (1-eps)*freq_ct1_nv2;
        freq_ct2_lambda2 = (1-eps)*freq_ct2_lambda2;
        freq_ct2_lambda_nv = (1-eps)*freq_ct2_lambda_nv;
        freq_ct2_nv2 = (1-eps)*freq_ct2_nv2;
        freq_ga1_lambda2 = (1-eps)*freq_ga1_lambda2;
        freq_ga1_lambda_nv = (1-eps)*freq_ga1_lambda_nv;
        freq_ga1_nv2 = (1-eps)*freq_ga1_nv2;
        freq_ga2_lambda2 = (1-eps)*freq_ga2_lambda2;
        freq_ga2_lambda_nv = (1-eps)*freq_ga2_lambda_nv;
        freq_ga2_nv2 = (1-eps)*freq_ga2_nv2;
        pf3_l_lambda = (1-eps)*pf3_l_lambda;
        pf3_l_nv = (1-eps)*pf3_l_nv;
        pf4_l_lambda = (1-eps)*pf4_l_lambda;
        pf4_l_nv = (1-eps)*pf4_l_nv;
        pf1_r_lambda = (1-eps)*pf1_r_lambda;
        pf1_r_nv = (1-eps)*pf1_r_nv;
        pf2_r_lambda = (1-eps)*pf2_r_lambda;
        pf2_r_nv = (1-eps)*pf2_r_nv;
        pf3_r_lambda = (1-eps)*pf3_r_lambda;
        pf3_r_nv = (1-eps)*pf3_r_nv;
        pf1_l_lambda = (1-eps)*pf1_l_lambda;
        pf1_l_nv = (1-eps)*pf1_l_nv;
        
        double freq_ct3 = freq_ct1*(1-seq_error[n]) + (1-freq_ct1)*seq_error[n]/3;
        double freq_cc3 = (1-freq_ct1)*(1-seq_error[n]) + freq_ct1*seq_error[n]/3;
        double freq_ct4 = freq_ct2*(1-seq_error[2*ncycle-1-n]) + (1-freq_ct2)*seq_error[2*ncycle-1-n]/3;
        double freq_cc4 = (1-freq_ct2)*(1-seq_error[2*ncycle-1-n]) + freq_ct2*seq_error[2*ncycle-1-n]/3;
        double freq_ga3 = freq_ga1*(1-seq_error[2*ncycle-1-n]) + (1-freq_ga1)*seq_error[2*ncycle-1-n]/3;
        double freq_gg3 = (1-freq_ga1)*(1-seq_error[2*ncycle-1-n]) + freq_ga1*seq_error[2*ncycle-1-n]/3;
        double freq_ga4 = freq_ga2*(1-seq_error[n]) + (1-freq_ga2)*seq_error[n]/3;
        double freq_gg4 = (1-freq_ga2)*(1-seq_error[n]) + freq_ga2*seq_error[n]/3;
        double freq_ct3_lambda = freq_ct1_lambda*(1-4.0/3.0*seq_error[n]); //double freqCC3_lambda =-freq_ct1_lambda*(1-4.0/3.0*seq_error[n]);
        double freq_ct4_lambda = freq_ct2_lambda*(1-4.0/3.0*seq_error[2*ncycle-1-n]); //double freqCC4_lambda =-freq_ct2_lambda*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double freq_ga3_lambda = freq_ga1_lambda*(1-4.0/3.0*seq_error[2*ncycle-1-n]); //double freqGG3_lambda =-freq_ga1_lambda*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double freq_ga4_lambda = freq_ga2_lambda*(1-4.0/3.0*seq_error[n]); //double freqGG4_lambda =-freq_ga2_lambda*(1-4.0/3.0*seq_error[n]);
        double freq_ct3_nv = freq_ct1_nv*(1-4.0/3.0*seq_error[n]); //double freqCC3_nv =-freq_ct1_nv*(1-4.0/3.0*seq_error[n]);
        double freq_ct4_nv = freq_ct2_nv*(1-4.0/3.0*seq_error[2*ncycle-1-n]); //double freqCC4_nv =-freq_ct2_nv*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double freq_ga3_nv = freq_ga1_nv*(1-4.0/3.0*seq_error[2*ncycle-1-n]); //double freqGG3_nv =-freq_ga1_nv*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double freq_ga4_nv = freq_ga2_nv*(1-4.0/3.0*seq_error[n]); //double freqGG4_nv =-freq_ga2_nv*(1-4.0/3.0*seq_error[n]);
        
        double pf3_l1 = pf3_l*(1-4.0/3.0*seq_error[n]);
        double pf3_r1 = pf3_r*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double pf1_r1 = pf1_r*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double pf1_l1 = pf1_l*(1-4.0/3.0*seq_error[n]);
        double pf4_l1 = pf4_l*(1-4.0/3.0*seq_error[n]);
        double pf2_r1 = pf2_r*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        
        double freq_ct3_lambda2 = freq_ct1_lambda2*(1-4.0/3.0*seq_error[n]);
        double freq_ct4_lambda2 = freq_ct2_lambda2*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double freq_ga3_lambda2 = freq_ga1_lambda2*(1-4.0/3.0*seq_error[2*ncycle-1-n]); //double freqGG3_lambda =-freq_ga1_lambda*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double freq_ga4_lambda2 = freq_ga2_lambda2*(1-4.0/3.0*seq_error[n]); //double freqGG4_lambda =-freq_ga2_lambda*(1-4.0/3.0*seq_error[n]);
        double pf3_l1_lambda = pf3_l_lambda*(1-4.0/3.0*seq_error[n]);
        double pf3_r1_lambda = pf3_r_lambda*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double pf1_r1_lambda = pf1_r_lambda*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double pf1_l1_lambda = pf1_l_lambda*(1-4.0/3.0*seq_error[n]);
        double pf4_l1_lambda = pf4_l_lambda*(1-4.0/3.0*seq_error[n]);
        double pf2_r1_lambda = pf2_r_lambda*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double pf3_l1_nv = pf3_l_nv*(1-4.0/3.0*seq_error[n]);
        double pf3_r1_nv = pf3_r_nv*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double pf1_r1_nv = pf1_r_nv*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double pf1_l1_nv = pf1_l_nv*(1-4.0/3.0*seq_error[n]);
        double pf4_l1_nv = pf4_l_nv*(1-4.0/3.0*seq_error[n]);
        double pf2_r1_nv = pf2_r_nv*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double freq_ct3_lambda_nv = freq_ct1_lambda_nv*(1-4.0/3.0*seq_error[n]);
        double freq_ct4_lambda_nv = freq_ct2_lambda_nv*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double freq_ga3_lambda_nv = freq_ga1_lambda_nv*(1-4.0/3.0*seq_error[2*ncycle-1-n]); //double freqGG3_lambda =-freq_ga1_lambda*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double freq_ga4_lambda_nv = freq_ga2_lambda_nv*(1-4.0/3.0*seq_error[n]); //double freqGG4_lambda =-freq_ga2_lambda*(1-4.0/3.0*seq_error[n]);
        double freq_ct3_nv2 = freq_ct1_nv2*(1-4.0/3.0*seq_error[n]);
        double freq_ct4_nv2 = freq_ct2_nv2*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double freq_ga3_nv2 = freq_ga1_nv2*(1-4.0/3.0*seq_error[2*ncycle-1-n]); //double freqGG3_lambda =-freq_ga1_lambda*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double freq_ga4_nv2 = freq_ga2_nv2*(1-4.0/3.0*seq_error[n]); //double freqGG4_lambda =-freq_ga2_lambda*(1-4.0/3.0*seq_error[n]);
        double freq[8], freq_lambda[8], freq_delta[8], freq_deltas[8], freq_nv[8], count[8], freq_lambda2[8], freq_nv2[8], freq_lambda_delta[8], freq_lambda_deltas[8], freq_delta_nv[8], freq_deltas_nv[8], freq_lambda_nv[8];
        freq[0] = freq_ct3; freq[1] = freq_cc3; freq[2] = freq_ct4; freq[3] = freq_cc4;
        freq[4] = freq_ga3; freq[5] = freq_gg3; freq[6] = freq_ga4; freq[7] = freq_gg4;
        freq_lambda[0] = freq_ct3_lambda; freq_lambda[1] = -freq_ct3_lambda; freq_lambda[2] = freq_ct4_lambda; freq_lambda[3] = -freq_ct4_lambda;
        freq_lambda[4] = freq_ga3_lambda; freq_lambda[5] = -freq_ga3_lambda; freq_lambda[6] = freq_ga4_lambda; freq_lambda[7] = -freq_ga4_lambda;
        freq_delta[0] = pf3_l1; freq_delta[1] = -pf3_l1; freq_delta[2] = pf3_r1; freq_delta[3] = -pf3_r1;
        freq_delta[4] = pf1_r1; freq_delta[5] = -pf1_r1; freq_delta[6] = pf1_l1; freq_delta[7] = -pf1_l1;
        freq_deltas[0] = pf4_l1; freq_deltas[1] = -pf4_l1; freq_deltas[2] = 0; freq_deltas[3] = 0;
        freq_deltas[4] = pf2_r1; freq_deltas[5] = -pf2_r1; freq_deltas[6] = 0; freq_deltas[7] = 0;
        freq_nv[0] = freq_ct3_nv; freq_nv[1] = -freq_ct3_nv; freq_nv[2] = freq_ct4_nv; freq_nv[3] = -freq_ct4_nv;
        freq_nv[4] = freq_ga3_nv; freq_nv[5] = -freq_ga3_nv; freq_nv[6] = freq_ga4_nv; freq_nv[7] = -freq_ga4_nv;
        count[0] = scale_ct[n]*freq_ct[n]; count[1] = scale_ct[n]*(1-freq_ct[n]);
        count[2] = scale_ct[2*ncycle-1-n]*freq_ct[2*ncycle-1-n]; count[3] = scale_ct[2*ncycle-1-n]*(1-freq_ct[2*ncycle-1-n]);
        count[4] = scale_ga[n]*freq_ga[n]; count[5] = scale_ga[n]*(1-freq_ga[n]);
        count[6] = scale_ga[2*ncycle-1-n]*freq_ga[2*ncycle-1-n]; count[7] = scale_ga[2*ncycle-1-n]*(1-freq_ga[2*ncycle-1-n]);
        freq_lambda2[0] = freq_ct3_lambda2; freq_lambda2[1] = -freq_ct3_lambda2; freq_lambda2[2] = freq_ct4_lambda2; freq_lambda2[3] = -freq_ct4_lambda2;
        freq_lambda2[4] = freq_ga3_lambda2; freq_lambda2[5] = -freq_ga3_lambda2; freq_lambda2[6] = freq_ga4_lambda2; freq_lambda2[7] = -freq_ga4_lambda2;
        freq_nv2[0] = freq_ct3_nv2; freq_nv2[1] = -freq_ct3_nv2; freq_nv2[2] = freq_ct4_nv2; freq_nv2[3] = -freq_ct4_nv2;
        freq_nv2[4] = freq_ga3_nv2; freq_nv2[5] = -freq_ga3_nv2; freq_nv2[6] = freq_ga4_nv2; freq_nv2[7] = -freq_ga4_nv2;
        freq_lambda_delta[0] = pf3_l1_lambda; freq_lambda_delta[1] = -pf3_l1_lambda; freq_lambda_delta[2] = pf3_r1_lambda; freq_lambda_delta[3] = -pf3_r1_lambda;
        freq_lambda_delta[4] = pf1_r1_lambda; freq_lambda_delta[5] = -pf1_r1_lambda; freq_lambda_delta[6] = pf1_l1_lambda; freq_lambda_delta[7] = -pf1_l1_lambda;
        freq_lambda_deltas[0] = pf4_l1_lambda; freq_lambda_deltas[1] = -pf4_l1_lambda; freq_lambda_deltas[2] = 0; freq_lambda_deltas[3] = 0;
        freq_lambda_deltas[4] = pf2_r1_lambda; freq_lambda_deltas[5] = -pf2_r1_lambda; freq_lambda_deltas[6] = 0; freq_lambda_deltas[7] = 0;
        freq_delta_nv[0] = pf3_l1_nv; freq_delta_nv[1] = -pf3_l1_nv; freq_delta_nv[2] = pf3_r1_nv; freq_delta_nv[3] = -pf3_r1_nv;
        freq_delta_nv[4] = pf1_r1_nv; freq_delta_nv[5] = -pf1_r1_nv; freq_delta_nv[6] = pf1_l1_nv; freq_delta_nv[7] = -pf1_l1_nv;
        freq_deltas_nv[0] = pf4_l1_nv; freq_deltas_nv[1] = -pf4_l1_nv; freq_deltas_nv[2] = 0; freq_deltas_nv[3] = 0;
        freq_deltas_nv[4] = pf2_r1_nv; freq_deltas_nv[5] = -pf2_r1_nv; freq_deltas_nv[6] = 0; freq_deltas_nv[7] = 0;
        freq_lambda_nv[0] = freq_ct3_lambda_nv; freq_lambda_nv[1] = -freq_ct3_lambda_nv; freq_lambda_nv[2] = freq_ct4_lambda_nv; freq_lambda_nv[3] = -freq_ct4_lambda_nv;
        freq_lambda_nv[4] = freq_ga3_lambda_nv; freq_lambda_nv[5] = -freq_ga3_lambda_nv; freq_lambda_nv[6] = freq_ga4_lambda_nv; freq_lambda_nv[7] = -freq_ga4_lambda_nv;
        for (int j=0;j<8;j++){
            if (freq[j]>0){
                A[0][0] += -count[j]/pow(freq[j],2)*pow(freq_lambda[j],2)+count[j]/freq[j]*freq_lambda2[j];
                A[0][1] += -count[j]/pow(freq[j],2)*freq_lambda[j]*freq_delta[j]+count[j]/freq[j]*freq_lambda_delta[j];
                A[0][2] += -count[j]/pow(freq[j],2)*freq_lambda[j]*freq_deltas[j]+count[j]/freq[j]*freq_lambda_deltas[j];
                A[0][3] += -count[j]/pow(freq[j],2)*freq_lambda[j]*freq_nv[j]+count[j]/freq[j]*freq_lambda_nv[j];
                A[1][1] += -count[j]/pow(freq[j],2)*pow(freq_delta[j],2);
                A[1][2] += -count[j]/pow(freq[j],2)*freq_delta[j]*freq_deltas[j];
                A[1][3] += -count[j]/pow(freq[j],2)*freq_delta[j]*freq_nv[j]+count[j]/freq[j]*freq_delta_nv[j];
                A[2][2] += -count[j]/pow(freq[j],2)*pow(freq_deltas[j],2);
                A[2][3] += -count[j]/pow(freq[j],2)*freq_deltas[j]*freq_nv[j]+count[j]/freq[j]*freq_deltas_nv[j];
                A[3][3] += -count[j]/pow(freq[j],2)*pow(freq_nv[j],2)+count[j]/freq[j]*freq_nv2[j];
            }
        }
     
    }
    A[1][0] = A[0][1]; A[2][0] = A[0][2]; A[3][0] = A[0][3]; A[2][1] = A[1][2]; A[3][1] = A[1][3]; A[3][2] = A[2][3];
    neg_inv4x4(A,B);
    for (int i=0;i<4;i++){
        for (int j=0;j<4;j++){
            z[i][j] = B[i][j];
        }
    }
}

void loglike_complex3_hessian_full_nb(const double *x, double ** z, double * freq_ct, double * freq_ga, double * scale_ct, double * scale_ga, double * seq_error, int bin_num, double * len, double * freq_len, double eps,int ncycle){
    double A[4][4] = {{0}}, B[4][4];
    double lambda = x[0];
    double delta = x[1];
    double delta_s = x[2];
    double nu = x[3];
    
    for(int n=0; n<ncycle; n++){
        double freq_ct1 = 0;
        double freq_ct1_lambda = 0;
        double freq_ct1_nv = 0;
        double freq_ct1_lambda2 = 0;
        double freq_ct1_lambda_nv= 0;
        double freq_ct1_nv2= 0;
        double freq_ct2 = 0;
        double freq_ct2_lambda = 0;
        double freq_ct2_nv = 0;
        double freq_ct2_lambda2 = 0;
        double freq_ct2_lambda_nv= 0;
        double freq_ct2_nv2= 0;

        double pf3_l = 0;
        double pf3_l_lambda = 0;
        double pf3_l_nv = 0;
        double pf4_l = 0;
        double pf4_l_lambda = 0;
        double pf4_l_nv = 0;
        double pf1_r = 0;
        double pf1_r_lambda = 0;
        double pf1_r_nv = 0;
        double pf2_r = 0;
        double pf2_r_lambda = 0;
        double pf2_r_nv = 0;
        double pf3_r = 0;
        double pf3_r_lambda = 0;
        double pf3_r_nv = 0;
        double pf1_l = 0;
        double pf1_l_lambda = 0;
        double pf1_l_nv = 0;
        for(int i=0; i<bin_num; i++){
            double L = len[i];
            double f = freq_len[i];
            double p1_l = pow(1+lambda,2)*n*nu/(1+(L-2)*nu); //double p1_l = pow(1+lambda,2)*(n+1)*nu/(1+(L-2)*nu);
            double p1_l_lambda = 2*(1+lambda)*n*nu/(1+(L-2)*nu);
            double p1_l_nv = pow(1+lambda,2)*n/pow(1+(L-2)*nu,2);
            double p1_l_lambda2 = 2*n*nu/(1+(L-2)*nu);
            double p1_l_lambda_nv = 2*(1+lambda)*n/pow(1+(L-2)*nu,2);
            double p1_l_nv2 = -2*pow(1+lambda,2)*n*(L-2)/pow(1+(L-2)*nu,3);
            for(int l=1;l<=std::min(ncycle,n);l++){
                p1_l += lambda*(1+lambda)*pow(1-lambda,l)*(n-l)*nu/(1+(L-2-l)*nu); //p1_l += lambda*(1+lambda)*pow(1-lambda,l)*(n-l)*nu/(1+(L-2-l)*nu);
                p1_l_lambda += ((1+2*lambda)*pow(1-lambda,l)-l*lambda*(1+lambda)*pow(1-lambda,l-1))*(n-l)*nu/(1+(L-2-l)*nu);
                p1_l_nv += lambda*(1+lambda)*pow(1-lambda,l)*(n-l)/pow(1+(L-2-l)*nu,2);
                p1_l_lambda2 += (2*pow(1-lambda,l)-2*l*(1+2*lambda)*pow(1-lambda,l-1)+l*(l-1)*lambda*(1+lambda)*pow(1-lambda,l-2))*(n-l)*nu/(1+(L-2-l)*nu);
                p1_l_lambda_nv += ((1+2*lambda)*pow(1-lambda,l)-l*lambda*(1+lambda)*pow(1-lambda,l-1))*(n-l)/pow(1+(L-2-l)*nu,2);
                p1_l_nv2 += -2*lambda*(1+lambda)*pow(1-lambda,l)*(n-l)*(L-2-l)/pow(1+(L-2-l)*nu,3);
                for (int r=1;r<=std::min((double)ncycle,(double)(L-n-1));r++){
                    if (l+r<=ncycle){
                        p1_l += pow(lambda,2)*pow(1-lambda,l+r)*(n-l)*nu/(1+(L-2-l-r)*nu); //p1_l += pow(lambda,2)*pow(1-lambda,l+r)*(n-l)*nu/(1+(L-2-l-r)*nu);
                        p1_l_lambda += (2*lambda*pow(1-lambda,l+r)-(l+r)*pow(lambda,2)*pow(1-lambda,l+r-1))*(n-l)*nu/(1+(L-2-l-r)*nu);
                        p1_l_nv += pow(lambda,2)*pow(1-lambda,l+r)*(n-l)/pow(1+(L-2-l-r)*nu,2);
                        p1_l_lambda2 += (2*pow(1-lambda,l+r)-4*(l+r)*lambda*pow(1-lambda,l+r-1)+(l+r)*(l+r-1)*pow(lambda,2)*pow(1-lambda,l+r-2))*(n-l)*nu/(1+(L-2-l-r)*nu);
                        p1_l_lambda_nv += (2*lambda*pow(1-lambda,l+r)-(l+r)*pow(lambda,2)*pow(1-lambda,l+r-1))*(n-l)/pow(1+(L-2-l-r)*nu,2);
                        p1_l_nv2 += -2*pow(lambda,2)*pow(1-lambda,l+r)*(n-l)*(L-2-l-r)/pow(1+(L-2-l-r)*nu,3);
                    }
                }
            }
            for(int r=1;r<=std::min((double)ncycle,(double)(L-n-1));r++){
                p1_l += lambda*(1+lambda)*pow(1-lambda,r)*n*nu/(1+(L-2-r)*nu); // p1_l += lambda*(1+lambda)*pow(1-lambda,r)*n*nu/(1+(L-2-r)*nu);
                p1_l_lambda += ((1+2*lambda)*pow(1-lambda,r)-r*lambda*(1+lambda)*pow(1-lambda,r-1))*n*nu/(1+(L-2-r)*nu);
                p1_l_nv += lambda*(1+lambda)*pow(1-lambda,r)*n/pow(1+(L-2-r)*nu,2);
                p1_l_lambda2 += (2*pow(1-lambda,r)-2*r*(1+2*lambda)*pow(1-lambda,r-1)+r*(r-1)*lambda*(1+lambda)*pow(1-lambda,r-2))*n*nu/(1+(L-2-r)*nu);
                p1_l_lambda_nv += ((1+2*lambda)*pow(1-lambda,r)-r*lambda*(1+lambda)*pow(1-lambda,r-1))*n/pow(1+(L-2-r)*nu,2);
                p1_l_nv2 += -2*lambda*(1+lambda)*pow(1-lambda,r)*n*(L-2-r)/pow(1+(L-2-r)*nu,3);
            }
            p1_l = p1_l/4;
            p1_l_lambda = p1_l_lambda/4;
            p1_l_nv = p1_l_nv/4;
            p1_l_lambda2 = p1_l_lambda2/4;
            p1_l_lambda_nv = p1_l_lambda_nv/4;
            p1_l_nv2 = p1_l_nv2/4;
            double p3_l = 1 - pow(1-lambda,n+1)/2-p1_l;
            double p3_l_lambda = (n+1)*pow(1-lambda,n)/2-p1_l_lambda;
            double p3_l_nv = -p1_l_nv;
            double p3_l_lambda2 = -(n+1)*n*pow(1-lambda,n-1)/2-p1_l_lambda2;
            double p3_l_lambda_nv = -p1_l_lambda_nv;
            double p3_l_nv2 = -p1_l_nv2;
            double p4_l = pow(1-lambda,n+1)/2;
            double p4_l_lambda = -(n+1)*pow(1-lambda,n)/2;
            double p4_l_nv = 0;
            double p4_l_lambda2 = (n+1)*n*pow(1-lambda,n-1)/2;
            double p4_l_lambda_nv = 0;
            double p4_l_nv2 = 0;
            
            double p1_r = pow(1+lambda,2)*(L-n-1)*nu/(1+(L-2)*nu); // p1_r = pow(1+lambda,2)*(L-n)*nu/(1+(L-2)*nu);
            double p1_r_lambda = 2*(1+lambda)*(L-n-1)*nu/(1+(L-2)*nu);
            double p1_r_nv = pow(1+lambda,2)*(L-n-1)/pow(1+(L-2)*nu,2);
            double p1_r_lambda2 = 2*(L-n-1)*nu/(1+(L-2)*nu);
            double p1_r_lambda_nv = 2*(1+lambda)*(L-n-1)/pow(1+(L-2)*nu,2);
            double p1_r_nv2 = -2*pow(1+lambda,2)*(L-n-1)*(L-2)/pow(1+(L-2)*nu,3);
            for(int r=1;r<=std::min(ncycle,n);r++){
                p1_r += lambda*(1+lambda)*pow(1-lambda,r)*(L-n-1)*nu/(1+(L-2-r)*nu); // p1_r += lambda*(1+lambda)*pow(1-lambda,r)*(L-n-1-r)*nu/(1+(L-2-r)*nu);
                p1_r_lambda += ((1+2*lambda)*pow(1-lambda,r)-r*lambda*(1+lambda)*pow(1-lambda,r-1))*(L-n-1)*nu/(1+(L-2-r)*nu);
                p1_r_nv += lambda*(1+lambda)*pow(1-lambda,r)*(L-n-1)/pow(1+(L-2-r)*nu,2);
                p1_r_lambda2 += (2*pow(1-lambda,r)-2*r*(1+2*lambda)*pow(1-lambda,r-1)+r*(r-1)*lambda*(1+lambda)*pow(1-lambda,r-2))*(L-n-1)*nu/(1+(L-2-r)*nu);
                p1_r_lambda_nv += ((1+2*lambda)*pow(1-lambda,r)-r*lambda*(1+lambda)*pow(1-lambda,r-1))*(L-n-1)/pow(1+(L-2-r)*nu,2);
                p1_r_nv2 += -2*lambda*(1+lambda)*pow(1-lambda,r)*(L-n-1)*(L-2-r)/pow(1+(L-2-r)*nu,3);
                for (int l=1;l<=std::min((double)ncycle,(double)(L-n-1));l++){
                    if (l+r<=ncycle){
                        p1_r += pow(lambda,2)*pow(1-lambda,l+r)*(L-n-1-l)*nu/(1+(L-2-l-r)*nu); // p1_r += pow(lambda,2)*pow(1-lambda,l+r)*(L-n-1-r)*nu/(1+(L-2-l-r)*nu);
                        p1_r_lambda += (2*lambda*pow(1-lambda,l+r)-(l+r)*pow(lambda,2)*pow(1-lambda,l+r-1))*(L-n-1-l)*nu/(1+(L-2-l-r)*nu);
                        p1_r_nv += pow(lambda,2)*pow(1-lambda,l+r)*(L-n-1-l)/pow(1+(L-2-l-r)*nu,2);
                        p1_r_lambda2 += (2*pow(1-lambda,l+r)-4*(l+r)*lambda*pow(1-lambda,l+r-1)+(l+r)*(l+r-1)*pow(lambda,2)*pow(1-lambda,l+r-2))*(L-n-1-l)*nu/(1+(L-2-l-r)*nu);
                        p1_r_lambda_nv += (2*lambda*pow(1-lambda,l+r)-(l+r)*pow(lambda,2)*pow(1-lambda,l+r-1))*(L-n-1-l)/pow(1+(L-2-l-r)*nu,2);
                        p1_r_nv2 += -2*pow(lambda,2)*pow(1-lambda,l+r)*(L-n-1-l)*(L-2-l-r)/pow(1+(L-2-l-r)*nu,3);
                    }
                }
            }
            for(int l=1;l<=std::min((double)ncycle,(double)(L-n-1));l++){
                p1_r += lambda*(1+lambda)*pow(1-lambda,l)*(L-n-1-l)*nu/(1+(L-2-l)*nu); // p1_r += lambda*(1+lambda)*pow(1-lambda,l)*(L-n-1)*nu/(1+(L-2-l)*nu);
                p1_r_lambda += ((1+2*lambda)*pow(1-lambda,l)-l*lambda*(1+lambda)*pow(1-lambda,l-1))*(L-n-1-l)*nu/(1+(L-2-l)*nu);
                p1_r_nv += lambda*(1+lambda)*pow(1-lambda,l)*(L-n-1-l)/pow(1+(L-2-l)*nu,2);
                p1_r_lambda2 += (2*pow(1-lambda,l)-2*l*(1+2*lambda)*pow(1-lambda,l-1)+l*(l-1)*lambda*(1+lambda)*pow(1-lambda,l-2))*(L-n-1-l)*nu/(1+(L-2-l)*nu);
                p1_r_lambda_nv += ((1+2*lambda)*pow(1-lambda,l)-l*lambda*(1+lambda)*pow(1-lambda,l-1))*(L-n-1-l)/pow(1+(L-2-l)*nu,2);
                p1_r_nv2 += -2*lambda*(1+lambda)*pow(1-lambda,l)*(L-n-1-l)*(L-2-l)/pow(1+(L-2-l)*nu,3);
            }
            p1_r = p1_r/4;
            p1_r_lambda = p1_r_lambda/4;
            p1_r_nv = p1_r_nv/4;
            p1_r_lambda2 = p1_r_lambda2/4;
            p1_r_lambda_nv = p1_r_lambda_nv/4;
            p1_r_nv2 = p1_r_nv2/4;
            double p2_r = pow(1-lambda,n+1)/2;
            double p2_r_lambda = -(n+1)*pow(1-lambda,n)/2;
            double p2_r_nv = 0;
            double p2_r_lambda2 = (n+1)*n*pow(1-lambda,n-1)/2;
            double p2_r_lambda_nv = 0;
            double p2_r_nv2 = 0;
            double p3_r = 1 - pow(1-lambda,n+1)/2-p1_r;
            double p3_r_lambda = (n+1)*pow(1-lambda,n)/2-p1_r_lambda;
            double p3_r_nv = -p1_r_nv;
            double p3_r_lambda2 = -(n+1)*n*pow(1-lambda,n-1)/2-p1_r_lambda2;
            double p3_r_lambda_nv = -p1_r_lambda_nv;
            double p3_r_nv2 = -p1_r_nv2;
            //        cout<<p1_l<<" "<<p2_l<<" "<<p3_l<<" "<<p4_l<<"\n";
            //        cout<<p1_r<<" "<<p2_r<<" "<<p3_r<<" "<<p4_r<<"\n";
            double dd1 = ((p1_r+p3_l)/2*delta+(p2_r+p4_l)/2*delta_s)*f;
            double dd1_lambda = ((p1_r_lambda+p3_l_lambda)/2*delta+(p2_r_lambda+p4_l_lambda)/2*delta_s)*f;
            double dd1_nv = ((p1_r_nv+p3_l_nv)/2*delta+(p2_r_nv+p4_l_nv)/2*delta_s)*f;
            double dd1_lambda2 = ((p1_r_lambda2+p3_l_lambda2)/2*delta+(p2_r_lambda2+p4_l_lambda2)/2*delta_s)*f;
            double dd1_lambda_nv = ((p1_r_lambda_nv+p3_l_lambda_nv)/2*delta+(p2_r_lambda_nv+p4_l_lambda_nv)/2*delta_s)*f;
            double dd1_nv2 = ((p1_r_nv2+p3_l_nv2)/2*delta+(p2_r_nv2+p4_l_nv2)/2*delta_s)*f;
            double dd2 = (p1_l+p3_r)/2*delta*f;
            double dd2_lambda = (p1_l_lambda+p3_r_lambda)/2*delta*f;
            double dd2_nv = (p1_l_nv+p3_r_nv)/2*delta*f;
            double dd2_lambda2 = (p1_l_lambda2+p3_r_lambda2)/2*delta*f;
            double dd2_lambda_nv = (p1_l_lambda_nv+p3_r_lambda_nv)/2*delta*f;
            double dd2_nv2 = (p1_l_nv2+p3_r_nv2)/2*delta*f;
            
            freq_ct1 += dd1;
            freq_ct1_lambda += dd1_lambda;
            freq_ct1_nv += dd1_nv;
            freq_ct1_lambda2 += dd1_lambda2;
            freq_ct1_lambda_nv += dd1_lambda_nv;
            freq_ct1_nv2 += dd1_nv2;
            freq_ct2 += dd2;
            freq_ct2_lambda += dd2_lambda;
            freq_ct2_nv += dd2_nv;
            freq_ct2_lambda2 += dd2_lambda2;
            freq_ct2_lambda_nv += dd2_lambda_nv;
            freq_ct2_nv2 += dd2_nv2;

            pf3_l += p3_l*f;
            pf3_l_lambda += p3_l_lambda*f;
            pf3_l_nv += p3_l_nv*f;
            pf4_l += p4_l*f;
            pf4_l_lambda += p4_l_lambda*f;
            pf4_l_nv += pf4_l_nv*f;
            pf1_r += p1_r*f;
            pf1_r_lambda += p1_r_lambda*f;
            pf1_r_nv += p1_r_nv*f;
            pf2_r += p2_r*f;
            pf2_r_lambda += p2_r_lambda*f;
            pf2_r_nv += p2_r_nv*f;
            pf3_r += p3_r*f;
            pf3_r_lambda += p3_r_lambda*f;
            pf3_r_nv += p3_r_nv*f;
            pf1_l += p1_l*f;
            pf1_l_lambda += p1_l_lambda*f;
            pf1_l_nv += p1_l_nv*f;
        }
        freq_ct1 = (1-eps)*freq_ct1;
        freq_ct1_lambda = (1-eps)*freq_ct1_lambda;
        freq_ct1_nv = (1-eps)*freq_ct1_nv;
        freq_ct2 = (1-eps)*freq_ct2;
        freq_ct2_lambda = (1-eps)*freq_ct2_lambda;
        freq_ct2_nv = (1-eps)*freq_ct2_nv;
        pf3_l = (1-eps)*pf3_l;
        pf4_l = (1-eps)*pf4_l;
        pf1_r = (1-eps)*pf1_r;
        pf2_r = (1-eps)*pf2_r;
        pf3_r = (1-eps)*pf3_r;
        pf1_l = (1-eps)*pf1_l;
        freq_ct1_lambda2 = (1-eps)*freq_ct1_lambda2;
        freq_ct1_lambda_nv = (1-eps)*freq_ct1_lambda_nv;
        freq_ct1_nv2 = (1-eps)*freq_ct1_nv2;
        freq_ct2_lambda2 = (1-eps)*freq_ct2_lambda2;
        freq_ct2_lambda_nv = (1-eps)*freq_ct2_lambda_nv;
        freq_ct2_nv2 = (1-eps)*freq_ct2_nv2;
        pf3_l_lambda = (1-eps)*pf3_l_lambda;
        pf3_l_nv = (1-eps)*pf3_l_nv;
        pf4_l_lambda = (1-eps)*pf4_l_lambda;
        pf4_l_nv = (1-eps)*pf4_l_nv;
        pf1_r_lambda = (1-eps)*pf1_r_lambda;
        pf1_r_nv = (1-eps)*pf1_r_nv;
        pf2_r_lambda = (1-eps)*pf2_r_lambda;
        pf2_r_nv = (1-eps)*pf2_r_nv;
        pf3_r_lambda = (1-eps)*pf3_r_lambda;
        pf3_r_nv = (1-eps)*pf3_r_nv;
        pf1_l_lambda = (1-eps)*pf1_l_lambda;
        pf1_l_nv = (1-eps)*pf1_l_nv;
        
        double freq_ga1 = freq_ct1;
        double freq_ga1_lambda = freq_ct1_lambda;
        double freq_ga1_nv = freq_ct1_nv;
        double freq_ga1_lambda2 = freq_ct1_lambda2;
        double freq_ga1_lambda_nv = freq_ct1_lambda_nv;
        double freq_ga1_nv2 = freq_ct1_nv2;
        double freq_ga2 = freq_ct2;
        double freq_ga2_lambda = freq_ct2_lambda;
        double freq_ga2_nv = freq_ct2_nv;
        double freq_ga2_lambda2 = freq_ct2_lambda2;
        double freq_ga2_lambda_nv = freq_ct2_lambda_nv;
        double freq_ga2_nv2 = freq_ct2_nv2;
        double freq_ct3 = freq_ct1*(1-seq_error[n]) + (1-freq_ct1)*seq_error[n]/3;
        double freq_cc3 = (1-freq_ct1)*(1-seq_error[n]) + freq_ct1*seq_error[n]/3;
        double freq_ct4 = freq_ct2*(1-seq_error[2*ncycle-1-n]) + (1-freq_ct2)*seq_error[2*ncycle-1-n]/3;
        double freq_cc4 = (1-freq_ct2)*(1-seq_error[2*ncycle-1-n]) + freq_ct2*seq_error[2*ncycle-1-n]/3;
        double freq_ga3 = freq_ga1*(1-seq_error[2*ncycle-1-n]) + (1-freq_ga1)*seq_error[2*ncycle-1-n]/3;
        double freq_gg3 = (1-freq_ga1)*(1-seq_error[2*ncycle-1-n]) + freq_ga1*seq_error[2*ncycle-1-n]/3;
        double freq_ga4 = freq_ga2*(1-seq_error[n]) + (1-freq_ga2)*seq_error[n]/3;
        double freq_gg4 = (1-freq_ga2)*(1-seq_error[n]) + freq_ga2*seq_error[n]/3;
        double freq_ct3_lambda = freq_ct1_lambda*(1-4.0/3.0*seq_error[n]); //double freqCC3_lambda =-freq_ct1_lambda*(1-4.0/3.0*seq_error[n]);
        double freq_ct4_lambda = freq_ct2_lambda*(1-4.0/3.0*seq_error[2*ncycle-1-n]); //double freqCC4_lambda =-freq_ct2_lambda*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double freq_ga3_lambda = freq_ga1_lambda*(1-4.0/3.0*seq_error[2*ncycle-1-n]); //double freqGG3_lambda =-freq_ga1_lambda*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double freq_ga4_lambda = freq_ga2_lambda*(1-4.0/3.0*seq_error[n]); //double freqGG4_lambda =-freq_ga2_lambda*(1-4.0/3.0*seq_error[n]);
        double freq_ct3_nv = freq_ct1_nv*(1-4.0/3.0*seq_error[n]); //double freqCC3_nv =-freq_ct1_nv*(1-4.0/3.0*seq_error[n]);
        double freq_ct4_nv = freq_ct2_nv*(1-4.0/3.0*seq_error[2*ncycle-1-n]); //double freqCC4_nv =-freq_ct2_nv*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double freq_ga3_nv = freq_ga1_nv*(1-4.0/3.0*seq_error[2*ncycle-1-n]); //double freqGG3_nv =-freq_ga1_nv*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double freq_ga4_nv = freq_ga2_nv*(1-4.0/3.0*seq_error[n]); //double freqGG4_nv =-freq_ga2_nv*(1-4.0/3.0*seq_error[n]);
        //        double pf3_l1 = pf3_l*(1-4.0/3.0*seq_error[n]);
        //        double pf3_r1 = pf3_r*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        //        double pf1_r1 = pf1_r*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        //        double pf1_l1 = pf1_l*(1-4.0/3.0*seq_error[n]);
        //        double pf4_l1 = pf4_l*(1-4.0/3.0*seq_error[n]);
        //        double pf2_r1 = pf2_r*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double pf3_l1 = (pf1_r+pf3_l)/2*(1-4.0/3.0*seq_error[n]); // d freq_ct3/d delta
        double pf3_r1 = (pf1_l+pf3_r)/2*(1-4.0/3.0*seq_error[2*ncycle-1-n]); // d freq_ct4/d delta
        double pf1_r1 = (pf1_r+pf3_l)/2*(1-4.0/3.0*seq_error[2*ncycle-1-n]); // d freq_ga3/d delta
        double pf1_l1 = (pf1_l+pf3_r)/2*(1-4.0/3.0*seq_error[n]); // d freq_ga4/d delta
        double pf4_l1 = (pf2_r+pf4_l)/2*(1-4.0/3.0*seq_error[n]); // d freq_ct3/d delta_s
        double pf2_r1 = (pf2_r+pf4_l)/2*(1-4.0/3.0*seq_error[2*ncycle-1-n]); // d freq_ga3/ d delta_s
        double freq_ct3_lambda2 = freq_ct1_lambda2*(1-4.0/3.0*seq_error[n]);
        double freq_ct4_lambda2 = freq_ct2_lambda2*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double freq_ga3_lambda2 = freq_ga1_lambda2*(1-4.0/3.0*seq_error[2*ncycle-1-n]); //double freqGG3_lambda =-freq_ga1_lambda*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double freq_ga4_lambda2 = freq_ga2_lambda2*(1-4.0/3.0*seq_error[n]); //double freqGG4_lambda =-freq_ga2_lambda*(1-4.0/3.0*seq_error[n]);
        double pf3_l1_lambda = (pf1_r_lambda+pf3_l_lambda)/2*(1-4.0/3.0*seq_error[n]); // d^2 freq_ct3/d delta d lambda
        double pf3_r1_lambda = (pf1_l_lambda+pf3_r_lambda)/2*(1-4.0/3.0*seq_error[2*ncycle-1-n]); // d^2 freq_ct4/d delta d lambda
        double pf1_r1_lambda = (pf1_r_lambda+pf3_l_lambda)/2*(1-4.0/3.0*seq_error[2*ncycle-1-n]); // d^2 freq_ga3/d delta d lambda
        double pf1_l1_lambda = (pf1_l_lambda+pf3_r_lambda)/2*(1-4.0/3.0*seq_error[n]); // d^2 freq_ga4/d delta d lambda
        double pf4_l1_lambda = (pf2_r_lambda+pf4_l_lambda)/2*(1-4.0/3.0*seq_error[n]); // d^2 freq_ct3/d delta_s d lambda
        double pf2_r1_lambda = (pf2_r_lambda+pf4_l_lambda)/2*(1-4.0/3.0*seq_error[2*ncycle-1-n]); // d^2 freq_ga3/d delta_s d lambda
        double pf3_l1_nv = (pf1_r_nv+pf3_l_nv)/2*(1-4.0/3.0*seq_error[n]); // d^2 freq_ct3/d delta d nv
        double pf3_r1_nv = (pf1_l_nv+pf3_r_nv)/2*(1-4.0/3.0*seq_error[2*ncycle-1-n]); // d^2 freq_ct4/d delta d nv
        double pf1_r1_nv = (pf1_r_nv+pf3_l_nv)/2*(1-4.0/3.0*seq_error[2*ncycle-1-n]); // d^2 freq_ga3/d delta d nv
        double pf1_l1_nv = (pf1_l_nv+pf3_r_nv)/2*(1-4.0/3.0*seq_error[n]); // d^2 freq_ga4/d delta d nv
        double pf4_l1_nv = (pf2_r_nv+pf4_l_nv)/2*(1-4.0/3.0*seq_error[n]); // d^2 freq_ct3/d delta_s d nv
        double pf2_r1_nv = (pf2_r_nv+pf4_l_nv)/2*(1-4.0/3.0*seq_error[2*ncycle-1-n]); // d^2 freq_ga3/d delta_s d nv
        double freq_ct3_lambda_nv = freq_ct1_lambda_nv*(1-4.0/3.0*seq_error[n]);
        double freq_ct4_lambda_nv = freq_ct2_lambda_nv*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double freq_ga3_lambda_nv = freq_ga1_lambda_nv*(1-4.0/3.0*seq_error[2*ncycle-1-n]); //double freqGG3_lambda =-freq_ga1_lambda*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double freq_ga4_lambda_nv = freq_ga2_lambda_nv*(1-4.0/3.0*seq_error[n]); //double freqGG4_lambda =-freq_ga2_lambda*(1-4.0/3.0*seq_error[n]);
        double freq_ct3_nv2 = freq_ct1_nv2*(1-4.0/3.0*seq_error[n]);
        double freq_ct4_nv2 = freq_ct2_nv2*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double freq_ga3_nv2 = freq_ga1_nv2*(1-4.0/3.0*seq_error[2*ncycle-1-n]); //double freqGG3_lambda =-freq_ga1_lambda*(1-4.0/3.0*seq_error[2*ncycle-1-n]);
        double freq_ga4_nv2 = freq_ga2_nv2*(1-4.0/3.0*seq_error[n]); //double freqGG4_lambda =-freq_ga2_lambda*(1-4.0/3.0*seq_error[n]);
        double freq[8], freq_lambda[8], freq_delta[8], freq_deltas[8], freq_nv[8], count[8], freq_lambda2[8], freq_nv2[8], freq_lambda_delta[8], freq_lambda_deltas[8], freq_delta_nv[8], freq_deltas_nv[8], freq_lambda_nv[8];
        freq[0] = freq_ct3; freq[1] = freq_cc3; freq[2] = freq_ct4; freq[3] = freq_cc4;
        freq[4] = freq_ga3; freq[5] = freq_gg3; freq[6] = freq_ga4; freq[7] = freq_gg4;
        freq_lambda[0] = freq_ct3_lambda; freq_lambda[1] = -freq_ct3_lambda; freq_lambda[2] = freq_ct4_lambda; freq_lambda[3] = -freq_ct4_lambda;
        freq_lambda[4] = freq_ga3_lambda; freq_lambda[5] = -freq_ga3_lambda; freq_lambda[6] = freq_ga4_lambda; freq_lambda[7] = -freq_ga4_lambda;
        freq_delta[0] = pf3_l1; freq_delta[1] = -pf3_l1; freq_delta[2] = pf3_r1; freq_delta[3] = -pf3_r1;
        freq_delta[4] = pf1_r1; freq_delta[5] = -pf1_r1; freq_delta[6] = pf1_l1; freq_delta[7] = -pf1_l1;
        freq_deltas[0] = pf4_l1; freq_deltas[1] = -pf4_l1; freq_deltas[2] = 0; freq_deltas[3] = 0;
        freq_deltas[4] = pf2_r1; freq_deltas[5] = -pf2_r1; freq_deltas[6] = 0; freq_deltas[7] = 0;
        freq_nv[0] = freq_ct3_nv; freq_nv[1] = -freq_ct3_nv; freq_nv[2] = freq_ct4_nv; freq_nv[3] = -freq_ct4_nv;
        freq_nv[4] = freq_ga3_nv; freq_nv[5] = -freq_ga3_nv; freq_nv[6] = freq_ga4_nv; freq_nv[7] = -freq_ga4_nv;
        count[0] = scale_ct[n]*freq_ct[n]; count[1] = scale_ct[n]*(1-freq_ct[n]);
        count[2] = scale_ct[2*ncycle-1-n]*freq_ct[2*ncycle-1-n]; count[3] = scale_ct[2*ncycle-1-n]*(1-freq_ct[2*ncycle-1-n]);
        count[4] = scale_ga[n]*freq_ga[n]; count[5] = scale_ga[n]*(1-freq_ga[n]);
        count[6] = scale_ga[2*ncycle-1-n]*freq_ga[2*ncycle-1-n]; count[7] = scale_ga[2*ncycle-1-n]*(1-freq_ga[2*ncycle-1-n]);
        freq_lambda2[0] = freq_ct3_lambda2; freq_lambda2[1] = -freq_ct3_lambda2; freq_lambda2[2] = freq_ct4_lambda2; freq_lambda2[3] = -freq_ct4_lambda2;
        freq_lambda2[4] = freq_ga3_lambda2; freq_lambda2[5] = -freq_ga3_lambda2; freq_lambda2[6] = freq_ga4_lambda2; freq_lambda2[7] = -freq_ga4_lambda2;
        freq_nv2[0] = freq_ct3_nv2; freq_nv2[1] = -freq_ct3_nv2; freq_nv2[2] = freq_ct4_nv2; freq_nv2[3] = -freq_ct4_nv2;
        freq_nv2[4] = freq_ga3_nv2; freq_nv2[5] = -freq_ga3_nv2; freq_nv2[6] = freq_ga4_nv2; freq_nv2[7] = -freq_ga4_nv2;
        freq_lambda_delta[0] = pf3_l1_lambda; freq_lambda_delta[1] = -pf3_l1_lambda; freq_lambda_delta[2] = pf3_r1_lambda; freq_lambda_delta[3] = -pf3_r1_lambda;
        freq_lambda_delta[4] = pf1_r1_lambda; freq_lambda_delta[5] = -pf1_r1_lambda; freq_lambda_delta[6] = pf1_l1_lambda; freq_lambda_delta[7] = -pf1_l1_lambda;
        freq_lambda_deltas[0] = pf4_l1_lambda; freq_lambda_deltas[1] = -pf4_l1_lambda; freq_lambda_deltas[2] = 0; freq_lambda_deltas[3] = 0;
        freq_lambda_deltas[4] = pf2_r1_lambda; freq_lambda_deltas[5] = -pf2_r1_lambda; freq_lambda_deltas[6] = 0; freq_lambda_deltas[7] = 0;
        freq_delta_nv[0] = pf3_l1_nv; freq_delta_nv[1] = -pf3_l1_nv; freq_delta_nv[2] = pf3_r1_nv; freq_delta_nv[3] = -pf3_r1_nv;
        freq_delta_nv[4] = pf1_r1_nv; freq_delta_nv[5] = -pf1_r1_nv; freq_delta_nv[6] = pf1_l1_nv; freq_delta_nv[7] = -pf1_l1_nv;
        freq_deltas_nv[0] = pf4_l1_nv; freq_deltas_nv[1] = -pf4_l1_nv; freq_deltas_nv[2] = 0; freq_deltas_nv[3] = 0;
        freq_deltas_nv[4] = pf2_r1_nv; freq_deltas_nv[5] = -pf2_r1_nv; freq_deltas_nv[6] = 0; freq_deltas_nv[7] = 0;
        freq_lambda_nv[0] = freq_ct3_lambda_nv; freq_lambda_nv[1] = -freq_ct3_lambda_nv; freq_lambda_nv[2] = freq_ct4_lambda_nv; freq_lambda_nv[3] = -freq_ct4_lambda_nv;
        freq_lambda_nv[4] = freq_ga3_lambda_nv; freq_lambda_nv[5] = -freq_ga3_lambda_nv; freq_lambda_nv[6] = freq_ga4_lambda_nv; freq_lambda_nv[7] = -freq_ga4_lambda_nv;
        for (int j=0;j<8;j++){
            if (freq[j]>0){
                A[0][0] += -count[j]/pow(freq[j],2)*pow(freq_lambda[j],2)+count[j]/freq[j]*freq_lambda2[j];
                A[0][1] += -count[j]/pow(freq[j],2)*freq_lambda[j]*freq_delta[j]+count[j]/freq[j]*freq_lambda_delta[j];
                A[0][2] += -count[j]/pow(freq[j],2)*freq_lambda[j]*freq_deltas[j]+count[j]/freq[j]*freq_lambda_deltas[j];
                A[0][3] += -count[j]/pow(freq[j],2)*freq_lambda[j]*freq_nv[j]+count[j]/freq[j]*freq_lambda_nv[j];
                A[1][1] += -count[j]/pow(freq[j],2)*pow(freq_delta[j],2);
                A[1][2] += -count[j]/pow(freq[j],2)*freq_delta[j]*freq_deltas[j];
                A[1][3] += -count[j]/pow(freq[j],2)*freq_delta[j]*freq_nv[j]+count[j]/freq[j]*freq_delta_nv[j];
                A[2][2] += -count[j]/pow(freq[j],2)*pow(freq_deltas[j],2);
                A[2][3] += -count[j]/pow(freq[j],2)*freq_deltas[j]*freq_nv[j]+count[j]/freq[j]*freq_deltas_nv[j];
                A[3][3] += -count[j]/pow(freq[j],2)*pow(freq_nv[j],2)+count[j]/freq[j]*freq_nv2[j];
            }
        }
    }
    A[1][0] = A[0][1]; A[2][0] = A[0][2]; A[3][0] = A[0][3]; A[2][1] = A[1][2]; A[3][1] = A[1][3]; A[3][2] = A[2][3];
    //cout<<A<<"\n\n";
    neg_inv4x4(A,B);
    //cout<<B<<"\n";
    for (int i=0;i<4;i++){
        for (int j=0;j<4;j++){
            z[i][j] = B[i][j];
        }
    }
}

double error_lik(char reffrag[], char frag[], int L, uint8_t seq_error[],int l_check){
    double l1 = 0;
    for(int i=0;0&&i<L;i++)
      fprintf(stderr,"[%d] %d\n",i,seq_error[i]);
    for (int i=0; i<l_check;i++){
        //cout<<nuc[(int)reffrag[L-i-1]];
        if (reffrag[i]<4 && frag[i]<4){
            double error1 = PHRED.error[seq_error[i]];
            double error1_a_third = PHRED.error_a_third[seq_error[i]];
            if (reffrag[i]==1 && frag[i]==3){ // C to T change, left part
                l1 += log(error1_a_third);
            }else if (reffrag[i]==1 && frag[i]==1){ // C to C, left part
                l1 += log(1-error1);
            }else if(reffrag[i]==2 && frag[i]==0){ // G to A change, left part
                l1 += log(error1_a_third);
            }else if (reffrag[i]==2 && frag[i]==2){ // G to G, left part
                l1 += log(1-error1);
            }else if (reffrag[i]==frag[i]){ // All other possible no changes, left part
                l1 += log(1-error1);
            }else if (reffrag[i]!=frag[i]){ // All other possible changes, left part
                l1 += log(error1_a_third);
            }
        }
        //cout<<(char)(seq_error[i]+33);
        if (reffrag[L-i-1]<4 && frag[L-i-1]<4){
            double error2 = PHRED.error[seq_error[L-i-1]];
            double error2_a_third = PHRED.error_a_third[seq_error[L-i-1]];
            if (reffrag[L-i-1]==1 && frag[L-i-1]==3){ // C to T change, right part
                l1 += log(error2_a_third);
            }else if (reffrag[L-i-1]==1 && frag[L-i-1]==1){ // C to C, right part
                l1 += log(1-error2);
            }else if (reffrag[L-i-1]==2 && frag[L-i-1]==0){ // G to A change, right part
                l1 += log(error2_a_third);
            }else if (reffrag[L-i-1]==2 && frag[L-i-1]==2){ // G to G, right part
                l1 += log(1-error2);
            }else if (reffrag[L-i-1]!=frag[L-i-1]){ // All other possible no changes, right part
                l1 += log(error2_a_third);
            }else if (reffrag[L-i-1]==frag[L-i-1]){ // All other possible changes, right part
                l1 += log(1-error2);
            }
        }
        //cout<<"Position "<<"L-i-1 "<<nuc[(int)reffrag[L-i-1]]<<nuc[(int)frag[L-i-1]]<<" "<<seq_error[L-i-1]<<" "<<l1;
    }
    //    fprintf(stderr,"LEN: %d l1: %f\n",L,l1); exit(0);
    return exp(l1);
}

// Calculate the observation likelihood based on the Ancient model/ biotin model
// additive mode -> multiplicity model + speed up
double pmd_lik_b(char reffrag[], char frag[], int L, double lambda, double delta, double delta_s, double nv, uint8_t seq_error[],double tol,int l_check){
#if 0
  for(int i=0;i<L;i++){
    fprintf(stderr,"%d) reffrag: %d frag: %d L:%d lambda: %f delta: %f delata_s: %f nv: %f seqerr: %d tol: %e\n",i,reffrag[i],frag[i],L,lambda,delta,delta_s,nv,(int) seq_error[i],tol);
  }
  exit(0);
#endif
    double l_pmd=0; //Likelihood
    double p = 0;
    // To change the additive effects to multiplicative effects
    double exterm_s = 0; // to replace delta_s
    double exterm = 0; // to replace delta
    //Investigate each possible left and right 5' overhang pair with (l,r) <= l_check (15)
    for (int l=0; l<=l_check; l++){
        double pl = 0.5*lambda*pow(1-lambda,l)/(1-pow(1-lambda,L-1));
        if (l==0){
            pl += 0.5;
        }
        for (int r=0; r<=l_check; r++){
            double pr = 0.5*lambda*pow(1-lambda,r)/(1-pow(1-lambda,L-1));
            if (r == 0){
                pr += 0.5;
            }
            // Joint probability of (l,r)
            double dp = 4*pl*pr/(3+(1-pow(1-lambda,L-1)-(L-1)*lambda*pow(1-lambda,L-1))/(pow(1-pow(1-lambda,L-1),2)));
            if (dp > tol){
                // Probability
                double pnick = 0;
                for (int npos=l; npos<=l_check-1; npos++){ //Nick is within left l_check region
                    double l2 = 0;
                    for (int i=0; i<l_check; i++){
                        double error1 = PHRED.error[seq_error[i]];
                        double error1_a_third = PHRED.error_a_third[seq_error[i]];
                        exterm_s = delta_s-4*delta_s*error1_a_third;
                        exterm = delta-4*delta*error1_a_third;
                        if (reffrag[i] < 4 && frag[i] < 4){
                            if (reffrag[i]==1 && frag[i]==3 && i<=l-1){// C to T change, left single strand part
                                l2 += log(std::min(error1_a_third+exterm_s,MAX0));
                            }else if (reffrag[i]==2 && frag[i]==0 && i<=l-1){ // G to A change, left single strand part
                                l2 += log(std::min(error1_a_third,MAX0));
                            }else if (reffrag[i]==1 && frag[i]==1 && i<=l-1){ // C to C, left single strand part
			      l2 += log(std::max(1-error1-exterm_s,MIN0));
                            }else if (reffrag[i]==2 && frag[i]==2 && i<=l-1){ // G to G, left single strand part
			      l2 += log(std::max(1-error1,MIN0));
                            }else if (reffrag[i]==1 && frag[i]==3 && i<=npos){ // C to T change, left double strand part before nick
                                l2 += log(std::min(error1_a_third+exterm,MAX0));
                            }else if (reffrag[i]==2 && frag[i]==0 && i<=npos){ // G to A change, left double strand part before nick
                                l2 += log(std::min(error1_a_third,MAX0));
                            }else if (reffrag[i]==1 && frag[i]==1 && i<=npos){ // C to C, left double strand part before nick
			      l2 += log(std::max(1-error1-exterm,MIN0));
                            }else if (reffrag[i]==2 && frag[i]==2 && i<=npos){ // G to G, left double strand part before nick
			      l2 += log(std::max(1-error1,MIN0));
                            }else if (reffrag[i]==1 && frag[i]==3 && i>npos){ // C to T change, left double strand part after nick
                                l2 += log(std::min(error1_a_third,MAX0));
                            }else if (reffrag[i]==2 && frag[i]==0 && i>npos){ // G to A change, left double strand part after nick
                                l2 += log(std::min(error1_a_third+exterm,MAX0));
                            }else if (reffrag[i]==1 && frag[i]==1 && i>npos){ // C to C, left double strand part after nick
			      l2 += log(std::max(1-error1,MIN0));
                            }else if (reffrag[i]==2 && frag[i]==2 && i>npos){ // G to G, left double strand part after nick
			      l2 += log(std::max(1-error1-exterm,MIN0));
                            }else if (reffrag[i]==frag[i]){ // All other possible no changes
			      l2 += log(std::max(1-error1,MIN0));
                            }else if (reffrag[i]!=frag[i]){ // All other possible changes
                                l2 += log(std::min(error1_a_third,MAX0));
                            }
                        }
                        //cout << "l2 " <<l2<<"\n";
                        double error2 = PHRED.error[seq_error[L-i-1]];
                        double error2_a_third = PHRED.error_a_third[seq_error[L-i-1]];
                        exterm_s = delta_s-4*delta_s*error2_a_third;
                        exterm = delta-4*delta*error2_a_third;
                        if (reffrag[L-i-1] < 4 && frag[L-i-1] < 4){
                            if (reffrag[L-i-1]==2 && frag[L-i-1]==0 && i <= r-1){ // G to A change, right single strand part
                                l2 += log(std::min(error2_a_third+exterm_s,MAX0));
				//cout<<log(std::min(error2_a_third+exterm_s,MAX0))<<"\n";
                            }else if(reffrag[L-i-1]==1 && frag[L-i-1]==3 && i <= r-1){ // C to T change, right single strand part
                                l2 += log(std::min(error2_a_third,MAX0));
                                //cout<<log(std::min(error2_a_third,MAX0))<<"\n";
                            }else if(reffrag[L-i-1]==2 && frag[L-i-1]==2 && i <= r-1){ // G to G, right single strand part
			      l2 += log(std::max(1-error2-exterm_s,MIN0));
                            }else if(reffrag[L-i-1]==1 && frag[L-i-1]==1 && i <= r-1){ // C to C, right single strand part
			      l2 += log(std::max(1-error2,MIN0));
                            }else if (reffrag[L-i-1]==2 && frag[L-i-1]==0){ // G to A change, right double strand part
                                l2 += log(std::min(error2_a_third+exterm,MAX0));
                            }else if (reffrag[L-i-1]==1 && frag[L-i-1]==3){ // C to T change, right double strand part
                                l2 += log(std::min(error2_a_third,MAX0));
                            }else if (reffrag[L-i-1]==2 && frag[L-i-1]==2){ // G to G, right double strand part
			      l2 += log(std::max(1-error2-exterm,MIN0));
                            }else if (reffrag[L-i-1]==1 && frag[L-i-1]==1){ // C to C, right double strand part
                                l2 += log(std::max(1-error2,MIN0));
                            }else if (reffrag[L-i-1]==frag[L-i-1]){ // All other possible no changes
                                l2 += log(std::max(1-error2,MIN0));
                            }else if (reffrag[L-i-1]!=frag[L-i-1]){ // All other changes
                                l2 += log(std::min(error2_a_third,MAX0));
                            }
                        }
		//cout<<i<<" "<<nuc[reffrag[i]]<<" "<<nuc[frag[i]]<<" "<<nuc[reffrag[L-i-1]]<<" "<<nuc[frag[L-i-1]]<<" Hello l2 "<<l2<<"\n";
                    }
                    double dpnick = nv/(1+(L-l-r-2)*nv);
		    //cout<<i<<" l2 "<<MAX0<<" "<<MIN0<<" "<<l2<<"\n";
                    l_pmd += exp(l2)*dp*dpnick;
                    pnick += dpnick;
                }
                
                for (int npos = L-l_check-1; npos <= L-r-1; npos++){ //Nick is within right l_check region
                    double l2 = 0;
                    for (int i=0; i<l_check; i++){
                        double error2 = PHRED.error[seq_error[L-i-1]];
                        double error2_a_third = PHRED.error_a_third[seq_error[L-i-1]];
                        exterm_s = delta_s-4*delta_s*error2_a_third;
                        exterm = delta-4*delta*error2_a_third;
                        if (reffrag[L-i-1] < 4 && frag[L-i-1] < 4){
                            if (reffrag[L-i-1]==2 && frag[L-i-1]==0 && i <= r-1){ // G to A change, right single strand part
                                l2 += log(std::min(error2_a_third+exterm_s,MAX0));
                            }else if(reffrag[L-i-1]==1 && frag[L-i-1]==3 && i <= r-1){ // C to T change, right single strand part
                                l2 += log(std::min(error2_a_third,MAX0));
                            }else if(reffrag[L-i-1]==2 && frag[L-i-1]==2 && i <= r-1){ // G to G, right single strand part
                                l2 += log(std::max(1-error2-exterm_s,MIN0));
                            }else if(reffrag[L-i-1]==1 && frag[L-i-1]==1 && i <= r-1){ // C to C, right single strand part
                                l2 += log(std::max(1-error2,MIN0));
                            }else if (reffrag[L-i-1]==2 && frag[L-i-1]==0 && i <= L-npos-1){ // G to A change, right double strand part, right of the nick
                                l2 += log(std::min(error2_a_third+exterm,MAX0));
                            }else if (reffrag[L-i-1]==1 && frag[L-i-1]==3 && i <= L-npos-1){ // C to T change, right double strand part, right of the nick
                                l2 += log(std::min(error2_a_third,MAX0));
                            }else if (reffrag[L-i-1]==2 && frag[L-i-1]==2 && i <= L-npos-1){ // G to G, right double strand part, right of the nick
                                l2 += log(std::max(1-error2-exterm,MIN0));
                            }else if (reffrag[L-i-1]==1 && frag[L-i-1]==1 && i <= L-npos-1){ // C to C, right double strand part, right of the nick
                                l2 += log(std::max(1-error2,MIN0));
                            }else if (reffrag[L-i-1]==2 && frag[L-i-1]==0 && i > L-npos-1){ // G to A, right double strand part, left of the nick
                                l2 += log(std::min(error2_a_third,MAX0));
                            }else if (reffrag[L-i-1]==1 && frag[L-i-1]==3 && i > L-npos-1){ // C to T, right double strand part, left of the nick
                                l2 += log(std::min(error2_a_third+exterm,MAX0));
                            }else if (reffrag[L-i-1]==2 && frag[L-i-1]==2 && i > L-npos-1){ // G to G, right double strand part, left of the nick
                                l2 += log(std::max(1-error2,MIN0));
                            }else if (reffrag[L-i-1]==1 && frag[L-i-1]==1 && i > L-npos-1){ // C to C, right double strand part, left of the nick
                                l2 += log(std::max(1-error2-exterm,MIN0));
                            }else if (reffrag[L-i-1]==frag[L-i-1]){ // All other possible no changes
                                l2 += log(std::max(1-error2,MIN0));
                            }else if (reffrag[L-i-1]!=frag[L-i-1]){ // All other possible changes
                                l2 += log(std::min(error2_a_third,MAX0));
                            }
                        }
                        
                        double error1 = PHRED.error[seq_error[i]];
                        double error1_a_third = PHRED.error_a_third[seq_error[i]];
                        exterm_s = delta_s-4*delta_s*error1_a_third;
                        exterm = delta-4*delta*error1_a_third;
                        if (reffrag[i] < 4 && frag[i] < 4){
                            if (reffrag[i]==1 && frag[i]==3 && i<=l-1){ // C to T change, left single strand part
                                l2 += log(std::min(error1_a_third+exterm_s,MAX0));
                            }else if (reffrag[i]==2 && frag[i]==0 && i<=l-1){ // G to A change, left single strand part
                                l2 += log(std::min(error1_a_third,MAX0));
                            }else if (reffrag[i]==1 && frag[i]==1 && i<=l-1){ // C to C, left single strand part
                                l2 += log(std::max(1-error1-exterm_s,MIN0));
                            }else if (reffrag[i]==2 && frag[i]==2 && i<=l-1){ // G to G, left single strand part
                                l2 += log(std::max(1-error1,MIN0));
                            }else if (reffrag[i]==1 && frag[i]==3){ // C to T change, left double strand part
                                l2 += log(std::min(error1_a_third+exterm,MAX0));
                            }else if (reffrag[i]==2 && frag[i]==0){ // G to A change, left double strand part
                                l2 += log(std::min(error1_a_third,MAX0));
                            }else if (reffrag[i]==1 && frag[i]==1){ // C to C, left double strand part
                                l2 += log(std::max(1-error1-exterm,MIN0));
                            }else if (reffrag[i]==2 && frag[i]==2){ // G to G, left double strand part
                                l2 += log(std::max(1-error1,MIN0));
                            }else if (reffrag[i]==frag[i]){ // All other possible no changes
                                l2 += log(std::max(1-error1,MIN0));
                            }else if (reffrag[i]!=frag[i]){ // All other possible changes
                                l2 += log(std::min(error1_a_third,MAX0));
                            }
                        }
                    }
                    double dpnick = npos < L-r-1 ? nv/(1+(L-l-r-2)*nv) : (1-nv)/(1+(L-l-r-2)*nv);
                    l_pmd += exp(l2)*dp*dpnick;
                    pnick += dpnick;
                }
                
                //nick occurring outside both l_check region
                double l2 = 0;
                for (int i=0; i<l_check; i++){
                    double error1 = PHRED.error[seq_error[i]];
                    double error1_a_third = PHRED.error_a_third[seq_error[i]];
                    exterm_s = delta_s-4*delta_s*error1_a_third;
                    exterm = delta-4*delta*error1_a_third;
                    if (reffrag[i] < 4 && frag[i] < 4){
                        if (reffrag[i]==1 && frag[i]==3 && i<=l-1){ // C to T change, left single strand part
                            l2 += log(std::min(error1_a_third+exterm_s,MAX0));
                        }else if (reffrag[i]==2 && frag[i]==0 && i<=l-1){ // G to A change, left single strand part
                            l2 += log(std::min(error1_a_third,MAX0));
                        }else if (reffrag[i]==1 && frag[i]==1 && i<=l-1){ // C to C, left single strand part
                            l2 += log(std::max(1-error1-exterm_s,MIN0));
                        }else if (reffrag[i]==2 && frag[i]==2 && i<=l-1){ // G to G, left single strand part
                            l2 += log(std::max(1-error1,MIN0));
                        }else if (reffrag[i]==1 && frag[i]==3 && i>l-1){ // C to T change, left double strand part
                            l2 += log(std::min(error1_a_third+exterm,MAX0));
                        }else if (reffrag[i]==2 && frag[i]==0 && i>l-1){ // G to A change, left double strand part
                            l2 += log(std::min(error1_a_third,MAX0));
                        }else if (reffrag[i]==1 && frag[i]==1 && i>l-1){ // C to C, left double strand part
                            l2 += log(std::max(1-error1-exterm,MIN0));
                        }else if (reffrag[i]==2 && frag[i]==2 && i>l-1){ // G to G, left double strand part
                            l2 += log(std::max(1-error1,MIN0));
                        }else if (reffrag[i]==frag[i]){ // All other possible no changes
			  l2 += log(std::max(1-error1,MIN0));
                        }else if (reffrag[i]!=frag[i]){ // All other possible changes
                            l2 += log(std::min(error1_a_third,MAX0));
                        }
                    }
                    
                    double error2 = PHRED.error[seq_error[L-i-1]];
                    double error2_a_third = PHRED.error_a_third[seq_error[L-i-1]];
                    exterm_s = delta_s-4*delta_s*error2_a_third;
                    exterm = delta-4*delta*error2_a_third;
                    if (reffrag[L-i-1] < 4 && frag[L-i-1] < 4){
                        if (reffrag[L-i-1]==2 && frag[L-i-1]==0 && i <= r-1){ // G to A change, right single strand part
                            l2 += log(std::min(error2_a_third+exterm_s,MAX0));
                        }else if(reffrag[L-i-1]==1 && frag[L-i-1]==3 && i <= r-1){ // C to T change, right single strand part
                            l2 += log(std::min(error2_a_third,MAX0));
                        }else if(reffrag[L-i-1]==2 && frag[L-i-1]==2 && i <= r-1){ // G to G, right single strand part
                            l2 += log(std::max(1-error2-exterm_s,MIN0));
                        }else if(reffrag[L-i-1]==1 && frag[L-i-1]==1 && i <= r-1){ // C to C, right single strand part
                            l2 += log(std::max(1-error2,MIN0));
                        }else if (reffrag[L-i-1]==2 && frag[L-i-1]==0 && i > r-1){ // G to A change, right double strand part
                            l2 += log(std::min(error2_a_third+exterm,MAX0));
                        }else if (reffrag[L-i-1]==1 && frag[L-i-1]==3 && i > r-1){ // C to T change, right double strand part
                            l2 += log(std::min(error2_a_third,MAX0));
                        }else if (reffrag[L-i-1]==2 && frag[L-i-1]==2 && i > r-1){ // G to G, right double strand part
                            l2 += log(std::max(1-error2-exterm,MIN0));
                        }else if (reffrag[L-i-1]==1 && frag[L-i-1]==1 && i > r-1){ // C to C, right double strand part
                            l2 += log(std::max(1-error2,MIN0));
                        }else if (reffrag[L-i-1]==frag[L-i-1]){ // All other possible no changes
                            l2 += log(std::max(1-error2,MIN0));
                        }else if (reffrag[L-i-1]!=frag[L-i-1]){ // All other possible changes
                            l2 += log(std::min(error2_a_third,MAX0));
                        }
                    }
                }
                l_pmd += exp(l2)*dp*(1-pnick);
            }
            p += dp;
        }
        
        for (int r=l_check+1; r<=L-2-l; r++){ // To guarantee l+r < = L-2
            double pr = 0.5*lambda*pow(1-lambda,r)/(1-pow(1-lambda,L-1));
            if (r == 0){
                pr += 0.5;
            }
            double dp = 4*pl*pr/(3+(1-pow(1-lambda,L-1)-(L-1)*lambda*pow(1-lambda,L-1))/(pow(1-pow(1-lambda,L-1),2)));
            if (dp >= tol){
                double pnick = 0;
                for (int npos=l; npos<=(l_check-1 < L-r-1 ? l_check-1 : L-r-1); npos++){ //Nick is within left l_check region
                    double l2 = 0;
                    for (int i=0; i<l_check; i++){
                        double error1 = PHRED.error[seq_error[i]];
                        double error1_a_third = PHRED.error_a_third[seq_error[i]];
                        exterm_s = delta_s-4*delta_s*error1_a_third;
                        exterm = delta-4*delta*error1_a_third;
                        if (reffrag[i] < 4 && frag[i] < 4){
                            if (reffrag[i]==1 && frag[i]==3 && i<=l-1){// C to T change, left single strand part
                                l2 += log(std::min(error1_a_third+exterm_s,MAX0));
                            }else if (reffrag[i]==2 && frag[i]==0 && i<=l-1){ // G to A change, left single strand part
                                l2 += log(std::min(error1_a_third,MAX0));
                            }else if (reffrag[i]==1 && frag[i]==1 && i<=l-1){ // C to C, left single strand part
                                l2 += log(std::max(1-error1-exterm_s,MIN0));
                            }else if (reffrag[i]==2 && frag[i]==2 && i<=l-1){ // G to G, left single strand part
                                l2 += log(std::max(1-error1,MIN0));
                            }else if (reffrag[i]==1 && frag[i]==3 && i<=npos){ // C to T change, left double strand part before nick
                                l2 += log(std::min(error1_a_third+exterm,MAX0));
                            }else if (reffrag[i]==2 && frag[i]==0 && i<=npos){ // G to A change, left double strand part before nick
                                l2 += log(std::min(error1_a_third,MAX0));
                            }else if (reffrag[i]==1 && frag[i]==1 && i<=npos){ // C to C, left double strand part before nick
                                l2 += log(std::max(1-error1-exterm,MIN0));
                            }else if (reffrag[i]==2 && frag[i]==2 && i<=npos){ // G to G, left double strand part before nick
                                l2 += log(std::max(1-error1,MIN0));
                            }else if (reffrag[i]==1 && frag[i]==3 && i>npos){ // C to T change, left double strand part after nick
                                l2 += log(std::min(error1_a_third,MAX0));
                            }else if (reffrag[i]==2 && frag[i]==0 && i>npos){ // G to A change, left double strand part after nick
                                l2 += log(std::min(error1_a_third+exterm,MAX0));
                            }else if (reffrag[i]==1 && frag[i]==1 && i>npos){ // C to C, left double strand part after nick
                                l2 += log(std::max(1-error1,MIN0));
                            }else if (reffrag[i]==2 && frag[i]==2 && i>npos){ // G to G, left double strand part after nick
                                l2 += log(std::max(1-error1-exterm,MIN0));
                            }else if (reffrag[i]==frag[i]){ // All other possible no changes
                                l2 += log(std::max(1-error1,MIN0));
                            }else if (reffrag[i]!=frag[i]){ // All other possible changes
                                l2 += log(std::min(error1_a_third,MAX0));
                            }
                        }
                        
                        double error2 = PHRED.error[seq_error[L-i-1]];
                        double error2_a_third = PHRED.error_a_third[seq_error[L-i-1]];
                        exterm_s = delta_s-4*delta_s*error2_a_third;
                        if (reffrag[L-i-1] < 4 && frag[L-i-1] < 4){
                            if (reffrag[L-i-1]==2 && frag[L-i-1]==0){ // G to A change, right single strand part
                                l2 += log(std::min(error2_a_third+exterm_s,MAX0));
                            }else if(reffrag[L-i-1]==1 && frag[L-i-1]==3){ // C to T change, right single strand part
                                l2 += log(std::min(error2_a_third,MAX0));
                            }else if(reffrag[L-i-1]==2 && frag[L-i-1]==2){ // G to G, right single strand part
                                l2 += log(std::max(1-error2-exterm_s,MIN0));
                            }else if(reffrag[L-i-1]==1 && frag[L-i-1]==1){ // C to C, right single strand part
                                l2 += log(std::max(1-error2,MIN0));
                            }else if (reffrag[L-i-1]==frag[L-i-1]){ // All other possible no changes
                                l2 += log(std::max(1-error2,MIN0));
                            }else if (reffrag[L-i-1]!=frag[L-i-1]){ // All other changes
                                l2 += log(std::min(error2_a_third,MAX0));
                            }
                        }
                    }
                    double dpnick = npos < L-r-1 ? nv/(1+(L-l-r-2)*nv) : (1-nv)/(1+(L-l-r-2)*nv);
                    l_pmd += exp(l2)*dp*dpnick;
                    pnick += dpnick;
                }
                //nick occurring outside both l_check region
                double l2 = 0;
                for (int i=0; i<l_check; i++){
                    double error1 = PHRED.error[seq_error[i]];
                    double error1_a_third = PHRED.error_a_third[seq_error[i]];
                    exterm_s = delta_s-4*delta_s*error1_a_third;
                    exterm = delta-4*delta*error1_a_third;
                    if (reffrag[i] < 4 && frag[i] < 4){
                        if (reffrag[i]==1 && frag[i]==3 && i<=l-1){ // C to T change, left single strand part
                            l2 += log(std::min(error1_a_third+exterm_s,MAX0));
                        }else if (reffrag[i]==2 && frag[i]==0 && i<=l-1){ // G to A change, left single strand part
                            l2 += log(std::min(error1_a_third,MAX0));
                        }else if (reffrag[i]==1 && frag[i]==1 && i<=l-1){ // C to C, left single strand part
                            l2 += log(std::max(1-error1-exterm_s,MIN0));
                        }else if (reffrag[i]==2 && frag[i]==2 && i<=l-1){ // G to G, left single strand part
                            l2 += log(std::max(1-error1,MIN0));
                        }else if (reffrag[i]==1 && frag[i]==3 && i>l-1){ // C to T change, left double strand part
                            l2 += log(std::min(error1_a_third+exterm,MAX0));
                        }else if (reffrag[i]==2 && frag[i]==0 && i>l-1){ // G to A change, left double strand part
                            l2 += log(std::min(error1_a_third,MAX0));
                        }else if (reffrag[i]==1 && frag[i]==1 && i>l-1){ // C to C, left double strand part
                            l2 += log(std::max(1-error1-exterm,MIN0));
                        }else if (reffrag[i]==2 && frag[i]==2 && i>l-1){ // G to G, left double strand part
                            l2 += log(std::max(1-error1,MIN0));
                        }else if (reffrag[i]==frag[i]){ // All other possible no changes
                            l2 += log(std::max(1-error1,MIN0));
                        }else if (reffrag[i]!=frag[i]){ // All other possible changes
                            l2 += log(std::min(error1_a_third,MAX0));
                        }
                    }
                    
                    double error2 = PHRED.error[seq_error[L-i-1]];
                    double error2_a_third = PHRED.error_a_third[seq_error[L-i-1]];
                    exterm_s = delta_s-4*delta_s*error2_a_third;
                    if (reffrag[L-i-1] < 4 && frag[L-i-1] < 4){
                        if (reffrag[L-i-1]==2 && frag[L-i-1]==0 && i <= r-1){ // G to A change, right single strand part
                            l2 += log(std::min(error2_a_third+exterm_s,MAX0));
                        }else if(reffrag[L-i-1]==1 && frag[L-i-1]==3 && i <= r-1){ // C to T change, right single strand part
                            l2 += log(std::min(error2_a_third,MAX0));
                        }else if(reffrag[L-i-1]==2 && frag[L-i-1]==2 && i <= r-1){ // G to G, right single strand part
                            l2 += log(std::max(1-error2-exterm_s,MIN0));
                        }else if(reffrag[L-i-1]==1 && frag[L-i-1]==1 && i <= r-1){ // C to C, right single strand part
                            l2 += log(std::max(1-error2,MIN0));
                        }else if (reffrag[L-i-1]==frag[L-i-1]){ // All other possible no changes
                            l2 += log(std::max(1-error2,MIN0));
                        }else if (reffrag[L-i-1]!=frag[L-i-1]){ // All other possible changes
                            l2 += log(std::min(error2_a_third,MAX0));
                        }
                    }
                }
                l_pmd += exp(l2)*dp*(1-pnick);
            }
            p += dp;
        }
    }
    
    for (int r=0; r<=l_check; r++){
        double pr = 0.5*lambda*pow(1-lambda,r)/(1-pow(1-lambda,L-1));
        if (r == 0){
            pr += 0.5;
        }
        for (int l=l_check+1;l<=L-2-r; l++){
            double pl = 0.5*lambda*pow(1-lambda,l)/(1-pow(1-lambda,L-1));
            if (l==0){
                pl += 0.5;
            }
            // Joint probability of (l,r)
            double dp = 4*pl*pr/(3+(1-pow(1-lambda,L-1)-(L-1)*lambda*pow(1-lambda,L-1))/(pow(1-pow(1-lambda,L-1),2)));
            if (dp > tol){
                double pnick = 0;
                for (int npos = (L-l_check-1 > l ? L-l_check-1 : l); npos <= L-r-1; npos++){ //Nick is within right l_check region
                    double l2 = 0;
                    for (int i=0; i<l_check; i++){
                        double error2 = PHRED.error[seq_error[L-i-1]];
                        double error2_a_third = PHRED.error_a_third[seq_error[L-i-1]];
                        exterm_s = delta_s-4*delta_s*error2_a_third;
                        exterm = delta-4*delta*error2_a_third;
                        if (reffrag[L-i-1] < 4 && frag[L-i-1] < 4){
                            if (reffrag[L-i-1]==2 && frag[L-i-1]==0 && i <= r-1){ // G to A change, right single strand part
                                l2 += log(std::min(error2_a_third+exterm_s,MAX0));
                            }else if(reffrag[L-i-1]==1 && frag[L-i-1]==3 && i <= r-1){ // C to T change, right single strand part
                                l2 += log(std::min(error2_a_third,MAX0));
                            }else if(reffrag[L-i-1]==2 && frag[L-i-1]==2 && i <= r-1){ // G to G, right single strand part
                                l2 += log(std::max(1-error2-exterm_s,MIN0));
                            }else if(reffrag[L-i-1]==1 && frag[L-i-1]==1 && i <= r-1){ // C to C, right single strand part
                                l2 += log(std::max(1-error2,MIN0));
                            }else if (reffrag[L-i-1]==2 && frag[L-i-1]==0 && i <= L-npos-1){ // G to A change, right double strand part, right of the nick
                                l2 += log(std::min(error2_a_third+exterm,MAX0));
                            }else if (reffrag[L-i-1]==1 && frag[L-i-1]==3 && i <= L-npos-1){ // C to T change, right double strand part, right of the nick
                                l2 += log(std::min(error2_a_third,MAX0));
                            }else if (reffrag[L-i-1]==2 && frag[L-i-1]==2 && i <= L-npos-1){ // G to G, right double strand part, right of the nick
                                l2 += log(std::max(1-error2-exterm,MIN0));
                            }else if (reffrag[L-i-1]==1 && frag[L-i-1]==1 && i <= L-npos-1){ // C to C, right double strand part, right of the nick
                                l2 += log(std::max(1-error2,MIN0));
                            }else if (reffrag[L-i-1]==2 && frag[L-i-1]==0 && i > L-npos-1){ // G to A, right double strand part, left of the nick
                                l2 += log(std::min(error2_a_third,MAX0));
                            }else if (reffrag[L-i-1]==1 && frag[L-i-1]==3 && i > L-npos-1){ // C to T, right double strand part, left of the nick
                                l2 += log(std::min(error2_a_third+exterm,MAX0));
                            }else if (reffrag[L-i-1]==2 && frag[L-i-1]==2 && i > L-npos-1){ // G to G, right double strand part, left of the nick
                                l2 += log(std::max(1-error2,MIN0));
                            }else if (reffrag[L-i-1]==1 && frag[L-i-1]==1 && i > L-npos-1){ // C to C, right double strand part, left of the nick
                                l2 += log(std::max(1-error2-exterm,MIN0));
                            }else if (reffrag[L-i-1]==frag[L-i-1]){ // All other possible no changes
                                l2 += log(std::max(1-error2,MIN0));
                            }else if (reffrag[L-i-1]!=frag[L-i-1]){ // All other possible changes
                                l2 += log(std::min(error2_a_third,MAX0));
                            }
                        }
                        
                        double error1 = PHRED.error[seq_error[i]];
                        double error1_a_third = PHRED.error_a_third[seq_error[i]];
                        exterm_s = delta_s-4*delta_s*error1_a_third;
                        if (reffrag[i] < 4 && frag[i] < 4){
                            if (reffrag[i]==1 && frag[i]==3){ // C to T change, left single strand part
                                l2 += log(std::min(error1_a_third+exterm_s,MAX0));
                            }else if (reffrag[i]==2 && frag[i]==0){ // G to A change, left single strand part
                                l2 += log(std::min(error1_a_third,MAX0));
                            }else if (reffrag[i]==1 && frag[i]==1){ // C to C, left single strand part
                                l2 += log(std::max(1-error1-exterm_s,MIN0));
                            }else if (reffrag[i]==2 && frag[i]==2){ // G to G, left single strand part
                                l2 += log(std::max(1-error1,MIN0));
                            }else if (reffrag[i]==frag[i]){ // All other possible no changes
                                l2 += log(std::max(1-error1,MIN0));
                            }else if (reffrag[i]!=frag[i]){ // All other possible changes
                                l2 += log(std::min(error1_a_third,MAX0));
                            }
                        }
                    }
                    double dpnick = npos < L-r-1 ? nv/(1+(L-l-r-2)*nv) : (1-nv)/(1+(L-l-r-2)*nv);
                    l_pmd += exp(l2)*dp*dpnick;
                    pnick += dpnick;
                }
                // nick occurring outside both l_check region
                double l2 = 0;
                for (int i=0; i<l_check; i++){
                    double error1 = PHRED.error[seq_error[i]];
                    double error1_a_third = PHRED.error_a_third[seq_error[i]];
                    exterm_s = delta_s-4*delta_s*error1_a_third;
                    if (reffrag[i] < 4 && frag[i] < 4){
                        if (reffrag[i]==1 && frag[i]==3){ // C to T change, left single strand part
                            l2 += log(std::min(error1_a_third+exterm_s,MAX0));
                        }else if (reffrag[i]==2 && frag[i]==0){ // G to A change, left single strand part
                            l2 += log(std::min(error1_a_third,MAX0));
                        }else if (reffrag[i]==1 && frag[i]==1){ // C to C, left single strand part
                            l2 += log(std::max(1-error1-exterm_s,MIN0));
                        }else if (reffrag[i]==2 && frag[i]==2){ // G to G, left single strand part
                            l2 += log(std::max(1-error1,MIN0));
                        }else if (reffrag[i]==frag[i]){ // All other possible no changes
                            l2 += log(std::max(1-error1,MIN0));
                        }else if (reffrag[i]!=frag[i]){ // All other possible changes
                            l2 += log(std::min(error1_a_third,MAX0));
                        }
                    }
                    
                    double error2 = PHRED.error[seq_error[L-i-1]];
                    double error2_a_third = PHRED.error_a_third[seq_error[L-i-1]];
                    exterm_s = delta_s-4*delta_s*error2_a_third;
                    exterm = delta-4*delta*error2_a_third;
                    if (reffrag[L-i-1] < 4 && frag[L-i-1] < 4){
                        if (reffrag[L-i-1]==2 && frag[L-i-1]==0 && i <= r-1){ // G to A change, right single strand part
                            l2 += log(std::min(error2_a_third+exterm_s,MAX0));
                        }else if(reffrag[L-i-1]==1 && frag[L-i-1]==3 && i <= r-1){ // C to T change, right single strand part
                            l2 += log(std::min(error2_a_third,MAX0));
                        }else if(reffrag[L-i-1]==2 && frag[L-i-1]==2 && i <= r-1){ // G to G, right single strand part
                            l2 += log(std::max(1-error2-exterm_s,MIN0));
                        }else if(reffrag[L-i-1]==1 && frag[L-i-1]==1 && i <= r-1){ // C to C, right single strand part
                            l2 += log(std::max(1-error2,MIN0));
                        }else if (reffrag[L-i-1]==2 && frag[L-i-1]==0 && i > r-1){ // G to A change, right double strand part
                            l2 += log(std::min(error2_a_third+exterm,MAX0));
                        }else if (reffrag[L-i-1]==1 && frag[L-i-1]==3 && i > r-1){ // C to T change, right double strand part
                            l2 += log(std::min(error2_a_third,MAX0));
                        }else if (reffrag[L-i-1]==2 && frag[L-i-1]==2 && i > r-1){ // G to G, right double strand part
                            l2 += log(std::max(1-error2-exterm,MIN0));
                        }else if (reffrag[L-i-1]==1 && frag[L-i-1]==1 && i > r-1){ // C to C, right double strand part
                            l2 += log(std::max(1-error2,MIN0));
                        }else if (reffrag[L-i-1]==frag[L-i-1]){ // All other possible no changes
                            l2 += log(std::max(1-error2,MIN0));
                        }else if (reffrag[L-i-1]!=frag[L-i-1]){ // All other possible changes
                            l2 += log(std::min(error2_a_third,MAX0));
                        }
                    }
                }
                l_pmd += exp(l2)*dp*(1-pnick);
            }
            p += dp;
        }
    }
    
    //Investigate each possible left and right 5' overhang pair with (l,r) > l_check (15)
    if (1-p > tol){
        double l2 = 0;
        for (int i=0; i<l_check; i++){
            double error1 = PHRED.error[seq_error[i]];
            double error1_a_third = PHRED.error_a_third[seq_error[i]];
            exterm_s = delta_s-4*delta_s*error1_a_third;
            if (reffrag[i] < 4 && frag[i] < 4){
                if (reffrag[i]==1 && frag[i]==3){ // C to T change, left single strand part
                    l2 += log(std::min(error1_a_third+delta_s,MAX0));
                }else if (reffrag[i]==2 && frag[i]==0){ // G to A change, left single strand part
                    l2 += log(std::min(error1_a_third,MAX0));
                }else if (reffrag[i]==1 && frag[i]==1){ // C to C, left single strand part
                    l2 += log(std::max(1-error1-exterm_s,MIN0));
                }else if (reffrag[i]==2 && frag[i]==2){ // G to G, left single strand part
                    l2 += log(std::max(1-error1,MIN0));
                }else if (reffrag[i]==frag[i]){ // All other possible no changes
                    l2 += log(std::max(1-error1,MIN0));
                }else if (reffrag[i]!=frag[i]){  // All other possible changes
                    l2 += log(std::min(error1_a_third,MAX0));
                }
            }
            
            double error2 = PHRED.error[seq_error[L-i-1]];
            double error2_a_third = PHRED.error_a_third[seq_error[L-i-1]];
            exterm_s = delta_s-4*delta_s*error2_a_third;
            if (reffrag[L-i-1] < 4 && frag[L-i-1] < 4){
                if (reffrag[L-i-1]==2 && frag[L-i-1]==0){ // G to A change, right single strand part
                    l2 += log(std::min(error2_a_third+exterm_s,MAX0));
                }else if(reffrag[L-i-1]==1 && frag[L-i-1]==3){ // C to A change, right single strand part
                    l2 += log(std::min(error2_a_third,MAX0));
                }else if(reffrag[L-i-1]==2 && frag[L-i-1]==2){ // G to G, right single strand part
                    l2 += log(std::max(1-error2-exterm_s,MIN0));
                }else if(reffrag[L-i-1]==1 && frag[L-i-1]==1){ // C to C, right single strand part
                    l2 += log(std::max(1-error2,MIN0));
                }else if (reffrag[L-i-1]==frag[L-i-1]){ // All other possible no changes
                    l2 += log(std::max(1-error2,MIN0));
                }else if (reffrag[L-i-1]!=frag[L-i-1]){ // All other possible changes
                    l2 += log(std::min(error2_a_third,MAX0));
                }
            }
        }
        l_pmd += exp(l2)*(1-p);
    }
    return l_pmd;
}


// The function below is for calculating likelihood of the reverse-complementary strand of the "biotin model" strand, the name is just for simplicity.
// additive -> mulplicative
double pmd_lik_nb(char reffrag[], char frag[], int L, double lambda, double delta, double delta_s, double nv, uint8_t seq_error[],double tol,int l_check){
    double l_pmd=0; // Likelihood
    double p = 0; // Accumulated prob of (l,r)
    double exterm_s = 0;
    double exterm = 0;
    //cout<<"nuc_llik lambda "<<reffrag[0]+0<<" "<<frag[0]+0<<"\n";
    //Investigate each possible left and right 5' overhang pair with (l,r) <= l_check (15)
    //--------- - - - -                        - - - ------------// --- single strand part
    for (int l=0; l<=l_check; l++){
        double pl = 0.5*lambda*pow(1-lambda,l)/(1-pow(1-lambda,L-1));
        if (l==0){
            pl += 0.5;
        }
        for (int r=0; r<=l_check; r++){
            double pr = 0.5*lambda*pow(1-lambda,r)/(1-pow(1-lambda,L-1));
            if (r == 0){
                pr += 0.5;
            }
            // Joint probability of (l,r)
            double dp = 4*pl*pr/(3+(1-pow(1-lambda,L-1)-(L-1)*lambda*pow(1-lambda,L-1))/(pow(1-pow(1-lambda,L-1),2)));
            if (dp > tol){
                double pnick = 0; // Probability
                //--------- - - - -                        - - - ------------//
                //            /|\                                            //
                //             |___ Nick                                     //
                for (int npos=l; npos<=l_check-1; npos++){ //Nick is within left l_check region
                    double l2 = 0;
                    for (int i=0; i<l_check; i++){
                        double error1 = PHRED.error[seq_error[L-i-1]]; //rev-comp but error rate should be the same
                        double error1_a_third = PHRED.error_a_third[seq_error[L-i-1]]; //rev-comp
                        exterm_s = delta_s-4*delta_s*error1_a_third;
                        exterm = delta-4*delta*error1_a_third;
                        if (reffrag[L-i-1] < 4 && frag[L-i-1] < 4){
                            if (reffrag[L-i-1]==2 && frag[L-i-1]==0 && i<=l-1){// C to T change, left single strand part, rev-comp
                                l2 += log(std::min(error1_a_third+exterm_s,MAX0));
                            }else if (reffrag[L-i-1]==1 && frag[L-i-1]==3 && i<=l-1){ // G to A change, left single strand part, rev-comp
                                l2 += log(std::min(error1_a_third,MAX0));
                            }else if (reffrag[L-i-1]==2 && frag[L-i-1]==2 && i<=l-1){ // C to C, left single strand part, rev-comp
                                l2 += log(std::max(1-error1-exterm_s,MIN0));
                            }else if (reffrag[L-i-1]==1 && frag[L-i-1]==1 && i<=l-1){ // G to G, left single strand part, rev-comp
                                l2 += log(std::max(1-error1,MIN0));
                            }else if (reffrag[L-i-1]==2 && frag[L-i-1]==0 && i<=npos){ // C to T change, left double strand part before nick, rev-comp
                                l2 += log(std::min(error1_a_third+exterm,MAX0));
                            }else if (reffrag[L-i-1]==1 && frag[L-i-1]==3 && i<=npos){ // G to A change, left double strand part before nick, rev-comp
                                l2 += log(std::min(error1_a_third,MAX0));
                            }else if (reffrag[L-i-1]==2 && frag[L-i-1]==2 && i<=npos){ // C to C, left double strand part before nick, rev-comp
                                l2 += log(std::max(1-error1-exterm,MIN0));
                            }else if (reffrag[L-i-1]==1 && frag[L-i-1]==1 && i<=npos){ // G to G, left double strand part before nick, rev-comp
                                l2 += log(std::max(1-error1,MIN0));
                            }else if (reffrag[L-i-1]==2 && frag[L-i-1]==0 && i>npos){ // C to T change, left double strand part after nick, rev-comp
                                l2 += log(std::min(error1_a_third,MAX0));
                            }else if (reffrag[L-i-1]==1 && frag[L-i-1]==3 && i>npos){ // G to A change, left double strand part after nick, rev-comp
                                l2 += log(std::min(error1_a_third+exterm,MAX0));
                            }else if (reffrag[L-i-1]==2 && frag[L-i-1]==2 && i>npos){ // C to C, left double strand part after nick, rev-comp
                                l2 += log(std::max(1-error1,MIN0));
                            }else if (reffrag[L-i-1]==1 && frag[L-i-1]==1 && i>npos){ // G to G, left double strand part after nick, rev-comp
                                l2 += log(std::max(1-error1-exterm,MIN0));
                            }else if (reffrag[L-i-1]==frag[L-i-1]){ // All other possible no changes, rev-comp
                                l2 += log(std::max(1-error1,MIN0));
                            }else if (reffrag[L-i-1]!=frag[L-i-1]){ // All other possible changes, rev-comp
                                l2 += log(std::min(error1_a_third,MAX0));
                            }
                        }
                        
                        double error2 = PHRED.error[seq_error[i]];
                        double error2_a_third = PHRED.error_a_third[seq_error[i]];
                        exterm_s = delta_s-4*delta_s*error2_a_third;
                        exterm = delta-4*delta*error2_a_third;
                        if (reffrag[i] < 4 && frag[i] < 4){
                            if (reffrag[i]==1 && frag[i]==3 && i <= r-1){ // G to A change, right single strand part, rev-comp
                                l2 += log(std::min(error2_a_third+exterm_s,MAX0));
                            }else if(reffrag[i]==2 && frag[i]==0 && i <= r-1){ // C to T change, right single strand part, rev-comp
                                l2 += log(std::min(error2_a_third,MAX0));
                            }else if(reffrag[i]==1 && frag[i]==1 && i <= r-1){ // G to G, right single strand part, rev-comp
                                l2 += log(std::max(1-error2-exterm_s,MIN0));
                            }else if(reffrag[i]==2 && frag[i]==2 && i <= r-1){ // C to C, right single strand part, rev-comp
                                l2 += log(std::max(1-error2,MIN0));
                            }else if (reffrag[i]==1 && frag[i]==3){ // G to A change, right double strand part, rev-comp
                                l2 += log(std::min(error2_a_third+exterm,MAX0));
                            }else if (reffrag[i]==2 && frag[i]==0){ // C to T change, right double strand part, rev-comp
                                l2 += log(std::min(error2_a_third,MAX0));
                            }else if (reffrag[i]==1 && frag[i]==1){ // G to G, right double strand part, rev-comp
                                l2 += log(std::max(1-error2-exterm,MIN0));
                            }else if (reffrag[i]==2 && frag[i]==2){ // C to C, right double strand part, rev-comp
                                l2 += log(std::max(1-error2,MIN0));
                            }else if (reffrag[i]==frag[i]){ // All other possible no changes, rev-comp
                                l2 += log(std::max(1-error2,MIN0));
                            }else if (reffrag[i]!=frag[i]){ // All other changes, rev-comp
                                l2 += log(std::min(error2_a_third,MAX0));
                            }
                        }
                    }
                    double dpnick = nv/(1+(L-l-r-2)*nv);
                    l_pmd += exp(l2)*dp*dpnick;
                    pnick += dpnick;
                }
                
                //--------- - - - -                        - - - ------------//
                //                                          /|\              //
                //                                           |___ Nick       //
                for (int npos = L-l_check-1; npos <= L-r-1; npos++){ //Nick is within right l_check region
                    double l2 = 0;
                    for (int i=0; i<l_check; i++){
                        double error2 = PHRED.error[seq_error[i]];
                        double error2_a_third = PHRED.error_a_third[seq_error[i]];
                        exterm_s = delta_s-4*delta_s*error2_a_third;
                        exterm = delta-4*delta*error2_a_third;
                        if (reffrag[i] < 4 && frag[i] < 4){
                            if (reffrag[i]==1 && frag[i]==3 && i <= r-1){ // G to A change, right single strand part, rev-comp
                                l2 += log(std::min(error2_a_third+exterm_s,MAX0));
                            }else if(reffrag[i]==2 && frag[i]==0 && i <= r-1){ // C to T change, right single strand part, rev-comp
                                l2 += log(std::min(error2_a_third,MAX0));
                            }else if(reffrag[i]==1 && frag[i]==1 && i <= r-1){ // G to G, right single strand part, rev-comp
                                l2 += log(std::max(1-error2-exterm_s,MIN0));
                            }else if(reffrag[i]==2 && frag[i]==2 && i <= r-1){ // C to C, right single strand part, rev-comp
                                l2 += log(std::max(1-error2,MIN0));
                            }else if (reffrag[i]==1 && frag[i]==3 && i <= L-npos-1){ // G to A change, right double strand part, right of the nick, rev-comp
                                l2 += log(std::min(error2_a_third+exterm,MAX0));
                            }else if (reffrag[i]==2 && frag[i]==0 && i <= L-npos-1){ // C to T change, right double strand part, right of the nick, rev-comp
                                l2 += log(std::min(error2_a_third,MAX0));
                            }else if (reffrag[i]==1 && frag[i]==1 && i <= L-npos-1){ // G to G, right double strand part, right of the nick, rev-comp
                                l2 += log(std::max(1-error2-exterm,MIN0));
                            }else if (reffrag[i]==2 && frag[i]==2 && i <= L-npos-1){ // C to C, right double strand part, right of the nick, rev-comp
                                l2 += log(std::max(1-error2,MIN0));
                            }else if (reffrag[i]==1 && frag[i]==3 && i > L-npos-1){ // G to A, right double strand part, left of the nick, rev-comp
                                l2 += log(std::min(error2_a_third,MAX0));
                            }else if (reffrag[i]==2 && frag[i]==0 && i > L-npos-1){ // C to T, right double strand part, left of the nick, rev-comp
                                l2 += log(std::min(error2_a_third+exterm,MAX0));
                            }else if (reffrag[i]==1 && frag[i]==1 && i > L-npos-1){ // G to G, right double strand part, left of the nick, rev-comp
                                l2 += log(std::max(1-error2,MIN0));
                            }else if (reffrag[i]==2 && frag[i]==2 && i > L-npos-1){ // C to C, right double strand part, left of the nick, rev-comp
                                l2 += log(std::max(1-error2-exterm,MIN0));
                            }else if (reffrag[i]==frag[i]){ // All other possible no changes, rev-comp
                                l2 += log(std::max(1-error2,MIN0));
                            }else if (reffrag[i]!=frag[i]){ // All other possible changes, rev-comp
                                l2 += log(std::min(error2_a_third,MAX0));
                            }
                        }
                        
                        double error1 = PHRED.error[seq_error[L-i-1]];
                        double error1_a_third = PHRED.error_a_third[seq_error[L-i-1]];
                        exterm_s = delta_s-4*delta_s*error1_a_third;
                        exterm = delta-4*delta*error1_a_third;
                        if (reffrag[L-i-1] < 4 && frag[L-i-1] < 4){
                            if (reffrag[L-i-1]==2 && frag[L-i-1]==0 && i<=l-1){ // C to T change, left single strand part, rev-comp
                                l2 += log(std::min(error1_a_third+exterm_s,MAX0));
                            }else if (reffrag[L-i-1]==1 && frag[L-i-1]==3 && i<=l-1){ // G to A change, left single strand part, rev-comp
                                l2 += log(std::min(error1_a_third,MAX0));
                            }else if (reffrag[L-i-1]==2 && frag[L-i-1]==2 && i<=l-1){ // C to C, left single strand part, rev-comp
                                l2 += log(std::max(1-error1-exterm_s,MIN0));
                            }else if (reffrag[L-i-1]==1 && frag[L-i-1]==1 && i<=l-1){ // G to G, left single strand part, rev-comp
                                l2 += log(std::max(1-error1,MIN0));
                            }else if (reffrag[L-i-1]==2 && frag[L-i-1]==0){ // C to T change, left double strand part, rev-comp
                                l2 += log(std::min(error1_a_third+exterm,MAX0));
                            }else if (reffrag[L-i-1]==1 && frag[L-i-1]==3){ // G to A change, left double strand part, rev-comp
                                l2 += log(std::min(error1_a_third,MAX0));
                            }else if (reffrag[L-i-1]==2 && frag[L-i-1]==2){ // C to C, left double strand part, rev-comp
                                l2 += log(std::max(1-error1-exterm,MIN0));
                            }else if (reffrag[L-i-1]==1 && frag[L-i-1]==1){ // G to G, left double strand part, rev-comp
                                l2 += log(std::max(1-error1,MIN0));
                            }else if (reffrag[L-i-1]==frag[L-i-1]){ // All other possible no changes, rev-comp
                                l2 += log(std::max(1-error1,MIN0));
                            }else if (reffrag[L-i-1]!=frag[L-i-1]){ // All other possible changes, rev-comp
                                l2 += log(std::min(error1_a_third,MIN0));
                            }
                        }
                    }
                    double dpnick = npos < L-r-1 ? nv/(1+(L-l-r-2)*nv) : (1-nv)/(1+(L-l-r-2)*nv);
                    l_pmd += exp(l2)*dp*dpnick;
                    pnick += dpnick;
                }
                //nick occurring outside both l_check region
                //--------- - - - -                        - - - ------------//
                //                         /|\                               //
                //                          |___ Nick                        //
                double l2 = 0;
                for (int i=0; i<l_check; i++){
                    double error1 = PHRED.error[seq_error[L-i-1]];
                    double error1_a_third = PHRED.error_a_third[seq_error[L-i-1]];
                    exterm_s = delta_s-4*delta_s*error1_a_third;
                    exterm = delta-4*delta*error1_a_third;
                    if (reffrag[L-i-1] < 4 && frag[L-i-1] < 4){
                        if (reffrag[L-i-1]==2 && frag[L-i-1]==0 && i<=l-1){ // C to T change, left single strand part, rev-comp
                            l2 += log(std::min(error1_a_third+exterm_s,MAX0));
                        }else if (reffrag[L-i-1]==1 && frag[L-i-1]==3 && i<=l-1){ // G to A change, left single strand part, rev-comp
                            l2 += log(std::min(error1_a_third,MAX0));
                        }else if (reffrag[L-i-1]==2 && frag[L-i-1]==2 && i<=l-1){ // C to C, left single strand part, rev-comp
                            l2 += log(std::max(1-error1-exterm_s,MIN0));
                        }else if (reffrag[L-i-1]==1 && frag[L-i-1]==1 && i<=l-1){ // G to G, left single strand part, rev-comp
                            l2 += log(std::max(1-error1,MIN0));
                        }else if (reffrag[L-i-1]==2 && frag[L-i-1]==0 && i>l-1){ // C to T change, left double strand part, rev-comp
                            l2 += log(std::min(error1_a_third+exterm,MAX0));
                        }else if (reffrag[L-i-1]==1 && frag[L-i-1]==3 && i>l-1){ // G to A change, left double strand part, rev-comp
                            l2 += log(std::min(error1_a_third,MAX0));
                        }else if (reffrag[L-i-1]==2 && frag[L-i-1]==2 && i>l-1){ // C to C, left double strand part, rev-comp
                            l2 += log(std::max(1-error1-exterm,MIN0));
                        }else if (reffrag[L-i-1]==1 && frag[L-i-1]==1 && i>l-1){ // G to G, left double strand part,rev-comp
                            l2 += log(std::max(1-error1,MIN0));
                        }else if (reffrag[L-i-1]==frag[L-i-1]){ // All other possible no changes, rev-comp
                            l2 += log(std::max(1-error1,MIN0));
                        }else if (reffrag[L-i-1]!=frag[L-i-1]){ // All other possible changes, rev-comp
                            l2 += log(std::min(error1_a_third,MAX0));
                        }
                    }
                    
                    double error2 = PHRED.error[seq_error[i]];
                    double error2_a_third = PHRED.error_a_third[seq_error[i]];
                    exterm_s = delta_s-4*delta_s*error2_a_third;
                    exterm = delta-4*delta*error2_a_third;
                    if (reffrag[i] < 4 && frag[i] < 4){
                        if (reffrag[i]==1 && frag[i]==3 && i <= r-1){ // G to A change, right single strand part, rev-comp
                            l2 += log(std::min(error2_a_third+exterm_s,MAX0));
                        }else if(reffrag[i]==2 && frag[i]==0 && i <= r-1){ // C to T change, right single strand part, rev-comp
                            l2 += log(std::min(error2_a_third,MAX0));
                        }else if(reffrag[i]==1 && frag[i]==1 && i <= r-1){ // G to G, right single strand part, rev-comp
                            l2 += log(std::max(1-error2-exterm_s,MIN0));
                        }else if(reffrag[i]==2 && frag[i]==2 && i <= r-1){ // C to C, right single strand part, rev-comp
                            l2 += log(std::max(1-error2,MIN0));
                        }else if (reffrag[i]==1 && frag[i]==3 && i > r-1){ // G to A change, right double strand part, rev-comp
                            l2 += log(std::min(error2_a_third+exterm,MAX0));
                        }else if (reffrag[i]==2 && frag[i]==0 && i > r-1){ // C to T change, right double strand part, rev-comp
                            l2 += log(std::min(error2_a_third,MAX0));
                        }else if (reffrag[i]==1 && frag[i]==1 && i > r-1){ // G to G, right double strand part, rev-comp
                            l2 += log(std::max(1-error2-exterm,MIN0));
                        }else if (reffrag[i]==2 && frag[i]==2 && i > r-1){ // C to C, right double strand part, rev-comp
                            l2 += log(std::max(1-error2,MIN0));
                        }else if (reffrag[i]==frag[i]){ // All other possible no changes, rev-comp, rev-comp
                            l2 += log(std::max(1-error2,MIN0));
                        }else if (reffrag[i]!=frag[i]){ // All other possible changes, rev-comp
                            l2 += log(std::min(error2_a_third,MAX0));
                        }
                    }
                }
                //cout<<"l_check "<<l_check<<", l "<<l<<", r "<<r<<", "<< pnick<<"\n";
                l_pmd += exp(l2)*dp*(1-pnick);
            }
            p += dp;
        }
        
        for (int r=l_check+1; r<=L-2-l; r++){ // To guarantee l+r < = L-2
            double pr = 0.5*lambda*pow(1-lambda,r)/(1-pow(1-lambda,L-1));
            if (r == 0){
                pr += 0.5;
            }
            double dp = 4*pl*pr/(3+(1-pow(1-lambda,L-1)-(L-1)*lambda*pow(1-lambda,L-1))/(pow(1-pow(1-lambda,L-1),2)));
            if (dp >= tol){
                double pnick = 0;
                //--------- - - - -                        ------------------//
                //            /|\                                            //
                //             |___ Nick                                     //
                for (int npos=l; npos<=(l_check-1 < L-r-1 ? l_check-1 : L-r-1); npos++){ //Nick is within left l_check region ???
                    double l2 = 0;
                    for (int i=0; i<l_check; i++){
                        double error1 = PHRED.error[seq_error[L-i-1]];
                        double error1_a_third = PHRED.error_a_third[seq_error[L-i-1]];
                        exterm_s = delta_s-4*delta_s*error1_a_third;
                        exterm = delta-4*delta*error1_a_third;
                        if (reffrag[L-i-1] < 4 && frag[L-i-1] < 4){
                            if (reffrag[L-i-1]==2 && frag[L-i-1]==0 && i<=l-1){ // C to T change, left single strand part, rev-comp
                                l2 += log(std::min(error1_a_third+exterm_s,MAX0));
                            }else if (reffrag[L-i-1]==1 && frag[L-i-1]==3 && i<=l-1){ // G to A change, left single strand part, rev-comp
                                l2 += log(std::min(error1_a_third,MAX0));
                            }else if (reffrag[L-i-1]==2 && frag[L-i-1]==2 && i<=l-1){ // C to C, left single strand part, rev-comp
                                l2 += log(std::max(1-error1-exterm_s,MIN0));
                            }else if (reffrag[L-i-1]==1 && frag[L-i-1]==1 && i<=l-1){ // G to G, left single strand part, rev-comp
                                l2 += log(std::max(1-error1,MIN0));
                            }else if (reffrag[L-i-1]==2 && frag[L-i-1]==0 && i<=npos){ // C to T change, left double strand part before nick, rev-comp
                                l2 += log(std::min(error1_a_third+exterm,MAX0));
                            }else if (reffrag[L-i-1]==1 && frag[L-i-1]==3 && i<=npos){ // G to A change, left double strand part before nick, rev-comp
                                l2 += log(std::min(error1_a_third,MAX0));
                            }else if (reffrag[L-i-1]==2 && frag[L-i-1]==2 && i<=npos){ // C to C, left double strand part before nick, rev-comp
                                l2 += log(std::max(1-error1-exterm,MIN0));
                            }else if (reffrag[L-i-1]==1 && frag[L-i-1]==1 && i<=npos){ // G to G, left double strand part before nick, rev-comp
                                l2 += log(std::max(1-error1,MIN0));
                            }else if (reffrag[L-i-1]==2 && frag[L-i-1]==0 && i>npos){ // C to T change, left double strand part after nick, rev-comp
                                l2 += log(std::min(error1_a_third,MAX0));
                            }else if (reffrag[L-i-1]==1 && frag[L-i-1]==3 && i>npos){ // G to A change, left double strand part after nick, rev-comp
                                l2 += log(std::min(error1_a_third+exterm,MAX0));
                            }else if (reffrag[L-i-1]==2 && frag[L-i-1]==2 && i>npos){ // C to C, left double strand part after nick, rev-comp
                                l2 += log(std::max(1-error1,MIN0));
                            }else if (reffrag[L-i-1]==1 && frag[L-i-1]==1 && i>npos){ // G to G, left double strand part after nick, rev-comp
                                l2 += log(std::max(1-error1-exterm,MIN0));
                            }else if (reffrag[L-i-1]==frag[L-i-1]){ // All other possible no changes, rev-comp
                                l2 += log(std::max(1-error1,MIN0));
                            }else if (reffrag[L-i-1]!=frag[L-i-1]){ // All other possible changes, rev-comp
                                l2 += log(std::min(error1_a_third,MAX0));
                            }
                        }
                        
                        double error2 = PHRED.error[seq_error[i]];
                        double error2_a_third = PHRED.error_a_third[seq_error[i]];
                        exterm_s = delta_s-4*delta_s*error2_a_third;
                        if (reffrag[i] < 4 && frag[i] < 4){
                            if (reffrag[i]==1 && frag[i]==3){ // G to A change, right single strand part, rev-comp
                                l2 += log(std::min(error2_a_third+exterm_s,MAX0));
                            }else if(reffrag[i]==2 && frag[i]==0){ // C to T change, right single strand part, rev-comp
                                l2 += log(std::min(error2_a_third,MAX0));
                            }else if(reffrag[i]==1 && frag[i]==1){ // G to G, right single strand part, rev-comp
                                l2 += log(std::max(1-error2-exterm_s,MIN0));
                            }else if(reffrag[i]==2 && frag[i]==2){ // C to C, right single strand part, rev-comp
                                l2 += log(std::max(1-error2,MIN0));
                            }else if (reffrag[i]==frag[i]){ // All other possible no changes, rev-comp
                                l2 += log(std::max(1-error2,MIN0));
                            }else if (reffrag[i]!=frag[i]){ // All other changes, rev-comp
                                l2 += log(std::min(error2_a_third,MAX0));
                            }
                        }
                    }
                    double dpnick = npos < L-r-1 ? nv/(1+(L-l-r-2)*nv) : (1-nv)/(1+(L-l-r-2)*nv);
                    l_pmd += exp(l2)*dp*dpnick;
                    pnick += dpnick;
                }
                //nick occurring outside both l_check region
                //--------- - - - -                        ------------------//
                //                           /|\                             //
                //                            |___ Nick                      //
                double l2 = 0;
                for (int i=0; i<l_check; i++){
                    double error1 = PHRED.error[seq_error[L-i-1]];
                    double error1_a_third = PHRED.error_a_third[seq_error[L-i-1]];
                    exterm_s = delta_s-4*delta_s*error1_a_third;
                    exterm = delta-4*delta*error1_a_third;
                    if (reffrag[L-i-1] < 4 && frag[L-i-1] < 4){
                        if (reffrag[L-i-1]==2 && frag[L-i-1]==0 && i<=l-1){ // C to T change, left single strand part, rev-comp
                            l2 += log(std::min(error1_a_third+exterm_s,MAX0));
                        }else if (reffrag[L-i-1]==1 && frag[L-i-1]==3 && i<=l-1){ // G to A change, left single strand part, rev-comp
                            l2 += log(std::min(error1_a_third,MAX0));
                        }else if (reffrag[L-i-1]==2 && frag[L-i-1]==2 && i<=l-1){ // C to C, left single strand part, rev-comp
                            l2 += log(std::max(1-error1-exterm_s,MIN0));
                        }else if (reffrag[L-i-1]==1 && frag[L-i-1]==1 && i<=l-1){ // G to G, left single strand part, rev-comp
                            l2 += log(std::max(1-error1,MIN0));
                        }else if (reffrag[L-i-1]==2 && frag[L-i-1]==0 && i>l-1){ // C to T change, left double strand part, rev-comp
                            l2 += log(std::min(error1_a_third+exterm,MAX0));
                        }else if (reffrag[L-i-1]==1 && frag[L-i-1]==3 && i>l-1){ // G to A change, left double strand part, rev-comp
                            l2 += log(std::min(error1_a_third,MAX0));
                        }else if (reffrag[L-i-1]==2 && frag[L-i-1]==2 && i>l-1){ // C to C, left double strand part, rev-comp
                            l2 += log(std::max(1-error1-exterm,MIN0));
                        }else if (reffrag[L-i-1]==1 && frag[L-i-1]==1 && i>l-1){ // G to G, left double strand part, rev-comp
                            l2 += log(std::max(1-error1,MIN0));
                        }else if (reffrag[L-i-1]==frag[L-i-1]){ // All other possible no changes, rev-comp
                            l2 += log(std::max(1-error1,MIN0));
                        }else if (reffrag[L-i-1]!=frag[L-i-1]){ // All other possible changes, rev-comp
                            l2 += log(std::min(error1_a_third,MAX0));
                        }
                    }
                    
                    double error2 = PHRED.error[seq_error[i]];
                    double error2_a_third = PHRED.error_a_third[seq_error[i]];
                    exterm_s = delta_s-4*delta_s*error2_a_third;
                    if (reffrag[i] < 4 && frag[i] < 4){
                        if (reffrag[i]==1 && frag[i]==3){ // G to A change, right single strand part, rev-comp
                            l2 += log(std::min(error2_a_third+exterm_s,MAX0));
                        }else if(reffrag[i]==2 && frag[i]==0){ // C to T change, right single strand part, rev-comp
                            l2 += log(std::min(error2_a_third,MAX0));
                        }else if(reffrag[i]==1 && frag[i]==1){ // G to G, right single strand part, rev-comp
                            l2 += log(std::max(1-error2-exterm_s,MIN0));
                        }else if(reffrag[i]==2 && frag[i]==2){ // C to C, right single strand part, rev-comp
                            l2 += log(std::max(1-error2,MIN0));
                        }else if (reffrag[i]==frag[i]){ // All other possible no changes, rev-comp
                            l2 += log(std::max(1-error2,MIN0));
                        }else if (reffrag[i]!=frag[i]){ // All other possible changes, rev-comp
                            l2 += log(std::min(error2_a_third,MAX0));
                        }
                    }
                }
                l_pmd += exp(l2)*dp*(1-pnick);
            }
            p += dp;
        }
    }
    //-----------------                        - - - - ----------//
    //                                            /|\            //
    //                                             |___ Nick     //
    for (int r=0; r<=l_check; r++){
        double pr = 0.5*lambda*pow(1-lambda,r)/(1-pow(1-lambda,L-1));
        if (r == 0){
            pr += 0.5;
        }
        for (int l=l_check+1;l<=L-2-r; l++){
            double pl = 0.5*lambda*pow(1-lambda,l)/(1-pow(1-lambda,L-1));
            if (l==0){
                pl += 0.5;
            }
            // Joint probability of (l,r)
            double dp = 4*pl*pr/(3+(1-pow(1-lambda,L-1)-(L-1)*lambda*pow(1-lambda,L-1))/(pow(1-pow(1-lambda,L-1),2)));
            if (dp > tol){
                double pnick = 0;
                for (int npos = (L-l_check-1 > l ? L-l_check-1 : l); npos <= L-r-1; npos++){ //Nick is within right l_check region // nuc_llik added Please be noted that npos has the potential to go to left overhang region
                    double l2 = 0;
                    for (int i=0; i<l_check; i++){
                        double error2 = PHRED.error[seq_error[i]];
                        double error2_a_third = PHRED.error_a_third[seq_error[i]];
                        exterm_s = delta_s-4*delta_s*error2_a_third;
                        exterm = delta-4*delta*error2_a_third;
                        if (reffrag[i] < 4 && frag[i] < 4){
                            if (reffrag[i]==1 && frag[i]==3 && i <= r-1){ // G to A change, right single strand part, rev-comp
                                l2 += log(std::min(error2_a_third+exterm_s,MAX0));
                            }else if(reffrag[i]==2 && frag[i]==0 && i <= r-1){ // C to T change, right single strand part, rev-comp
                                l2 += log(std::min(error2_a_third,MAX0));
                            }else if(reffrag[i]==1 && frag[i]==1 && i <= r-1){ // G to G, right single strand part, rev-comp
                                l2 += log(std::max(1-error2-exterm_s,MIN0));
                            }else if(reffrag[i]==2 && frag[i]==2 && i <= r-1){ // C to C, right single strand part, rev-comp
                                l2 += log(std::max(1-error2,MIN0));
                            }else if (reffrag[i]==1 && frag[i]==3 && i <= L-npos-1){ // G to A change, right double strand part, right of the nick, rev-comp
                                l2 += log(std::min(error2_a_third+exterm,MAX0));
                            }else if (reffrag[i]==2 && frag[i]==0 && i <= L-npos-1){ // C to T change, right double strand part, right of the nick, rev-comp
                                l2 += log(std::min(error2_a_third,MAX0));
                            }else if (reffrag[i]==1 && frag[i]==1 && i <= L-npos-1){ // G to G, right double strand part, right of the nick, rev-comp
                                l2 += log(std::max(1-error2-exterm,MIN0));
                            }else if (reffrag[i]==2 && frag[i]==2 && i <= L-npos-1){ // C to C, right double strand part, right of the nick, rev-comp
                                l2 += log(std::max(1-error2,MIN0));
                            }else if (reffrag[i]==1 && frag[i]==3 && i > L-npos-1){ // G to A, right double strand part, left of the nick, rev-comp
                                l2 += log(std::min(error2_a_third,MAX0));
                            }else if (reffrag[i]==2 && frag[i]==0 && i > L-npos-1){ // C to T, right double strand part, left of the nick, rev-comp
                                l2 += log(std::min(error2_a_third+exterm,MAX0));
                            }else if (reffrag[i]==1 && frag[i]==1 && i > L-npos-1){ // G to G, right double strand part, left of the nick, rev-comp
                                l2 += log(std::max(1-error2,MIN0));
                            }else if (reffrag[i]==2 && frag[i]==2 && i > L-npos-1){ // C to C, right double strand part, left of the nick, rev-comp
                                l2 += log(std::max(1-error2-exterm,MIN0));
                            }else if (reffrag[i]==frag[i]){ // All other possible no changes, rev-comp
                                l2 += log(std::max(1-error2,MIN0));
                            }else if (reffrag[i]!=frag[i]){ // All other possible changes, rev-comp
                                l2 += log(std::min(error2_a_third,MAX0));
                            }
                        }
                        
                        double error1 = PHRED.error[seq_error[L-i-1]];
                        double error1_a_third = PHRED.error_a_third[seq_error[L-i-1]];
                        exterm_s = delta_s-4*delta_s*error1_a_third;
                        if (reffrag[L-i-1] < 4 && frag[L-i-1] < 4){
                            if (reffrag[L-i-1]==2 && frag[L-i-1]==0){ // C to T change, left single strand part, rev-comp
                                l2 += log(std::min(error1_a_third+exterm_s,MAX0));
                            }else if (reffrag[L-i-1]==1 && frag[L-i-1]==3){ // G to A change, left single strand part, rev-comp
                                l2 += log(std::min(error1_a_third,MAX0));
                            }else if (reffrag[L-i-1]==2 && frag[L-i-1]==2){ // C to C, left single strand part, rev-comp
                                l2 += log(std::max(1-error1-exterm_s,MIN0));
                            }else if (reffrag[L-i-1]==1 && frag[L-i-1]==1){ // G to G, left single strand part, rev-comp
                                l2 += log(std::max(1-error1,MIN0));
                            }else if (reffrag[L-i-1]==frag[L-i-1]){ // All other possible no changes, rev-comp
                                l2 += log(std::max(1-error1,MIN0));
                            }else if (reffrag[L-i-1]!=frag[L-i-1]){ // All other possible changes, rev-comp
                                l2 += log(std::min(error1_a_third,MAX0));
                            }
                        }
                    }
                    double dpnick = npos < L-r-1 ? nv/(1+(L-l-r-2)*nv) : (1-nv)/(1+(L-l-r-2)*nv);
                    l_pmd += exp(l2)*dp*dpnick;
                    //cout << "Length " << L <<", l "<<l<<", r "<<r<<", nick position " << npos << ", prob " << dpnick << "\n";
                    pnick += dpnick;
                }
                //cout<<
                //-----------------                        - - - - ----------//
                //                             /|\                           //
                //                              |___ Nick                    //
                // nick occurring outside both l_check region
                double l2 = 0;
                for (int i=0; i<l_check; i++){
                    double error1 = PHRED.error[seq_error[L-i-1]];
                    double error1_a_third = PHRED.error_a_third[seq_error[L-i-1]];
                    exterm_s = delta_s-4*delta_s*error1_a_third;
                    if (reffrag[L-i-1] < 4 && frag[L-i-1] < 4){
                        if (reffrag[L-i-1]==2 && frag[L-i-1]==0){ // C to T change, left single strand part, rev-comp
                            l2 += log(std::min(error1_a_third+exterm_s,MAX0));
                        }else if (reffrag[L-i-1]==1 && frag[L-i-1]==3){ // G to A change, left single strand part, rev-comp
                            l2 += log(std::min(error1_a_third,MAX0));
                        }else if (reffrag[L-i-1]==2 && frag[L-i-1]==2){ // C to C, left single strand part, rev-comp
                            l2 += log(std::max(1-error1-exterm_s,MIN0));
                        }else if (reffrag[L-i-1]==1 && frag[L-i-1]==1){ // G to G, left single strand part, rev-comp
                            l2 += log(std::max(1-error1,MIN0));
                        }else if (reffrag[L-i-1]==frag[L-i-1]){ // All other possible no changes, rev-comp
                            l2 += log(std::max(1-error1,MIN0));
                        }else if (reffrag[L-i-1]!=frag[L-i-1]){ // All other possible changes, rev-comp
                            l2 += log(std::min(error1_a_third,MAX0));
                        }
                    }
                    
                    double error2 = PHRED.error[seq_error[i]];
                    double error2_a_third = PHRED.error_a_third[seq_error[i]];
                    exterm_s = delta_s-4*delta_s*error2_a_third;
                    exterm = delta_s-4*delta_s*error2_a_third;
                    if (reffrag[i] < 4 && frag[i] < 4){
                        if (reffrag[i]==1 && frag[i]==3 && i <= r-1){ // G to A change, right single strand part, rev-comp
                            l2 += log(std::min(error2_a_third+exterm_s,MAX0));
                        }else if(reffrag[i]==2 && frag[i]==0 && i <= r-1){ // C to T change, right single strand part, rev-comp
                            l2 += log(std::min(error2_a_third,MAX0));
                        }else if(reffrag[i]==1 && frag[i]==1 && i <= r-1){ // G to G, right single strand part, rev-comp
                            l2 += log(std::max(1-error2-exterm_s,MIN0));
                        }else if(reffrag[i]==2 && frag[i]==2 && i <= r-1){ // C to C, right single strand part, rev-comp
                            l2 += log(std::max(1-error2,MIN0));
                        }else if (reffrag[i]==1 && frag[i]==3 && i > r-1){ // G to A change, right double strand part, rev-comp
                            l2 += log(std::min(error2_a_third+exterm,MAX0));
                        }else if (reffrag[i]==2 && frag[i]==0 && i > r-1){ // C to T change, right double strand part, rev-comp
                            l2 += log(std::min(error2_a_third,MAX0));
                        }else if (reffrag[i]==1 && frag[i]==1 && i > r-1){ // G to G, right double strand part, rev-comp
                            l2 += log(std::max(1-error2-exterm,MIN0));
                        }else if (reffrag[i]==2 && frag[i]==2 && i > r-1){ // C to C, right double strand part, rev-comp
                            l2 += log(std::max(1-error2,MIN0));
                        }else if (reffrag[i]==frag[i]){ // All other possible no changes, rev-comp
                            l2 += log(std::max(1-error2,MIN0));
                        }else if (reffrag[i]!=frag[i]){ // All other possible changes, rev-comp
                            l2 += log(std::min(error2_a_third,MAX0));
                        }
                    }
                }
                //cout<<"l_check "<<l_check<<", l "<<l<<", r "<<r<<", "<< pnick<<"\n";
                //cout<<l2<<" l2\n";
		l_pmd += exp(l2)*dp*(1-pnick);
            }
            p += dp;
        }
    }
    //cout << "nuc_llik_nuc_llik_" << l_pmd << "\n";
    //-----------------                        ------------------//
    //                             /|\                           //
    //                              |___ Nick                    //
    //Investigate each possible left and right 5' overhang pair with (l,r) > l_check (15)
    if (1-p > tol){
        double l2 = 0;
        for (int i=0; i<l_check; i++){
            double error1 = PHRED.error[seq_error[L-i-1]];
            double error1_a_third = PHRED.error_a_third[seq_error[L-i-1]];
            exterm_s = delta_s-4*delta_s*error1_a_third;
            if (reffrag[L-i-1] < 4 && frag[L-i-1] < 4){
                if (reffrag[L-i-1]==2 && frag[L-i-1]==0){ // C to T change, left single strand part, rev-comp
                    l2 += log(std::min(error1_a_third+exterm_s,MAX0));
                }else if (reffrag[L-i-1]==1 && frag[L-i-1]==3){ // G to A change, left single strand part, rev-comp
                    l2 += log(std::min(error1_a_third,MAX0));
                }else if (reffrag[L-i-1]==2 && frag[L-i-1]==2){ // C to C, left single strand part, rev-comp
                    l2 += log(std::max(1-error1-exterm_s,MIN0));
                }else if (reffrag[L-i-1]==1 && frag[L-i-1]==1){ // G to G, left single strand part, rev-comp
                    l2 += log(std::max(1-error1,MIN0));
                }else if (reffrag[L-i-1]==frag[L-i-1]){ // All other possible no changes, rev-comp
                    l2 += log(std::max(1-error1,MIN0));
                }else if (reffrag[L-i-1]!=frag[L-i-1]){ // All other possible changes, rev-comp
                    l2 += log(std::min(error1_a_third,MAX0));
                }
            }
            
            double error2 = PHRED.error[seq_error[i]];
            double error2_a_third = PHRED.error_a_third[seq_error[i]];
            exterm_s = delta_s-4*delta_s*error2_a_third;
            if (reffrag[i] < 4 && frag[i] < 4){
                if (reffrag[i]==1 && frag[i]==3){ // G to A change, right single strand part, rev-comp
                    l2 += log(std::min(error2_a_third+exterm_s,MAX0));
                }else if(reffrag[i]==2 && frag[i]==0){ // C to T change, right single strand part, rev-comp
                    l2 += log(std::min(error2_a_third,MAX0));
                }else if(reffrag[i]==1 && frag[i]==1){ // G to G, right single strand part, rev-comp
                    l2 += log(std::max(1-error2-exterm_s,MIN0));
                }else if(reffrag[i]==2 && frag[i]==2){ // C to C change, right single strand part, rev-comp
                    l2 += log(std::max(1-error2,MIN0));
                }else if (reffrag[i]==frag[i]){ // All other possible no changes, rev-comp
                    l2 += log(std::max(1-error2,MIN0));
                }else if (reffrag[i]!=frag[i]){ // All other possible changes, rev-comp
                    l2 += log(std::min(error2_a_third,MAX0));
                }
            }
        }
        l_pmd += exp(l2)*(1-p);
    }
    //cout<<l_pmd<<"nuc_lliktest\n";
    return l_pmd;
}
