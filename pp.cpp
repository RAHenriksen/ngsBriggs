#include <cstring>
#include <cstdlib>
#include <cstdio>
#include <cassert>
#include <zlib.h>
#include <cmath>

#include <htslib/thread_pool.h>
#include <htslib/hts.h>
#include <htslib/sam.h>
#include <htslib/kstring.h>
#include <htslib/faidx.h>
#include "likelihood.h"
#include "pp.h"
#include "version.h"
#include "misc.h"
#include "profile.h"

typedef unsigned char uchar;


double no_pmd_given_anc_b(char reffrag[], char frag[], int L, double lambda, double delta, double delta_s, double nv,double tol,int l_check){
    double np_pmd_anc=0; // probability of no pmd given ancient
    double p = 0;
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
                        if (reffrag[i]<4){
                            if (reffrag[i]==1 && i<=l-1){// C to C, left single strand part
                                l2 += log(1-delta_s);
                            }else if (reffrag[i]==2 && i<=l-1){ // G to G, left single strand part
                                l2 += 0;
                            }else if (reffrag[i]==1 && i<=npos){ // C to C, left double strand part before nick
                                l2 += log(1-delta);
                            }else if (reffrag[i]==2 && i<=npos){ // G to G, left double strand part before nick
                                l2 += 0;
                            }else if (reffrag[i]==1 && i>npos){ // C to C, left double strand part after nick
                                l2 += 0;
                            }else if (reffrag[i]==2 && i>npos){ // G to G, left double strand part after nick
                                l2 += log(1-delta);
                            }else if (reffrag[i]==frag[i]){ // All other possible no changes
                                l2 += 0;
                            }else if (reffrag[i]!=frag[i]){ // All other possible changes
                                l2 += 0;
                            }
                        }
                        if (reffrag[L-i-1]<4){
                            if (reffrag[L-i-1]==2 && i <= r-1){ // G to G, right single strand part
                                l2 += log(1-delta_s);
                            }else if(reffrag[L-i-1]==1 && i <= r-1){ // C to C, right single strand part
                                l2 += 0;
                            }else if (reffrag[L-i-1]==2){ // G to G, right double strand part
                                l2 += log(1-delta);
                            }else if (reffrag[L-i-1]==1){ // C to C, right double strand part
                                l2 += 0;
                            }else if (reffrag[L-i-1]==frag[L-i-1]){ // All other possible no changes
                                l2 += 0;
                            }else if (reffrag[L-i-1]!=frag[L-i-1]){ // All other changes
                                l2 += 0;
                            }
                        }
                    }
                    double dpnick = nv/(1+(L-l-r-2)*nv);
                    np_pmd_anc += exp(l2)*dp*dpnick;
                    pnick += dpnick;
                }
                
                for (int npos = L-l_check; npos <= L-r-1; npos++){ //Nick is within right l_check region
                    double l2 = 0;
                    for (int i=0; i<l_check; i++){
                        //double error2 = phred_error[seq_error[L-i-1]];
                        //double error2AThird = phred_error_a_third[seq_error[L-i-1]];
                        if (reffrag[L-i-1]<4){
                            if (reffrag[L-i-1]==2 && i <= r-1){ // G to G, right single strand part
                                l2 += log(1-delta_s);
                            }else if(reffrag[L-i-1]==1 && i <= r-1){ // C to C, right single strand part
                                l2 += 0;
                            }else if (reffrag[L-i-1]==2 && i <= L-npos-1){ // G to G, right double strand part, right of the nick
                                l2 += log(1-delta);
                            }else if (reffrag[L-i-1]==1 && i <= L-npos-1){ // C to C, right double strand part, right of the nick
                                l2 += 0;
                            }else if (reffrag[L-i-1]==2 && i > L-npos-1){ // G to G, right double strand part, left of the nick
                                l2 += 0;
                            }else if (reffrag[L-i-1]==1 && i > L-npos-1){ // C to C, right double strand part, left of the nick
                                l2 += log(1-delta);
                            }else if (reffrag[L-i-1]==frag[L-i-1]){ // All other possible no changes
                                l2 += 0;
                            }else if (reffrag[L-i-1]!=frag[L-i-1]){ // All other possible changes
                                l2 += 0;
                            }
                        }
                        
                        // double error1 = phred_error[seq_error[i]];
                        // double error1AThird = phred_error_a_third[seq_error[i]];
                        if (reffrag[i]<4){
                            if (reffrag[i]==1 && i<=l-1){ // C to C, left single strand part
                                l2 += log(1-delta_s);
                            }else if (reffrag[i]==2 && i<=l-1){ // G to G, left single strand part
                                l2 += 0;
                            }else if (reffrag[i]==1){ // C to C, left double strand part
                                l2 += log(1-delta);
                            }else if (reffrag[i]==2){ // G to G, left double strand part
                                l2 += 0;
                            }else if (reffrag[i]==frag[i]){ // All other possible no changes
                                l2 += 0;
                            }else if (reffrag[i]!=frag[i]){ // All other possible changes
                                l2 += 0;
                            }
                        }
                    }
                    double dpnick = npos < L-r-1 ? nv/(1+(L-l-r-2)*nv) : (1-nv)/(1+(L-l-r-2)*nv);
                    np_pmd_anc += exp(l2)*dp*dpnick;
                    pnick += dpnick;
                }
                
                //nick occurring outside both l_check region
                double l2 = 0;
                for (int i=0; i<l_check; i++){
                    // double error1 = phred_error[seq_error[i]];
                    // double error1AThird = phred_error_a_third[seq_error[i]];
                    if (reffrag[i]<4){
                        if (reffrag[i]==1 && i<=l-1){ // C to C, left single strand part
                            l2 += log(1-delta_s);
                        }else if (reffrag[i]==2 && i<=l-1){ // G to G, left single strand part
                            l2 += 0;
                        }else if (reffrag[i]==1 && i>l-1){ // C to C, left double strand part
                            l2 += log(1-delta);
                        }else if (reffrag[i]==2 && i>l-1){ // G to G, left double strand part
                            l2 += 0;
                        }else if (reffrag[i]==frag[i]){ // All other possible no changes
                            l2 += 0;
                        }else if (reffrag[i]!=frag[i]){ // All other possible changes
                            l2 += 0;
                        }
                    }
                    
                    // double error2 = phred_error[seq_error[L-i-1]];
                    // double error2AThird = phred_error_a_third[seq_error[L-i-1]];
                    if (reffrag[L-i-1]<4){
                        if (reffrag[L-i-1]==2 && i <= r-1){ // G to G, right single strand part
                            l2 += log(1-delta_s);
                        }else if(reffrag[L-i-1]==1 && i <= r-1){ // C to C, right single strand part
                            l2 += 0;
                        }else if (reffrag[L-i-1]==2 && i > r-1){ // G to G, right double strand part
                            l2 += log(1-delta);
                        }else if (reffrag[L-i-1]==1 && i > r-1){ // C to T change, right double strand part
                            l2 += 0;
                        }else if (reffrag[L-i-1]==frag[L-i-1]){ // All other possible no changes
                            l2 += 0;
                        }else if (reffrag[L-i-1]!=frag[L-i-1]){ // All other possible changes
                            l2 += 0;
                        }
                    }
                }
                np_pmd_anc += exp(l2)*dp*(1-pnick);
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
                        // double error1 = phred_error[seq_error[i]];
                        // double error1AThird = phred_error_a_third[seq_error[i]];
                        if (reffrag[i]<4){
                            if (reffrag[i]==1 && i<=l-1){// C to C, left single strand part
                                l2 += log(1-delta_s);
                            }else if (reffrag[i]==2 && i<=l-1){ // G to G, left single strand part
                                l2 += 0;
                            }else if (reffrag[i]==1 && i<=npos){ // C to C, left double strand part before nick
                                l2 += log(1-delta);
                            }else if (reffrag[i]==2 && i<=npos){ // G to G, left double strand part before nick
                                l2 += 0;
                            }else if (reffrag[i]==1 && i>npos){ // C to C, left double strand part after nick
                                l2 += 0;
                            }else if (reffrag[i]==2 && i>npos){ // G to A change, left double strand part after nick
                                l2 += log(1-delta);
                            }else if (reffrag[i]==frag[i]){ // All other possible no changes
                                l2 += 0;
                            }else if (reffrag[i]!=frag[i]){ // All other possible changes
                                l2 += 0;
                            }
                        }
                        
                        // double error2 = phred_error[seq_error[L-i-1]];
                        // double error2AThird = phred_error_a_third[seq_error[L-i-1]];
                        if (reffrag[L-i-1]<4){
                            if (reffrag[L-i-1]==2){ // G to G, right single strand part
                                l2 += log(1-delta_s);
                            }else if(reffrag[L-i-1]==1){ // C to C, right single strand part
                                l2 += 0;
                            }else if (reffrag[L-i-1]==frag[L-i-1]){ // All other possible no changes
                                l2 += 0;
                            }else if (reffrag[L-i-1]!=frag[L-i-1]){ // All other changes
                                l2 += 0;
                            }
                        }
                    }
                    double dpnick = nv/(1+(L-l-r-2)*nv);
                    np_pmd_anc += exp(l2)*dp*dpnick;
                    pnick += dpnick;
                }
                //nick occurring outside both l_check region
                double l2 = 0;
                for (int i=0; i<l_check; i++){
                    // double error1 = phred_error[seq_error[i]];
                    // double error1AThird = phred_error_a_third[seq_error[i]];
                    if (reffrag[i]<4){
                        if (reffrag[i]==1 && i<=l-1){ // C to C, left single strand part
                            l2 += log(1-delta_s);
                        }else if (reffrag[i]==2 && i<=l-1){ // G to G, left single strand part
                            l2 += 0;
                        }else if (reffrag[i]==1 && i>l-1){ // C to C, left double strand part
                            l2 += log(1-delta);
                        }else if (reffrag[i]==2 && i>l-1){ // G to G, left double strand part
                            l2 += 0;
                        }else if (reffrag[i]==frag[i]){ // All other possible no changes
                            l2 += 0;
                        }else if (reffrag[i]!=frag[i]){ // All other possible changes
                            l2 += 0;
                        }
                    }
                    
                    // double error2 = phred_error[seq_error[L-i-1]];
                    // double error2AThird = phred_error_a_third[seq_error[L-i-1]];
                    if (reffrag[L-i-1]<4){
                        if (reffrag[L-i-1]==2 && i <= r-1){ // G to G, right single strand part
                            l2 += log(1-delta_s);
                        }else if(reffrag[L-i-1]==1 && i <= r-1){ // C to C, right single strand part
                            l2 += 0;
                        }else if (reffrag[L-i-1]==frag[L-i-1]){ // All other possible no changes
                            l2 += 0;
                        }else if (reffrag[L-i-1]!=frag[L-i-1]){ // All other possible changes
                            l2 += 0;
                        }
                    }
                }
                np_pmd_anc += exp(l2)*dp*(1-pnick);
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
                        //double error2 = phred_error[seq_error[L-i-1]];
                        //double error2AThird = phred_error_a_third[seq_error[L-i-1]];
                        if (reffrag[L-i-1]<4){
                            if (reffrag[L-i-1]==2 && i <= r-1){ // G to G, right single strand part
                                l2 += log(1-delta_s);
                            }else if(reffrag[L-i-1]==1 && i <= r-1){ // C to C, right single strand part
                                l2 += 0;
                            }else if (reffrag[L-i-1]==2 && i <= L-npos-1){ // G to G, right double strand part, right of the nick
                                l2 += log(1-delta);
                            }else if (reffrag[L-i-1]==1 && i <= L-npos-1){ // C to C, right double strand part, right of the nick
                                l2 += 0;
                            }else if (reffrag[L-i-1]==2 && i > L-npos-1){ // G to G, right double strand part, left of the nick
                                l2 += 0;
                            }else if (reffrag[L-i-1]==1 && i > L-npos-1){ // C to C, right double strand part, left of the nick
                                l2 += log(1-delta);
                            }else if (reffrag[L-i-1]==frag[L-i-1]){ // All other possible no changes
                                l2 += 0;
                            }else if (reffrag[L-i-1]!=frag[L-i-1]){ // All other possible changes
                                l2 += 0;
                            }
                        }
                        
                        // double error1 = phred_error[seq_error[i]];
                        // double error1AThird = phred_error_a_third[seq_error[i]];
                        if (reffrag[i]<4){
                            if (reffrag[i]==1){ // C to C, left single strand part
                                l2 += log(1-delta_s);
                            }else if (reffrag[i]==2){ // G to G, left single strand part
                                l2 += 0;
                            }else if (reffrag[i]==frag[i]){ // All other possible no changes
                                l2 += 0;
                            }else if (reffrag[i]!=frag[i]){ // All other possible changes
                                l2 += 0;
                            }
                        }
                    }
                    double dpnick = npos < L-r-1 ? nv/(1+(L-l-r-2)*nv) : (1-nv)/(1+(L-l-r-2)*nv);
                    np_pmd_anc += exp(l2)*dp*dpnick;
                    pnick += dpnick;
                }
                // nick occurring outside both l_check region
                double l2 = 0;
                for (int i=0; i<l_check; i++){
                    // double error1 = phred_error[seq_error[i]];
                    // double error1AThird = phred_error_a_third[seq_error[i]];
                    if (reffrag[i]<4){
                        if (reffrag[i]==1){ // C to C, left single strand part
                            l2 += log(1-delta_s);
                        }else if (reffrag[i]==2){ // G to G, left single strand part
                            l2 += 0;
                        }else if (reffrag[i]==frag[i]){ // All other possible no changes
                            l2 += 0;
                        }else if (reffrag[i]!=frag[i]){ // All other possible changes
                            l2 += 0;
                        }
                    }
                    
                    // double error2 = phred_error[seq_error[L-i-1]];
                    // double error2AThird = phred_error_a_third[seq_error[L-i-1]];
                    if (reffrag[L-i-1]<4){
                        if (reffrag[L-i-1]==2 && i <= r-1){ // G to G, right single strand part
                            l2 += log(1-delta_s);
                        }else if(reffrag[L-i-1]==1 && i <= r-1){ // C to C, right single strand part
                            l2 += 0;
                        }else if (reffrag[L-i-1]==2 && i > r-1){ // G to G, right double strand part
                            l2 += log(1-delta);
                        }else if (reffrag[L-i-1]==1 && i > r-1){ // C to T change, right double strand part
                            l2 += 0;
                        }else if (reffrag[L-i-1]==frag[L-i-1]){ // All other possible no changes
                            l2 += 0;
                        }else if (reffrag[L-i-1]!=frag[L-i-1]){ // All other possible changes
                            l2 += 0;
                        }
                    }
                }
                np_pmd_anc += exp(l2)*dp*(1-pnick);
            }
            p += dp;
        }
    }
    
    //Investigate each possible left and right 5' overhang pair with (l,r) > l_check (15)
    if (1-p > tol){
        double l2 = 0;
        for (int i=0; i<l_check; i++){
            // double error1 = phred_error[seq_error[i]];
            // double error1AThird = phred_error_a_third[seq_error[i]];
            if (reffrag[i]<4){
                if (reffrag[i]==1){ // C to C, left single strand part
                    l2 += log(1-delta_s);
                }else if (reffrag[i]==2){ // G to G, left single strand part
                    l2 += 0;
                }else if (reffrag[i]==frag[i]){ // All other possible no changes
                    l2 += 0;
                }else if (reffrag[i]!=frag[i]){  // All other possible changes
                    l2 += 0;
                }
            }
            
            // double error2 = phred_error[seq_error[L-i-1]];
            // double error2AThird = phred_error_a_third[seq_error[L-i-1]];
            if (reffrag[L-i-1]<4){
                if (reffrag[L-i-1]==2){ // G to G, right single strand part
                    l2 += log(1-delta_s);
                }else if(reffrag[L-i-1]==1){ // C to C, right single strand part
                    l2 += 0;
                }else if (reffrag[L-i-1]==frag[L-i-1]){ // All other possible no changes
                    l2 += 0;
                }else if (reffrag[L-i-1]!=frag[L-i-1]){ // All other possible changes
                    l2 += 0;
                }
            }
        }
        np_pmd_anc += exp(l2)*(1-p);
    }
    return np_pmd_anc;
}


double no_pmd_given_anc_nb(char reffrag[], char frag[], int L, double lambda, double delta, double delta_s, double nv,double tol,int l_check){
    double np_pmd_anc=0; // Likelihood
    double p = 0; // Accumulated prob of (l,r)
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
                        //double error1 = phred_error[seq_error[L-i-1]]; //rev-comp but error rate should be the same
                        //double error1AThird = phred_error_a_third[seq_error[L-i-1]]; //rev-comp
                        if (reffrag[L-i-1]<4){
                            if (reffrag[L-i-1]==2 && i<=l-1){// C to C, left single strand part, rev-comp
                                l2 += log(1-delta_s);
                            }else if (reffrag[L-i-1]==1 && i<=l-1){ // G to G, left single strand part, rev-comp
                                l2 += 0;
                            }else if (reffrag[L-i-1]==2 && i<=npos){ // C to C, left double strand part before nick, rev-comp
                                l2 += log(1-delta);
                            }else if (reffrag[L-i-1]==1 && i<=npos){ // G to G, left double strand part before nick, rev-comp
                                l2 += 0;
                            }else if (reffrag[L-i-1]==2 && i>npos){ // C to C, left double strand part after nick, rev-comp
                                l2 += 0;
                            }else if (reffrag[L-i-1]==1 && i>npos){ // G to G, left double strand part after nick, rev-comp
                                l2 += log(1-delta);
                            }else if (reffrag[L-i-1]==frag[L-i-1]){ // All other possible no changes, rev-comp
                                l2 += 0;
                            }else if (reffrag[L-i-1]!=frag[L-i-1]){ // All other possible changes, rev-comp
                                l2 += 0;
                            }
                        }
                        
                        //double error2 = phred_error[seq_error[i]];
                        //double error2AThird = phred_error_a_third[seq_error[i]];
                        if (reffrag[i]<4){
                            if (reffrag[i]==1 && i <= r-1){ // G to G, right single strand part, rev-comp
                                l2 += log(1-delta_s);
                            }else if(reffrag[i]==2 && i <= r-1){ // C to C, right single strand part, rev-comp
                                l2 += 0;
                            }else if (reffrag[i]==1){ // G to G, right double strand part, rev-comp
                                l2 += log(1-delta);
                            }else if (reffrag[i]==2){ // C to C, right double strand part, rev-comp
                                l2 += 0;
                            }else if (reffrag[i]==frag[i]){ // All other possible no changes, rev-comp
                                l2 += 0;
                            }else if (reffrag[i]!=frag[i]){ // All other changes, rev-comp
                                l2 += 0;
                            }
                        }
                    }
                    double dpnick = nv/(1+(L-l-r-2)*nv);
                    np_pmd_anc += exp(l2)*dp*dpnick;
                    pnick += dpnick;
                }
                
                //--------- - - - -                        - - - ------------//
                //                                          /|\              //
                //                                           |___ Nick       //
                for (int npos = L-l_check; npos <= L-r-1; npos++){ //Nick is within right l_check region
                    double l2 = 0;
                    for (int i=0; i<l_check; i++){
                        //double error2 = phred_error[seq_error[i]];
                        //double error2AThird = phred_error_a_third[seq_error[i]];
                        if (reffrag[i]<4){
                            if (reffrag[i]==1 && i <= r-1){ // G to G, right single strand part, rev-comp
                                l2 += log(1-delta_s);
                            }else if(reffrag[i]==2 && i <= r-1){ // C to C, right single strand part, rev-comp
                                l2 += 0;
                            }else if (reffrag[i]==1 && i <= L-npos-1){ // G to G, right double strand part, right of the nick, rev-comp
                                l2 += log(1-delta);
                            }else if (reffrag[i]==2 && i <= L-npos-1){ // C to C, right double strand part, right of the nick, rev-comp
                                l2 += 0;
                            }else if (reffrag[i]==1 && i > L-npos-1){ // G to G, right double strand part, left of the nick, rev-comp
                                l2 += 0;
                            }else if (reffrag[i]==2 && i > L-npos-1){ // C to C, right double strand part, left of the nick, rev-comp
                                l2 += log(1-delta);
                            }else if (reffrag[i]==frag[i]){ // All other possible no changes, rev-comp
                                l2 += 0;
                            }else if (reffrag[i]!=frag[i]){ // All other possible changes, rev-comp
                                l2 += 0;
                            }
                        }
                        
                        // double error1 = phred_error[seq_error[L-i-1]];
                        // double error1AThird = phred_error_a_third[seq_error[L-i-1]];
                        if (reffrag[L-i-1]<4){
                            if (reffrag[L-i-1]==2 && i<=l-1){ // C to C, left single strand part, rev-comp
                                l2 += log(1-delta_s);
                            }else if (reffrag[L-i-1]==1 && i<=l-1){ // G to G, left single strand part, rev-comp
                                l2 += 0;
                            }else if (reffrag[L-i-1]==2){ // C to C, left double strand part, rev-comp
                                l2 += log(1-delta);
                            }else if (reffrag[L-i-1]==1){ // G to G, left double strand part, rev-comp
                                l2 += 0;
                            }else if (reffrag[L-i-1]==frag[L-i-1]){ // All other possible no changes, rev-comp
                                l2 += 0;
                            }else if (reffrag[L-i-1]!=frag[L-i-1]){ // All other possible changes, rev-comp
                                l2 += 0;
                            }
                        }
                    }
                    double dpnick = npos < L-r-1 ? nv/(1+(L-l-r-2)*nv) : (1-nv)/(1+(L-l-r-2)*nv);
                    np_pmd_anc += exp(l2)*dp*dpnick;
                    pnick += dpnick;
                }
                
                //nick occurring outside both l_check region
                //--------- - - - -                        - - - ------------//
                //                         /|\                               //
                //                          |___ Nick                        //
                double l2 = 0;
                for (int i=0; i<l_check; i++){
                    // double error1 = phred_error[seq_error[L-i-1]];
                    // double error1AThird = phred_error_a_third[seq_error[L-i-1]];
                    if (reffrag[L-i-1]<4){
                        if (reffrag[L-i-1]==2 && i<=l-1){ // C to C, left single strand part, rev-comp
                            l2 += log(1-delta_s);
                        }else if (reffrag[L-i-1]==1 && i<=l-1){ // G to G, left single strand part, rev-comp
                            l2 += 0;
                        }else if (reffrag[L-i-1]==2 && i>l-1){ // C to C, left double strand part, rev-comp
                            l2 += log(1-delta);
                        }else if (reffrag[L-i-1]==1 && i>l-1){ // G to G, left double strand part, rev-comp
                            l2 += 0;
                        }else if (reffrag[L-i-1]==frag[L-i-1]){ // All other possible no changes, rev-comp
                            l2 += 0;
                        }else if (reffrag[L-i-1]!=frag[L-i-1]){ // All other possible changes, rev-comp
                            l2 += 0;
                        }
                    }
                    
                    // double error2 = phred_error[seq_error[i]];
                    // double error2AThird = phred_error_a_third[seq_error[i]];
                    if (reffrag[i]<4){
                        if (reffrag[i]==1 && i <= r-1){ // G to G, right single strand part, rev-comp
                            l2 += log(1-delta_s);
                        }else if(reffrag[i]==2 && i <= r-1){ // C to C, right single strand part, rev-comp
                            l2 += 0;
                        }else if (reffrag[i]==1 && i > r-1){ // G to G, right double strand part, rev-comp
                            l2 += log(1-delta);
                        }else if (reffrag[i]==2 && i > r-1){ // C to C, right double strand part, rev-comp
                            l2 += 0;
                        }else if (reffrag[i]==frag[i]){ // All other possible no changes, rev-comp, rev-comp
                            l2 += 0;
                        }else if (reffrag[i]!=frag[i]){ // All other possible changes, rev-comp
                            l2 += 0;
                        }
                    }
                }
                np_pmd_anc += exp(l2)*dp*(1-pnick);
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
                for (int npos=l; npos<=(l_check-1 < L-r-1 ? l_check-1 : L-r-1); npos++){ //Nick is within left l_check region
                    double l2 = 0;
                    for (int i=0; i<l_check; i++){
                        // double error1 = phred_error[seq_error[L-i-1]];
                        // double error1AThird = phred_error_a_third[seq_error[L-i-1]];
                        if (reffrag[L-i-1]<4){
                            if (reffrag[L-i-1]==2 && i<=l-1){ // C to C, left single strand part, rev-comp
                                l2 += log(1-delta_s);
                            }else if (reffrag[L-i-1]==1 && i<=l-1){ // G to G, left single strand part, rev-comp
                                l2 += 0;
                            }else if (reffrag[L-i-1]==2 && i<=npos){ // C to C, left double strand part before nick, rev-comp
                                l2 += log(1-delta);
                            }else if (reffrag[L-i-1]==1 && i<=npos){ // G to G, left double strand part before nick, rev-comp
                                l2 += 0;
                            }else if (reffrag[L-i-1]==2 && i>npos){ // C to C, left double strand part after nick, rev-comp
                                l2 += 0;
                            }else if (reffrag[L-i-1]==1 && i>npos){ // G to G, left double strand part after nick, rev-comp
                                l2 += log(1-delta);
                            }else if (reffrag[L-i-1]==frag[L-i-1]){ // All other possible no changes, rev-comp
                                l2 += 0;
                            }else if (reffrag[L-i-1]!=frag[L-i-1]){ // All other possible changes, rev-comp
                                l2 += 0;
                            }
                        }
                        
                        // double error2 = phred_error[seq_error[i]];
                        // double error2AThird = phred_error_a_third[seq_error[i]];
                        if (reffrag[i]<4){
                            if (reffrag[i]==1){ // G to G, right single strand part, rev-comp
                                l2 += log(1-delta_s);
                            }else if(reffrag[i]==2){ // C to C, right single strand part, rev-comp
                                l2 += 0;
                            }else if (reffrag[i]==frag[i]){ // All other possible no changes, rev-comp
                                l2 += 0;
                            }else if (reffrag[i]!=frag[i]){ // All other changes, rev-comp
                                l2 += 0;
                            }
                        }
                    }
                    double dpnick = nv/(1+(L-l-r-2)*nv);
                    np_pmd_anc += exp(l2)*dp*dpnick;
                    pnick += dpnick;
                }
                //nick occurring outside both l_check region
                //--------- - - - -                        ------------------//
                //                           /|\                             //
                //                            |___ Nick                      //
                double l2 = 0;
                for (int i=0; i<l_check; i++){
                    // double error1 = phred_error[seq_error[L-i-1]];
                    // double error1AThird = phred_error_a_third[seq_error[L-i-1]];
                    if (reffrag[L-i-1]<4){
                        if (reffrag[L-i-1]==2 && i<=l-1){ // C to C, left single strand part, rev-comp
                            l2 += log(1-delta_s);
                        }else if (reffrag[L-i-1]==1 && i<=l-1){ // G to G, left single strand part, rev-comp
                            l2 += 0;
                        }else if (reffrag[L-i-1]==2 && i>l-1){ // C to C, left double strand part, rev-comp
                            l2 += log(1-delta);
                        }else if (reffrag[L-i-1]==1 && i>l-1){ // G to G, left double strand part, rev-comp
                            l2 += 0;
                        }else if (reffrag[L-i-1]==frag[L-i-1]){ // All other possible no changes, rev-comp
                            l2 += 0;
                        }else if (reffrag[L-i-1]!=frag[L-i-1]){ // All other possible changes, rev-comp
                            l2 += 0;
                        }
                    }
                    
                    // double error2 = phred_error[seq_error[i]];
                    // double error2AThird = phred_error_a_third[seq_error[i]];
                    if (reffrag[i]<4){
                        if (reffrag[i]==1){ // G to G, right single strand part, rev-comp
                            l2 += log(1-delta_s);
                        }else if(reffrag[i]==2){ // C to C, right single strand part, rev-comp
                            l2 += 0;
                        }else if (reffrag[i]==frag[i]){ // All other possible no changes, rev-comp
                            l2 += 0;
                        }else if (reffrag[i]!=frag[i]){ // All other possible changes, rev-comp
                            l2 += 0;
                        }
                    }
                }
                np_pmd_anc += exp(l2)*dp*(1-pnick);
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
                for (int npos = (L-l_check-1 > l ? L-l_check-1 : l); npos <= L-r-1; npos++){ //Nick is within right l_check region
                    double l2 = 0;
                    for (int i=0; i<l_check; i++){
                        // double error2 = phred_error[seq_error[i]];
                        // double error2AThird = phred_error_a_third[seq_error[i]];
                        if (reffrag[i]<4){
                            if (reffrag[i]==1 && i <= r-1){ // G to G, right single strand part, rev-comp
                                l2 += log(1-delta_s);
                            }else if(reffrag[i]==2 && i <= r-1){ // C to C, right single strand part, rev-comp
                                l2 += 0;
                            }else if (reffrag[i]==1 && i <= L-npos-1){ // G to G, right double strand part, right of the nick, rev-comp
                                l2 += log(1-delta);
                            }else if (reffrag[i]==2 && i <= L-npos-1){ // C to C, right double strand part, right of the nick, rev-comp
                                l2 += 0;
                            }else if (reffrag[i]==1 && i > L-npos-1){ // G to A, right double strand part, left of the nick, rev-comp
                                l2 += 0;
                            }else if (reffrag[i]==2 && i > L-npos-1){ // C to C, right double strand part, left of the nick, rev-comp
                                l2 += log(1-delta);
                            }else if (reffrag[i]==frag[i]){ // All other possible no changes, rev-comp
                                l2 += 0;
                            }else if (reffrag[i]!=frag[i]){ // All other possible changes, rev-comp
                                l2 += 0;
                            }
                        }
                        
                        // double error1 = phred_error[seq_error[L-i-1]];
                        // double error1AThird = phred_error_a_third[seq_error[L-i-1]];
                        if (reffrag[L-i-1]<4){
                            if (reffrag[L-i-1]==2){ // C to C, left single strand part, rev-comp
                                l2 += log(1-delta_s);
                            }else if (reffrag[L-i-1]==1){ // G to G, left single strand part, rev-comp
                                l2 += 0;
                            }else if (reffrag[L-i-1]==frag[L-i-1]){ // All other possible no changes, rev-comp
                                l2 += 0;
                            }else if (reffrag[L-i-1]!=frag[L-i-1]){ // All other possible changes, rev-comp
                                l2 += 0;
                            }
                        }
                    }
                    double dpnick = npos < L-r-1 ? nv/(1+(L-l-r-2)*nv) : (1-nv)/(1+(L-l-r-2)*nv);
                    np_pmd_anc += exp(l2)*dp*dpnick;
                    pnick += dpnick;
                }
                
                //-----------------                        - - - - ----------//
                //                             /|\                           //
                //                              |___ Nick                    //
                // nick occurring outside both l_check region
                double l2 = 0;
                for (int i=0; i<l_check; i++){
                    // double error1 = phred_error[seq_error[L-i-1]];
                    // double error1AThird = phred_error_a_third[seq_error[L-i-1]];
                    if (reffrag[L-i-1]<4){
                        if (reffrag[L-i-1]==2){ // C to C, left single strand part, rev-comp
                            l2 += log(1-delta_s);
                        }else if (reffrag[L-i-1]==1){ // G to G, left single strand part, rev-comp
                            l2 += 0;
                        }else if (reffrag[L-i-1]==frag[L-i-1]){ // All other possible no changes, rev-comp
                            l2 += 0;
                        }else if (reffrag[L-i-1]!=frag[L-i-1]){ // All other possible changes, rev-comp
                            l2 += 0;
                        }
                    }
                    
                    // double error2 = phred_error[seq_error[i]];
                    // double error2AThird = phred_error_a_third[seq_error[i]];
                    if (reffrag[i]<4){
                        if (reffrag[i]==1 && i <= r-1){ // G to G, right single strand part, rev-comp
                            l2 += log(1-delta_s);
                        }else if(reffrag[i]==2 && frag[i]==0 && i <= r-1){ // C to T change, right single strand part, rev-comp
                            l2 += 0;
                        }else if (reffrag[i]==1 && i > r-1){ // G to A change, right double strand part, rev-comp
                            l2 += log(1-delta);
                        }else if (reffrag[i]==2 && i > r-1){ // C to T change, right double strand part, rev-comp
                            l2 += 0;
                        }else if (reffrag[i]==frag[i]){ // All other possible no changes, rev-comp
                            l2 += 0;
                        }else if (reffrag[i]!=frag[i]){ // All other possible changes, rev-comp
                            l2 += 0;
                        }
                    }
                }
                np_pmd_anc += exp(l2)*dp*(1-pnick);
            }
            p += dp;
        }
    }
    
    //-----------------                        ------------------//
    //                             /|\                           //
    //                              |___ Nick                    //
    //Investigate each possible left and right 5' overhang pair with (l,r) > l_check (15)
    if (1-p > tol){
        double l2 = 0;
        for (int i=0; i<l_check; i++){
            // double error1 = phred_error[seq_error[L-i-1]];
            // double error1AThird = phred_error_a_third[seq_error[L-i-1]];
            if (reffrag[L-i-1]<4){
                if (reffrag[L-i-1]==2){ // C to C, left single strand part, rev-comp
                    l2 += log(1-delta_s);
                }else if (reffrag[L-i-1]==1){ // G to G, left single strand part, rev-comp
                    l2 += 0;
                }else if (reffrag[L-i-1]==frag[L-i-1]){ // All other possible no changes, rev-comp
                    l2 += 0;
                }else if (reffrag[L-i-1]!=frag[L-i-1]){ // All other possible changes, rev-comp
                    l2 += 0;
                }
            }
            
            // double error2 = phred_error[seq_error[i]];
            // double error2AThird = phred_error_a_third[seq_error[i]];
            if (reffrag[i]<4){
                if (reffrag[i]==1){ // G to G, right single strand part, rev-comp
                    l2 += log(1-delta_s);
                }else if(reffrag[i]==2){ // C to C, right single strand part, rev-comp
                    l2 += 0;
                }else if (reffrag[i]==frag[i]){ // All other possible no changes, rev-comp
                    l2 += 0;
                }else if (reffrag[i]!=frag[i]){ // All other possible changes, rev-comp
                    l2 += 0;
                }
            }
        }
        np_pmd_anc += exp(l2)*(1-p);
    }
    return np_pmd_anc;
}

// The function below is for calculating the posterior prob of being ancient
double anc_prob(char reffrag[], char frag[], int L, double lambda, double delta, double delta_s, double nv, uint8_t seq_error[], int model, double eps, double anc_mu, double anc_si, double mod_mu, double mod_si, int isrecal, int len_limit, int len_min,double tol,int l_check){
  double l_err = error_lik(reffrag, frag,  L,  seq_error,l_check); // Modern Likelihood/Only Sequencing-error Likelihood
    double prior_anc = 1-eps;
    double post_anc = 0;
    double l_anc_l = 1;
    double l_err_l = 1;
    if (isrecal == 1){
        double x_max1 = ((double)len_limit-1+0.5-anc_mu)/anc_si;
        double x_min1 = ((double)len_min-0.5-anc_mu)/anc_si;
        double x_max2 = ((double)len_limit-1+0.5-mod_mu)/mod_si;
        double x_min2 = ((double)len_min-0.5-mod_mu)/mod_si;
        double y_max1 = (std::min((double)len_limit-1,std::max((double)len_min,(double)L))+0.5-anc_mu)/anc_si;
        double y_min1 = (std::max((double)len_min,std::min((double)len_limit-1,(double)L))-0.5-anc_mu)/anc_si;
        double y_max2 = (std::min((double)len_limit-1,std::max((double)len_min,(double)L))+0.5-mod_mu)/mod_si;
        double y_min2 = (std::max((double)len_min,std::min((double)len_limit-1,(double)L))-0.5-mod_mu)/mod_si;
        l_anc_l = normal_inc(y_max1, y_min1, x_max1, x_min1);
        l_err_l = normal_inc(y_max2, y_min2, x_max2, x_min2);
    }
    if (model==0){
      double l_anc_b = pmd_lik_b(reffrag, frag, L, lambda, delta, delta_s, nv, seq_error,tol,l_check); // Ancient Likelihood based on biotin model
        post_anc = prior_anc * l_anc_b * l_anc_l/(prior_anc * l_anc_b * l_anc_l+ (1-prior_anc) * l_err * l_err_l);
	//double test = exp(-10);
        //cout<<prior_anc<<" "<<l_anc_b<<" "<<l_anc_l<<" "<<prior_anc * l_anc_b * l_anc_l<<" "<<test<<"Lei Lei Lei\n";
    }else if(model==1){
      double l_anc_nb = 0.5*pmd_lik_b(reffrag, frag, L, lambda, delta, delta_s, nv, seq_error,tol,l_check)+0.5*pmd_lik_nb(reffrag, frag, L, lambda, delta, delta_s, nv, seq_error,tol,l_check); // Ancient Likelihood based on non-biotin model
        //        cout << "l_anc_nb is "<<l_anc_nb<<"\n";
        //        cout << "PMDLik_b is "<<pmd_lik_b(reffrag, frag, L, lambda, delta, delta_s, nv, seq_error)<<"\n";
        //        cout << "PMDLik_nb is "<<pmd_lik_nb(reffrag, frag, L, lambda, delta, delta_s, nv, seq_error)<<"\n";
        post_anc = prior_anc * l_anc_nb * l_anc_l/(prior_anc * l_anc_nb * l_anc_l + (1-prior_anc) * l_err * l_err_l);
    }
    if (post_anc < 0){
        post_anc = 0;
    }else if(post_anc > 1){
        post_anc = 1;
    }
    return post_anc;
}


// The function below is for calculating the posterior prob of being damaged given ancient
double pmd_prob(char reffrag[], char frag[], int L, double lambda, double delta, double delta_s, double nv, uint8_t seq_error[], int model,double tol,int l_check){
  double l_err = error_lik(reffrag, frag,  L,  seq_error,l_check); // Modern Likelihood/Only Sequencing-error Likelihood
    //double prior_pmd = 0.25+0.5*lambda/(1-pow(1-lambda,L-1))*(1-pow((1-lambda)*(1-delta_s/4)/(1-delta/4),L-1))/(1-(1-lambda)*(1-delta_s/4)/(1-delta/4))+0.25*pow(lambda,2)/pow(1-pow(1-lambda,L-1),2)*(1-pow((1-lambda)*(1-delta_s/4)/(1-delta/4),L-1))/pow(1-(1-lambda)*(1-delta_s/4)/(1-delta/4),2)-0.25*pow(lambda,2)/pow(1-pow(1-lambda,L-1),2)*(L-1)*pow((1-lambda)*(1-delta_s/4)/(1-delta/4),L-1)/(1-(1-lambda)*(1-delta_s/4)/(1-delta/4));
    //prior_pmd = 1 - prior_pmd * pow(1-delta,L)/(0.75+0.25*(1-pow(1-lambda,L-1)-(L-1)*lambda*pow(1-lambda,L-1))/pow(1-pow(1-lambda,L-1),2));
    double post_pmd = 0;
    if (model==0){
      double l_anc_b = pmd_lik_b(reffrag, frag, L, lambda, delta, delta_s, nv, seq_error,tol,l_check);
      double np_pmd_anc_b = no_pmd_given_anc_b(reffrag, frag, L, lambda, delta, delta_s, nv,tol,l_check);
        post_pmd = 1-np_pmd_anc_b*l_err/l_anc_b;
    }else if(model==1){
      double l_anc_nb = 0.5*pmd_lik_b(reffrag, frag, L, lambda, delta, delta_s, nv, seq_error,tol,l_check) + 0.5*pmd_lik_nb(reffrag, frag, L, lambda, delta, delta_s, nv, seq_error,tol,l_check);
      double np_pmd_anc_nb = 0.5*no_pmd_given_anc_b(reffrag, frag, L, lambda, delta, delta_s, nv,tol,l_check)+0.5*no_pmd_given_anc_nb(reffrag, frag, L, lambda, delta, delta_s, nv,tol,l_check);
        post_pmd = 1-np_pmd_anc_nb*l_err/l_anc_nb;
    }
    if (post_pmd < 0){
        post_pmd = 0;
    }else if(post_pmd > 1){
        post_pmd = 1;
    }
    return post_pmd;
}

bam_hdr_t* calc_pp_pmd_prob(char *ref_name,char *ifname, char* ofname, int mapped_only,int se_only, int mapq, faidx_t *seq_ref, int len_limit, int len_min, int model, double eps, double lambda, double delta, double delta_s, double nv, double anc_mu, double anc_si, double mod_mu, double mod_si, int isrecal, kstring_t *str_cli,double **deam_rate_ct,double **deam_rate_ga,double tol,int l_check)
{
  //  exit(0);
    fprintf(stderr,"print msg mapped_only: %d\n",mapped_only);
    htsFormat *dingding5 =(htsFormat*) calloc(1,sizeof(htsFormat));
    htsFormat *dingding6 =(htsFormat*) calloc(1,sizeof(htsFormat));

    char reconstructed_ref[512];
    char myread[512];
    char myrefe[512];
    char yourread[512];
    char yourrefe[512];
    uint8_t  yourqual[512];
    std::pair< kstring_t*, std::vector<int> >  mypair;
    kstring_t *kstr =new kstring_t;
    kstr->l=kstr->m=0;
    kstr->s=NULL;
    mypair.first = kstr;
    samFile *in=NULL;
    samFile *out=NULL;
    
    if (ofname!=NULL){
        out = sam_open_format(ofname, strdup("wb"), dingding6);
        int nthreads = 1;
        htsThreadPool p = {NULL, 0};
        if(nthreads>1){
            if (!(p.pool = hts_tpool_init(nthreads))) {
                fprintf(stderr, "Error creating thread pool\n");
                //return 0;
            }
            //hts_set_opt(in,  HTS_OPT_THREAD_POOL, &p);
            if (out) hts_set_opt(out, HTS_OPT_THREAD_POOL, &p);
        }
        //queue_t *queue1 = init_queue_t(nreads_per_pos);
    }
    //queue_t *queue1 = init_queue_t(nreads_per_pos);
    //queue_t *queue = init_queue_t(nreads_per_pos);
    char refe_base, read_base;
    //code below only relevant if using cram files
    if(ref_name!=NULL){
        char *ref =(char*) malloc(10 + strlen(ref_name) + 1);
        snprintf(ref,10 + strlen(ref_name) + 1, "reference=%s", ref_name);
        hts_opt_add((hts_opt **)&dingding5->specific,ref);
        free(ref);
    }
    if(strstr(ifname,".cram")!=NULL && ref_name==NULL){
        fprintf(stderr,"\t-> cram file requires reference with -T FILE.fa \n");
        exit(0);
    }
    if((in=sam_open_format(ifname,"r",dingding5))==NULL ){
        fprintf(stderr,"[%s] nonexistant file: %s\n",__FUNCTION__,ifname);
        exit(0);
    }
    
    bam_hdr_t  *hdr = sam_hdr_read(in);
    sam_hdr_add_pg(hdr,"ngsbriggs","VN",NGSBRIGGS_VERSION,"CL",str_cli->s, NULL);
    assert(sam_hdr_write(out, hdr) >= 0);
    
    bam1_t *b = bam_init1();
        
    int ret;
    int ref_id=-1;
    
    while(((ret=sam_read1(in,hdr,b)))>0) {
      if(mapped_only!=0){
	if(b->core.flag&4)
	  continue;
      }
        
      if(se_only==1){
	if(b->core.flag&1)//if paired continue
	  continue;
      }
      //#endif
      if(b->core.flag>256)
	continue; //Remove possible duplicates
      
      // if mapq threshold is set
      if(mapq!=-1 && b->core.qual<mapq)
	continue;


      if(ref_id==-1||ref_id!=b->core.tid){
	ref_id=b->core.tid;
	fprintf(stderr,"\t-> Now at Chromosome: %s\n",hdr->target_name[ref_id]);
      }

      //then we simply write it to the output
      memset(reconstructed_ref,0,512);
      memset(myread,'N',512);
      memset(myrefe,'N',512);
      
      if (seq_ref != NULL){
	wrapper_with_ref(b,hdr,myread,myrefe,seq_ref);
      }else{
	reconstruct_ref_with_pos_hts(b,mypair,reconstructed_ref);
	wrapper(b,mypair.first->s,mypair.second,0,0,NULL,NULL,1,myread,myrefe);
      }
      
      if (len_limit <=0){
	len_limit = 512;
      };

      if (b->core.l_qseq>=30 && b->core.l_qseq<len_limit){
	for (int cycle=0;cycle<b->core.l_qseq;cycle++){
	  yourqual[cycle] = -1;
	}

	for (int cycle=0;cycle<b->core.l_qseq;cycle++){
	  refe_base = ref_to_char[(unsigned char)myrefe[cycle]];
	  read_base = ref_to_char[(unsigned char)myread[cycle]];
	  int dist5p=cycle;
	  //cout<<"flag "<<b->core.flag<<"\n";
	  if( bam_is_rev(b) ){
	    // cout<<"rev "<<"\t";
	    refe_base=com[(int)refe_base];
	    read_base=com[(int)read_base];
	    //dist5p=int(al.QueryBases.size())-1-i;
	    dist5p=int(b->core.l_qseq)-1-cycle;
	  }
	  yourread[dist5p] = read_base;
	  yourrefe[dist5p] = refe_base;
	  yourqual[dist5p] = bam_get_qual(b)[cycle];
	}
        
	
	double post_anc_prob1 = anc_prob(yourrefe, yourread, b->core.l_qseq, lambda, delta, delta_s, nv, yourqual, model ,eps, anc_mu, anc_si, mod_mu, mod_si, 0, len_limit, len_min,tol,l_check);
	double post_anc_prob2 = 0;
	
	if (isrecal==1) {
	  post_anc_prob2 = anc_prob(yourrefe, yourread, b->core.l_qseq, lambda, delta, delta_s, nv, yourqual, model ,eps, anc_mu, anc_si, mod_mu, mod_si, 1, len_limit, len_min,tol,l_check);
	}
	
	double post_pmd_prob = pmd_prob(yourrefe, yourread, b->core.l_qseq, lambda, delta, delta_s, nv, yourqual, model,tol,l_check);
	//cout << "length 0" << " " << b->core.l_qseq << "\n";

	//Bam output is the bam file orientation
	if (isrecal==1){
	  bam_aux_update_float(b,"AO",post_anc_prob1);
	  bam_aux_update_float(b,"AN",post_anc_prob2);
	}else{
	  bam_aux_update_float(b,"AN",post_anc_prob1);
	}
	bam_aux_update_float(b,"PD",post_pmd_prob);
	
	assert(sam_write1(out, hdr, b)>=0);
      }

    }
    
    if (ofname != NULL)
      assert(sam_close(out)==0);
    hts_opt_free((hts_opt *)dingding6->specific);
    free(dingding6);
    
    bam_destroy1(b);
    hts_opt_free((hts_opt *)dingding5->specific);
    free(dingding5);
    
    assert(sam_close(in)==0);
 
    return hdr;
}
