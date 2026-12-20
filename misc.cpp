#include <cstring>
#include <cstdlib>
#include <cstdio>
#include <cassert>
#include <cmath>
#include <ctime>
#include <vector>
#include <zlib.h>

#include <htslib/hts.h>
#include <htslib/sam.h>
#include <htslib/kstring.h>
#include <htslib/faidx.h>
#include <htslib/faidx.h>
#include <htslib/bgzf.h>

#include "profile.h"
#include "misc.h"

#define PI M_PI


double normal_cdf(double x) // Phi(-∞, x) aka N(x)
{
    return erfc(-x / sqrt(2))/2;
}

double normal_pdf(double x)
{
    return 1/sqrt(2*PI)*exp(-pow(x,2)/2);
}

double normal_pdf_grad(double x){
    return 1/sqrt(2*PI)*exp(-pow(x,2)/2)*(-x);
}

double normal_inc(double y, double x, double x_max, double x_min)
{
    if (y>=x){
        return (normal_cdf(y)-normal_cdf(x))/(normal_cdf(x_max)-normal_cdf(x_min));
    }else{
        return -1;
    }
}

double normal_inc_grad_mu(double y, double x, double x_max, double x_min, double mu, double sigma){
    if (y>=x){
        return ((normal_pdf(y)*(-1/sigma)-normal_pdf(x)*(-1/sigma))*(normal_cdf(x_max)-normal_cdf(x_min))-(normal_pdf(x_max)*(-1/sigma)-normal_pdf(x_min)*(-1/sigma))*(normal_cdf(y)-normal_cdf(x)))/pow(normal_cdf(x_max)-normal_cdf(x_min),2);
    }
    else{
        return -1;
    }
}


double normal_inc_grad_si(double y, double x, double x_max, double x_min,double mu, double sigma){
    if (y>=x){
        return ((normal_pdf(y)*(-y/sigma)-normal_pdf(x)*(-x/sigma))*(normal_cdf(x_max)-normal_cdf(x_min))-(normal_pdf(x_max)*(-x_max/sigma)-normal_pdf(x_min)*(-x_min/sigma))*(normal_cdf(y)-normal_cdf(x)))/pow(normal_cdf(x_max)-normal_cdf(x_min),2);
    }else{
        return -1;
    }
}

double normal_inc_hess_mu2(double y, double x, double x_max, double x_min,double mu, double sigma){
    if (y>=x){
        double D3 = 1/pow(sigma,2)*(normal_pdf_grad(y)-normal_pdf_grad(x))/(normal_cdf(x_max)-normal_cdf(x_min));
        double D2 = (-2/pow(sigma,2)*(normal_pdf(y)-normal_pdf(x))*(normal_pdf(x_max)-normal_pdf(x_min))-1/pow(sigma,2)*(normal_cdf(y)-normal_cdf(x))*(normal_pdf_grad(x_max)-normal_pdf_grad(x_min)))/pow(normal_cdf(x_max)-normal_cdf(x_min),2);
        double D1 = 2/pow(sigma,2)*(normal_cdf(y)-normal_cdf(x))*pow(normal_pdf(x_max)-normal_pdf(x_min),2)/pow(normal_cdf(x_max)-normal_cdf(x_min),3);
        return D3+D2+D1;
    }else{
        return -1;
    }
}

double normal_inc_hess_si2(double y, double x, double x_max, double x_min,double mu, double sigma){
    if (y>=x){
        double D3 = (normal_pdf_grad(y)*pow(y/sigma,2)-normal_pdf_grad(x)*pow(x/sigma,2)+normal_pdf(y)*2*y/pow(sigma,2)-normal_pdf(x)*2*x/pow(sigma,2))/(normal_cdf(x_max)-normal_cdf(x_min));
        double D2 = (-(normal_pdf_grad(x_max)*pow(x_max/sigma,2)-normal_pdf_grad(x_min)*pow(x_min/sigma,2)+normal_pdf(x_max)*2*x_max/pow(sigma,2)-normal_pdf(x_min)*2*x_min/pow(sigma,2))*(normal_cdf(y)-normal_cdf(x))-2*(normal_pdf(y)*y/sigma-normal_pdf(x)*x/sigma)*(normal_pdf(x_max)*x_max/sigma-normal_pdf(x_min)*x_min/sigma))/pow(normal_cdf(x_max)-normal_cdf(x_min),2);
        double D1 = 2*pow(normal_pdf(x_max)*x_max/sigma-normal_pdf(x_min)*x_min/sigma,2)*(normal_cdf(y)-normal_cdf(x))/pow(normal_cdf(x_max)-normal_cdf(x_min),3);
        return D3+D2+D1;
    }else{
        return -1;
    }
}

double normal_inc_hess_mu_si(double y, double x, double x_max, double x_min,double mu, double sigma){
    if (y>=x){
        double D3 = (1/pow(sigma,2)*(normal_pdf(y)-normal_pdf(x))+(normal_pdf_grad(y)*y/pow(sigma,2)-normal_pdf_grad(x)*x/pow(sigma,2)))/(normal_cdf(x_max)-normal_cdf(x_min));
        double D2 = (-1/pow(sigma,2)*(normal_cdf(y)-normal_cdf(x))*(normal_pdf(x_max)-normal_pdf(x_min))-(normal_pdf(y)*y/pow(sigma,2)-normal_pdf(x)*x/pow(sigma,2))*(normal_pdf(x_max)-normal_pdf(x_min))-(normal_cdf(y)-normal_cdf(x))*(normal_pdf_grad(x_max)*x_max/pow(sigma,2)-normal_pdf_grad(x_min)*x_min/pow(sigma,2))-(normal_pdf(y)-normal_pdf(x))*(normal_pdf(x_max)*x_max/pow(sigma,2)-normal_pdf(x_min)*x_min/pow(sigma,2)))/pow(normal_cdf(x_max)-normal_cdf(x_min),2);
        double D1 = 2*(normal_cdf(y)-normal_cdf(x))*(normal_pdf(x_max)-normal_pdf(x_min))*(normal_pdf(x_max)*x_max/pow(sigma,2)-normal_pdf(x_min)*x_min/pow(sigma,2))/pow(normal_cdf(x_max)-normal_cdf(x_min),3);
        return D3+D2+D1;
    }else{
        return -1;
    }
}

//Bin the lengths to speed up the inference
void frag_array_bin(int number, int &bin_num, int*& length, double *& freq, double*& bin_length, double*& bin_freq){
    if((bin_num >= number) || (bin_num)<=0){
        // Can be further optimized, imagin the distribution is not increasing by 1 each time.
        bin_num = number;
        for(int j=0;j<bin_num;j++){
            bin_length[j] = (double)length[j];
            bin_freq[j] = freq[j];
        }
    }else{
        double d = (double)number/(double)bin_num;
        double i, f;
        bin_length[0] = length[0]-0.5;
        bin_freq[0] = freq[0];
        int k = 0;
        for(int j=1; j<bin_num; j++){
            f = modf(j*d, &i);
            bin_length[j] = length[(int)i-1]+0.5+f;
            for (int l=k+1;l<(int)i;l++){
                bin_freq[j-1] += freq[l];
            }
            double f1=bin_length[j]-round(bin_length[j])+0.5;
            bin_freq[j-1] += f1*freq[(int)i];
            bin_freq[j] += (1-f1)*freq[(int)i];
            k = (int)i;
            bin_length[j-1] = (bin_length[j-1]+bin_length[j])/2;
        }
        for (int l=k+1;l<number;l++){
            bin_freq[bin_num-1] += freq[l];
        }
        bin_length[bin_num-1] = (bin_length[bin_num-1]+length[number-1]+0.5)/2;
    }
}

// Can deal with both counts and freqs.
void frag_array_reader(int len_limit, int& number, int*& length, double *& freq, const char* filename,int strlens){
    int n = 0;
    int m = 0;
    double sumf = 0;
    gzFile gz = Z_NULL;
    std::vector<char> bufv(strlens);
    char *buf = bufv.data();
    
    gz = gzopen(filename, "r");
    if(gz==Z_NULL){
        fprintf(stderr,"[ngsbriggs] could not open the length file %s\n",filename);
        exit(1);
    }
    if (len_limit>0){
        while(gzgets(gz,buf,strlens)){
            length[n] = atoi(strtok(buf,"\n\t "));
            freq[n] = atof(strtok(NULL,"\n\t "));
            //std::std::cout << "length "<< length[n] << " FASERQ " << freq[n] << std::endl;
            if(length[n] < len_limit){
                m = n;
                sumf += freq[n];
            }
            n++;
        }
        m++;
        gzclose(gz);
        number = m;
    }else{
        while(gzgets(gz,buf,strlens)){
            length[n] = atoi(strtok(buf,"\n\t "));
            freq[n] = atof(strtok(NULL,"\n\t "));
            sumf += freq[n];
            n++;
        }
        gzclose(gz);
        number = n;
    }
    for(int i=0;i<number;i++){
        freq[i] = freq[i]/sumf;
    }
}

//Reads the mismatch table (the format written by --write-table): an optional header line
//starting with "Dir.", then ncycle rows for the 5' end and ncycle rows for the 3' end, each
//"5'|3' position" followed by the 16 counts AA..TT (more columns are ignored).
//Row k of the 5' rows goes to table[k+1], row k of the 3' rows to table[k+ncycle+1].
void parse_table_data(const char* filename,double** table,int strlens,int ncycle){
    gzFile gz = gzopen(filename, "r");
    if(gz==Z_NULL){
        fprintf(stderr,"[ngsbriggs] could not open the mismatch table %s\n",filename);
        exit(1);
    }
    std::vector<char> bufv(strlens);
    char *buf = bufv.data();
    int n5 = 0, n3 = 0, lineno = 0;
    while(gzgets(gz,buf,strlens)){
        lineno++;
        char *dir = strtok(buf,"\t\n\r ");
        if(dir==NULL || strcmp(dir,"Dir.")==0)
            continue;
        int is5 = strcmp(dir,"5'")==0;
        if(!is5 && strcmp(dir,"3'")!=0){
            fprintf(stderr,"[ngsbriggs] %s line %d: expected a row starting with 5' or 3', got '%s'\n",filename,lineno,dir);
            exit(1);
        }
        int &nrow = is5 ? n5 : n3;
        if(nrow==ncycle){
            fprintf(stderr,"[ngsbriggs] %s line %d: more than %d rows for the %s end\n",filename,lineno,ncycle,dir);
            exit(1);
        }
        double *row = table[1 + nrow + (is5 ? 0 : ncycle)];
        if(strtok(NULL,"\t\n\r ")==NULL){
            fprintf(stderr,"[ngsbriggs] %s line %d: no position column\n",filename,lineno);
            exit(1);
        }
        for (int j=0;j<16;j++){
            char *tok = strtok(NULL,"\t\n\r ");
            char *end = NULL;
            if(tok!=NULL)
                row[j+2] = strtod(tok,&end);
            if(tok==NULL || end==tok){
                fprintf(stderr,"[ngsbriggs] %s line %d: expected 16 counts after the position\n",filename,lineno);
                exit(1);
            }
        }
        nrow++;
    }
    gzclose(gz);
    if(n5!=ncycle || n3!=ncycle){
        fprintf(stderr,"[ngsbriggs] %s: expected %d rows for each end, found %d for 5' and %d for 3'\n",filename,ncycle,n5,n3);
        exit(1);
    }
}

int tab_reader(char *tabname,int strlens,double** mm5p, double **mm3p,int ncycle){
    int numpos = ncycle*2+1;
    int numcolumn = 16 + 4;
    double ** table = (double **) malloc(numpos*(sizeof(double *))); /*I allocate memory here.  If this function is called many times it may be better to move the memmory allocation out of this function*/
    for (int i=0; i<numpos; i++){
        table[i]=(double *) malloc(numcolumn*(sizeof(double)));
    }
    
    
    if(tabname){
        //parse_table_data(tabname, table);
      parse_table_data(tabname,table,strlens,ncycle);
        fprintf(stderr,"The tab file %s has been inputted successfully \t %d\n",tabname,ncycle);
    }
    
    for (int i=0; i<ncycle; i++){
        for (int j=0; j<16;j++){
            mm5p[i][j] = table[i+1][j+2];
            mm3p[i][j] = table[i+ncycle+1][j+2];
        }
    }
    for (int i = 0; i < 2*ncycle+1; i++){
        free(table[i]);
    }
    free(table);
    return 0;
}


int bam_reader(char *fname,faidx_t * seq_ref, int len_limit, int &len_min,int *frag_len, double *frag_freq,int &number,double **mm5p,double **mm3p,int ncycle){
    char *ref_name = NULL;
    clock_t t=clock();
    time_t t2=time(NULL);
    
    int mapq =-1;
    int mapped_only = 0;
    int se_only = 1;
    
    if(fname){
        fprintf(stderr,"The bam file %s has been inputted successfully\n",fname);
        if (seq_ref!=NULL){
            fprintf(stderr, "Reference is provided!\n");
        }else{
            fprintf(stderr, "Reference is not provided, and it will be reconstructed according to the MD tags!\n");
        }
        parse_sequencing_data(ref_name,fname,mapped_only,se_only,mapq,seq_ref,len_limit,len_min,frag_len,frag_freq,number,mm5p,mm3p, ncycle);
    }
    
    fprintf(stderr,
            "\n"
            "\t[ALL done] cpu-time used =  %.2f sec\n"
            "\t[ALL done] walltime used =  %.2f sec\n"
            ,(float)(clock() - t) / CLOCKS_PER_SEC, (float)(time(NULL) - t2));
    return 0;
}


void calc_deam_rate_b(double lambda, double delta, double delta_s, double nu, int len_limit,double **deam_rate_ct,double **deam_rate_ga,int ncycle){
    for(int n=0; n<ncycle; n++){
        //    int n = 0;
        for(int L=30; L<len_limit; L++){
            //double f = freqLEN[i];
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
            deam_rate_ct[L-30][n] = (p3_l*delta+p4_l*delta_s);
            deam_rate_ga[L-30][n] = (p1_r*delta+p2_r*delta_s);
            deam_rate_ct[L-30][30-1-n] = (p3_r*delta);
            deam_rate_ga[L-30][30-1-n] = (p1_l*delta);
        }
    }
}

void calc_deam_rate_nb(double lambda, double delta, double delta_s, double nu, int len_limit,double **deam_rate_ct,double **deam_rate_ga,int ncycle){
    for(int n=0; n<ncycle; n++){
        //double freqCT1 = 0;
        //double freqGA1 = 0;
        //double freqCT2 = 0;
        //double freqGA2 = 0;
        for(int L=30; L<len_limit; L++){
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
            deam_rate_ct[L-30][n] = ((p1_r+p3_l)/2*delta+(p2_r+p4_l)/2*delta_s); //Lateral increments 1 for C to T (5') and G to A (3')
            deam_rate_ct[L-30][30-n-1] = (p1_l+p3_r)/2*delta; //Lateral increments 2 for C to T (3') and G to A (5')
            deam_rate_ga[L-30][n] = deam_rate_ct[L-30][n];
            deam_rate_ga[L-30][30-n-1] = deam_rate_ct[L-30][30-n-1];
    
        }

    }
}


//QUALITY CONTROL and LENGTH DISTRIBUTION
void parse_sequencing_data(char *ref_name,char *fname, int mapped_only,int se_only,int mapq, faidx_t *seq_ref,int len_limit, int & len_min,int *frag_len, double *frag_freq,int &number,double** mm5p, double **mm3p,int ncycle){
  //    fprintf(stderr,"mapped_only: %d\n",mapped_only);
    htsFormat *dingding3 =(htsFormat*) calloc(1,sizeof(htsFormat));

    char reconstructed_ref[512];
    char myread[512];
    char myrefe[512];
    std::pair< kstring_t*, std::vector<int> >  mypair;
    kstring_t *kstr =new kstring_t;
    kstr->l=kstr->m=0;
    kstr->s=NULL;
    mypair.first = kstr;
    samFile *in=NULL;
    char refe_base;
    char read_base;
    
    //code below only relevant if using cram files
    if(ref_name){
        char *ref =(char*) malloc(10 + strlen(ref_name) + 1);
        snprintf(ref,10 + strlen(ref_name) + 1, "reference=%s", ref_name);
        hts_opt_add((hts_opt **)&dingding3->specific,ref);
        free(ref);
    }
    if(strstr(fname,".cram")!=NULL && ref_name==NULL){
        fprintf(stderr,"\t-> cram file requires reference with -T FILE.fa \n");
        exit(0);
    }
    
    if((in=sam_open_format(fname,"r",dingding3))==NULL ){
        fprintf(stderr,"[%s] nonexistant file: %s\n",__FUNCTION__,fname);
        exit(0);
    }
    
    
    bam_hdr_t  *hdr = sam_hdr_read(in);
    
    bam1_t *b = bam_init1();
    
    int ret;

    unsigned char * indref = NULL;
    double frag_len_count[512];
    for (int j=0;j<512;j++){
        frag_len_count[j] = 0.0;
    }
    double num = 0.0;
    len_min = 512;
    while(((ret=sam_read1(in,hdr,b)))>0) {
        //if -m was used, discard unmapped reads
        if(mapped_only!=0){
            if(b->core.flag&4)
                continue;
        }
        
        //default -a 1
        //only use single end reads
        //which is either single end or collapsed reads
        //#if 0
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

        //then we simply write it to the output
        memset(reconstructed_ref,0,512);
        memset(myread,'N',512);
        memset(myrefe,'N',512);
        
        if (seq_ref != NULL){
            //If reference is provided, calculate the reference based on the reference, the positions, the read and the CIGAR
            wrapper_with_ref(b,hdr,myread,myrefe,seq_ref);
        }else{
            //If reference is not provided, calculate the reference based on the MD tag and the read
            reconstruct_ref_with_pos_hts(b,mypair,reconstructed_ref);
            wrapper(b,mypair.first->s,mypair.second,0,0,NULL,NULL,1,myread,myrefe);
        }
        //      for(int i=0;i<b->core.l_qseq;i++){
        //          std::cout<<myread[i];
        //      }
        //      std::cout<<"\n";
        int temp = 0;
        if (len_limit <=0){
            len_limit = 512;
        };
        // If the fragment length is within the interval [30,len_limit)
        if (b->core.l_qseq>=30 && b->core.l_qseq<len_limit){
            len_min = (b->core.l_qseq > len_min ? len_min : b->core.l_qseq);
            //Using the global length distribution to mimic the local distribution, and this might lead to some biases and can be fixed by counting the length distribution cycle position wisely, but I am lazy for now.
            frag_len_count[b->core.l_qseq] = frag_len_count[b->core.l_qseq] + 1.00;
            num = num + 1.00;
            
            
            for (int cycle=0;cycle<b->core.l_qseq;cycle++){
                refe_base = ref_to_char[(unsigned char)myrefe[cycle]];
                read_base = ref_to_char[(unsigned char)myread[cycle]];
                //std::cout << max_site << "\n";
                //if (pos<max_site){
                //   std::cout<<pos<<" "<<max_site<<"\n";
                //}
                
		if(refe_base!=4 && read_base!=4 ){
                    int dist5p=cycle;
                    int dist3p=b->core.l_qseq-1-cycle;
                    if( bam_is_rev(b) ){
                        // std::cout<<"rev "<<"\t";
                        refe_base=com[(int)refe_base];
                        read_base=com[(int)read_base];
                        //dist5p=int(al.QueryBases.size())-1-i;
                        dist5p=int(b->core.l_qseq)-1-cycle;
                        dist3p=cycle;
                    }
                    if(dist5p<ncycle)
                        mm5p[dist5p][(int)to_index[(int)refe_base][(int)read_base]] += 1.00;
                    if(dist3p<ncycle)
                        mm3p[dist3p][(int)to_index[(int)refe_base][(int)read_base]] += 1.00;
                    temp = temp + 1;
                }
            }
        }
    }
    int l0 = 0;
    while (frag_len_count[l0] == 0){
        l0++;
    }
    int l1 = 512-1;
    while (frag_len_count[l1] == 0){
        l1--;
    }
    
    int k = 0;
    for (int l2 = l0; l2<=l1; l2++){
        frag_len[k] = l2;
        frag_freq[k] = frag_len_count[l2]/num;
        k = k+1;
    }
    number = k;
    
    if (indref!=NULL){
        free(indref);
    }
   
    bam_destroy1(b);
    hts_opt_free((hts_opt *)dingding3->specific);
    free(dingding3);
    sam_hdr_destroy(hdr);
    sam_close(in);
}


//B = -inverse(A) for a 4x4 matrix, by cofactor expansion (as Eigen does for 4x4).
//A singular A gives inf/nan entries, as with Eigen.
void neg_inv4x4(const double A[4][4], double B[4][4]){
  const double *m = &A[0][0];
  double inv[16];
  inv[0]  =  m[5]*m[10]*m[15] - m[5]*m[11]*m[14] - m[9]*m[6]*m[15] + m[9]*m[7]*m[14] + m[13]*m[6]*m[11] - m[13]*m[7]*m[10];
  inv[4]  = -m[4]*m[10]*m[15] + m[4]*m[11]*m[14] + m[8]*m[6]*m[15] - m[8]*m[7]*m[14] - m[12]*m[6]*m[11] + m[12]*m[7]*m[10];
  inv[8]  =  m[4]*m[9]*m[15]  - m[4]*m[11]*m[13] - m[8]*m[5]*m[15] + m[8]*m[7]*m[13] + m[12]*m[5]*m[11] - m[12]*m[7]*m[9];
  inv[12] = -m[4]*m[9]*m[14]  + m[4]*m[10]*m[13] + m[8]*m[5]*m[14] - m[8]*m[6]*m[13] - m[12]*m[5]*m[10] + m[12]*m[6]*m[9];
  inv[1]  = -m[1]*m[10]*m[15] + m[1]*m[11]*m[14] + m[9]*m[2]*m[15] - m[9]*m[3]*m[14] - m[13]*m[2]*m[11] + m[13]*m[3]*m[10];
  inv[5]  =  m[0]*m[10]*m[15] - m[0]*m[11]*m[14] - m[8]*m[2]*m[15] + m[8]*m[3]*m[14] + m[12]*m[2]*m[11] - m[12]*m[3]*m[10];
  inv[9]  = -m[0]*m[9]*m[15]  + m[0]*m[11]*m[13] + m[8]*m[1]*m[15] - m[8]*m[3]*m[13] - m[12]*m[1]*m[11] + m[12]*m[3]*m[9];
  inv[13] =  m[0]*m[9]*m[14]  - m[0]*m[10]*m[13] - m[8]*m[1]*m[14] + m[8]*m[2]*m[13] + m[12]*m[1]*m[10] - m[12]*m[2]*m[9];
  inv[2]  =  m[1]*m[6]*m[15]  - m[1]*m[7]*m[14]  - m[5]*m[2]*m[15] + m[5]*m[3]*m[14] + m[13]*m[2]*m[7]  - m[13]*m[3]*m[6];
  inv[6]  = -m[0]*m[6]*m[15]  + m[0]*m[7]*m[14]  + m[4]*m[2]*m[15] - m[4]*m[3]*m[14] - m[12]*m[2]*m[7]  + m[12]*m[3]*m[6];
  inv[10] =  m[0]*m[5]*m[15]  - m[0]*m[7]*m[13]  - m[4]*m[1]*m[15] + m[4]*m[3]*m[13] + m[12]*m[1]*m[7]  - m[12]*m[3]*m[5];
  inv[14] = -m[0]*m[5]*m[14]  + m[0]*m[6]*m[13]  + m[4]*m[1]*m[14] - m[4]*m[2]*m[13] - m[12]*m[1]*m[6]  + m[12]*m[2]*m[5];
  inv[3]  = -m[1]*m[6]*m[11]  + m[1]*m[7]*m[10]  + m[5]*m[2]*m[11] - m[5]*m[3]*m[10] - m[9]*m[2]*m[7]   + m[9]*m[3]*m[6];
  inv[7]  =  m[0]*m[6]*m[11]  - m[0]*m[7]*m[10]  - m[4]*m[2]*m[11] + m[4]*m[3]*m[10] + m[8]*m[2]*m[7]   - m[8]*m[3]*m[6];
  inv[11] = -m[0]*m[5]*m[11]  + m[0]*m[7]*m[9]   + m[4]*m[1]*m[11] - m[4]*m[3]*m[9]  - m[8]*m[1]*m[7]   + m[8]*m[3]*m[5];
  inv[15] =  m[0]*m[5]*m[10]  - m[0]*m[6]*m[9]   - m[4]*m[1]*m[10] + m[4]*m[2]*m[9]  + m[8]*m[1]*m[6]   - m[8]*m[2]*m[5];
  double det = m[0]*inv[0] + m[1]*inv[4] + m[2]*inv[8] + m[3]*inv[12];
  for(int i=0;i<4;i++)
    for(int j=0;j<4;j++)
      B[i][j] = -inv[i*4+j]/det;
}
