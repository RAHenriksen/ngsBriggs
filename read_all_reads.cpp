//see header for description

#include <cassert>

#include "likelihood.h"
#include "read_all_reads.h"
#include "profile.h"
//#include "misc.h"


double **read_all_reads(samFile *in,sam_hdr_t *hdr,faidx_t *seq_ref,int len_limit,double lambda,double delta,double delta_s,double nv,double tol,int &ndim, int model,int l_check){
 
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
    char refe_base, read_base;
    if (len_limit <=0){
      len_limit = 512;
    };
    std::vector<double> vec;
    bam1_t *b = bam_init1();
    while(sam_read1(in,hdr,b)>=0) {
      memset(reconstructed_ref,0,512);
      memset(myread,'N',512);
      memset(myrefe,'N',512);
      memset(yourread,'N',512);
      memset(yourrefe,'N',512);
      for (int cycle=0;cycle<b->core.l_qseq;cycle++)
	yourqual[cycle] = 254;
      
      if (seq_ref != NULL){
	wrapper_with_ref(b,hdr,myread,myrefe,seq_ref);
      }else{
	reconstruct_ref_with_pos_hts(b,mypair,reconstructed_ref);
	wrapper(b,mypair.first->s,mypair.second,0,0,NULL,NULL,1,myread,myrefe);
      }
      
      if (b->core.l_qseq<30 || b->core.l_qseq>=len_limit){
	//	fprintf(stderr,"SKIPPING\n");
	continue;
      }
      
      for (int cycle=0;cycle<b->core.l_qseq;cycle++){
	refe_base = ref_to_char[(unsigned char)myrefe[cycle]];
	read_base = ref_to_char[(unsigned char)myread[cycle]];
	if(0&&cycle<8){
	  fprintf(stderr,"raw %c %c raw2 %c %c int %d %d\n",myrefe[cycle],myread[cycle],refe_base,read_base ,(int)refe_base,(int)read_base );
	}
        
	//if(refe_base!=4 && read_base!=4) {
	int dist5p=cycle;
	if( bam_is_rev(b) ){
	  //	    fprintf(stderr,"comp:\n");
	  refe_base=com[(int)refe_base];
	  read_base=com[(int)read_base];
	  dist5p=int(b->core.l_qseq)-1-cycle;
	}
	yourread[dist5p] = read_base;
	yourrefe[dist5p] = refe_base;
	yourqual[dist5p] =(unsigned int) bam_get_qual(b)[cycle];
	//	  fprintf(stderr,"yourqual: %d \n",(int)yourqual[dist5p]);
	if(0&&cycle<8)
	  fprintf(stderr,"rrr: %d %d \n",yourread[dist5p] ,yourrefe[dist5p]);
	//}
      }
      double l_err = error_lik(yourrefe, yourread, b->core.l_qseq, yourqual,l_check);
      double l_anc = pmd_lik_b(yourrefe, yourread, b->core.l_qseq, lambda, delta, delta_s, nv, yourqual,tol,l_check);
      //  fprintf(stderr,"pmdlik_b: %f nb: %f model: %d\n",pmd_lik_b(yourrefe, yourread, b->core.l_qseq, lambda, delta, delta_s, nv, yourqual,tol),pmd_lik_nb(yourrefe, yourread, b->core.l_qseq, lambda, delta, delta_s, nv, yourqual,tol),model);

      if(model==1)
	l_anc = 0.5*l_anc + 0.5*pmd_lik_nb(yourrefe, yourread, b->core.l_qseq, lambda, delta, delta_s, nv, yourqual,tol,l_check);
      //   fprintf(stderr,"lanc: %f\n",l_anc);exit(0);
      vec.push_back(l_err);
      vec.push_back(l_anc);
      vec.push_back(b->core.l_qseq);
    }
    bam_destroy1(b);
    fprintf(stderr,"[%s] vec.size(): %lu\n",__FUNCTION__,vec.size());
    assert((vec.size() % 3)==0);//should be divisible by 3
    double **ret = new double*[3];
    ret[0] = new double[vec.size()/3];
    ret[1] = new double[vec.size()/3];
    ret[2] = new double[vec.size()/3];
    int at =0;
    for(size_t i=0;i<vec.size();i+=3){
      ret[0][at] = vec[i];//l_err
      ret[1][at] = vec[i+1];//l_anc
      ret[2][at++] = vec[i+2];//l_anc
    }
    ndim = vec.size()/3;
    return ret;
}


