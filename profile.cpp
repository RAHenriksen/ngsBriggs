#include <vector>
#include <cstring>
#include <ctype.h>
#include <utility>
#include <htslib/sam.h>
#include <htslib/hts.h>
#include <htslib/bgzf.h>
#include <htslib/kstring.h>
#include <cstdlib>
#include <cmath>
#include <cassert>
#include "profile.h"

void wrapper(const bam1_t *b,const char * reconstructed_reference,const std::vector<int> &  reconstructed_reference_pos,const int & min_qual_base, int max_length,float **mm5p,float **mm3p,float incval,char myread[512],char myref[512]){
  const char *alphabet_htslib = "NACNGNNNTNNNNNNN";
  char refe_base;
  char read_base;
  int  qual_base;
  
    int i;

    int j=0;
    for(i=0;i<int(b->core.l_qseq);i++,j++){
 //     fprintf(stderr,"[%s] i:%d\n",__FUNCTION__,i);
    refe_base=toupper(reconstructed_reference[j]);
    read_base=toupper( alphabet_htslib[ bam_seqi(bam_get_seq(b),i) ] ); //b->core.l_qseq[i]);

    qual_base=int(bam_get_qual(b)[i]);
  
    if( refe_base == 'S'){ //don't care about soft clipped or indels
        j--;
        continue;
    }
    
    if( refe_base == 'I'){ //don't care about soft clipped or indels
      //i--;
      continue;
    }

    if(refe_base == 'D'){//deletion
        //j++;
        i--;
        continue;
    }

    if(qual_base < min_qual_base)
        continue;
    
    if(refe_base == 'M'){//match
        refe_base =  read_base;
    }

    //    refe_base = ref_to_char[refe_base];
    //read_base = ref_to_char[read_base];
//    fprintf(stderr,"[%d] en: %c to: %c\n",i,refe_base,read_base);
    myread[i] = read_base;
    myref[i] = refe_base;
    }
}


//A=0,C=1,G=2,T=3
const char ref_to_char[256] = {
    0,1,2,3,4,4,4,4,4,4,4,4,4,4,4,4,//15
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,//31
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,//47
    0,1,2,3,4,4,4,4,4,4,4,4,4,4,4,4,//63
    4,0,4,1,4,4,4,2,4,4,4,4,4,4,4,4,//79
    4,4,4,4,3,4,4,4,4,4,4,4,4,4,4,4,//95
    4,0,4,1,4,4,4,2,4,4,4,4,4,4,4,4,//111
    4,4,4,4,3,4,4,4,4,4,4,4,4,4,4,4,//127
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,//143
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,//159
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,//175
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,//191
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,//207
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,//223
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,//239
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4//255
};

const char to_index[4][4]={
  {0,1,2,3},
  {4,5,6,7},
  {8,9,10,11},
  {12,13,14,15}
};

//a->t,c->g,g->c,t->a
const char com[5] = {3,2,1,0,4};

typedef struct{
    char bp;
    int offset;
} md_field;

static const char DUMMY_CHAR='#';

void md_string_to_vector(const uint8_t *md,std::vector<md_field> &to_return){
  const char *md_field_to_parse =(const char*) md+1;
  to_return.clear();
    int i=0;
    // int addToOffset=0;
    md_field toadd;

    toadd.offset=0;
    toadd.bp='N';

    while(strlen(md_field_to_parse) != (size_t)i){
	if(isdigit(md_field_to_parse[i])){
	    toadd.offset=toadd.offset*10+md_field_to_parse[i]-'0';
	}else{
	    //deletions in read (insertion in reference)
	    if(md_field_to_parse[i] == '^'){
		if(toadd.offset != 0){
		    toadd.bp=DUMMY_CHAR;
		    to_return.push_back(toadd);
		    toadd.offset=0;
		    toadd.bp='N';
		}

		i++;
		md_field toadd2;
		toadd2.offset=0;
		toadd2.bp='^';
		while(isalpha(md_field_to_parse[i])){
		    i++;
		    toadd2.offset++;
		}
		to_return.push_back(toadd2);
		i--;
	    }else{
		toadd.bp=md_field_to_parse[i];
		to_return.push_back(toadd);

		toadd.offset=0;
		toadd.bp='N';
	    }

	}
	i++;
    }
}

void  reconstruct_ref_with_pos_hts(const bam1_t   * b,std::pair< kstring_t *, std::vector<int> > &pp,char *reconstructed_temp){
  
  pp.first->l = 0;
  pp.second.clear();

  std::vector<md_field> parsed_md;
    //skip unmapped
    if( ((b)->core.flag&BAM_FUNMAP) != 0 ){
      fprintf(stderr,"The function reconstructRefWithPosOnReadHTS()  cannot be called for unmapped reads\n");
      exit(1);
    }
    
    uint8_t *mdptr = bam_aux_get(b, "MD");
    //    fprintf(stderr,"%s\n",bam_get_qname(b));
    if(mdptr==NULL){
      fprintf(stderr,"ReconsReferenceHTSLIB: Cannot get MD tag from:%s ",bam_get_qname(b));
      exit(1);
    }
    
    int32_t   n_cigar_op = b->core.n_cigar;
    uint32_t *cigar      = bam_get_cigar(b);

    int at =0;
    for(int32_t i = 0; i < n_cigar_op; i++){
	char opchr = bam_cigar_opchr(cigar[i]);
        int32_t oplen = bam_cigar_oplen(cigar[i]);
	memset(reconstructed_temp+at,opchr,oplen);
	at += oplen;
    }
    
    //get a vector representation of the MD field	
    md_string_to_vector(mdptr,parsed_md);
#if 0
    for(int i=0;i<parsed_md.size();i++)
      fprintf(stderr,"\t-> %d) %c %d\n",i,parsed_md[i].bp,parsed_md[i].offset);
#endif
        
    //int initial_position_control=al->Position;
    int initial_position_control=b->core.pos;

    //combine the CIGAR and MD into one single string
    int md_vector_index=0;

    for(unsigned int i=0;i<strlen(reconstructed_temp);i++){
	if(reconstructed_temp[i] == 'M' ) { //only look at matches and indels	    
		
	  if(md_vector_index < (int)parsed_md.size() ){ //still have mismatches

		if(parsed_md[md_vector_index].offset == 0){ //we have reached a mismatch				

		    if(parsed_md[md_vector_index].bp == DUMMY_CHAR){ //no char to add, need to backtrack on the CIGAR
			i--;
		    }else{
		      kputc(parsed_md[md_vector_index].bp,pp.first);
		      pp.second.push_back(initial_position_control++);
		    }
		    md_vector_index++;
		}else{ //wait until we reach a mismatch
		  kputc(reconstructed_temp[i],pp.first);
		  parsed_md[md_vector_index].offset--;
		  pp.second.push_back(initial_position_control++);
		}

		while( (md_vector_index<(int)parsed_md.size()) && (parsed_md[md_vector_index].bp == '^' ) ){ 
		    initial_position_control+=parsed_md[md_vector_index].offset;
		    md_vector_index++;
		}
		    
	    }else{
	      kputc(reconstructed_temp[i],pp.first);
	      pp.second.push_back(initial_position_control++);
	    }
	}else{
	    if(reconstructed_temp[i] == 'S' || reconstructed_temp[i] == 'I'){ //soft clipped bases and indels
	      kputc(reconstructed_temp[i],pp.first);
	      pp.second.push_back(initial_position_control);
	    }
	}
    }

    if(strlen(pp.first->s) != (size_t)b->core.l_qseq){
      fprintf(stderr,"Could not recreate the sequence for read: %s pp.first->s: %s strlen():%lu\n",bam_get_qname(b),pp.first->s,strlen(pp.first->s));
      exit(1);
    }

    if(pp.second.size() != strlen(pp.first->s)){
      fprintf(stderr,"Could not determine the positions for the read: %s\n",bam_get_qname(b));
	exit(1);
    }
}


std::map<int, bdamage_data> load_bdamage_full(const char* fname,int &printlength){
  //  fprintf(stderr,"./metadamage print file.bdamage.gz [-names file.gz -bam file.bam]\n");
  const char *infile = fname;
  //  fprintf(stderr,"infile: %s howmany: %d \n",infile,howmany);
  
  BGZF *bgfp = NULL;

  if(((bgfp = bgzf_open(infile, "r")))== NULL){
    fprintf(stderr,"Could not open input BAM file: %s\n",infile);
    exit(0);
  }

  std::map<int,bdamage_data> retmap;
  printlength =0;
  assert(sizeof(int)==bgzf_read(bgfp,&printlength,sizeof(int)));

  int ref_nreads[2];
 
  while(1){
    int nread=bgzf_read(bgfp,ref_nreads,2*sizeof(int));
    if(nread==0)
      break;
    assert(nread==2*sizeof(int));
    bdamage_data md;
    
    md.fw_d = new double[16*printlength];
    md.bw_d = new double[16*printlength];
    md.nreads = ref_nreads[1];

    float tmp[16];
    for(int i=0;i<printlength;i++){
      assert(16*sizeof(float)==bgzf_read(bgfp,tmp,sizeof(float)*16));
      for(int ii=0;ii<16;ii++)
	md.fw_d[i*16+ii] = tmp[ii];
    }
  
    for(int i=0;i<printlength;i++){
      assert(16*sizeof(float)==bgzf_read(bgfp,tmp,sizeof(float)*16));
      for(int ii=0;ii<16;ii++)
	md.bw_d[i*16+ii] = tmp[ii];
    }
    retmap[ref_nreads[0]] = md;
  }

  if(bgfp)
    bgzf_close(bgfp);
  fprintf(stderr,"\t-> Done loading binary bdamage.gz file. It contains: %lu\n",retmap.size());
#if 0
  for(std::map<int,mydata>::iterator it = retmap.begin();it!=retmap.end();it++)
    fprintf(stderr,"it->second:%p\n",it->second);
#endif
  return retmap;
}


void wrapper_with_ref(const bam1_t   * b,const bam_hdr_t  *hdr, char myread[512], char myref[512],faidx_t *seq_ref){
    const char *alphabet_htslib = "NACNGNNNTNNNNNNN";
    char reconstructed_temp[512];
    memset(reconstructed_temp,0,512);
    
    //skip unmapped
    if( ((b)->core.flag&BAM_FUNMAP) != 0 ){
        fprintf(stderr,"The function reconstructRefWithPosOnReadHTS() cannot be called for unmapped reads\n");
        exit(1);
    }
    
    int32_t   n_cigar_op = b->core.n_cigar;
    uint32_t *cigar      = bam_get_cigar(b);
    
    //std::cout<<"Hello "<<n_cigar_op<<"\n";
    int at =0;
    for(int32_t i = 0; i < n_cigar_op; i++){
        char opchr = bam_cigar_opchr(cigar[i]);
        int32_t oplen = bam_cigar_oplen(cigar[i]);
        //std::cout<<opchr<<" "<< oplen <<"\n";
        memset(reconstructed_temp+at,opchr,oplen);
        at += oplen;
    }
    //std::cout<<"\n";
    int initial_position_control=b->core.pos;
    
    for (int k=0;k<b->core.l_qseq;k++){
        myread[k] = toupper(alphabet_htslib[ bam_seqi(bam_get_seq(b),k) ]);
    }
    
    //combine the CIGAR and REF to reconstruct both Read and REF
    unsigned int i = 0;
    unsigned int j = 0;
    int start = initial_position_control;
    int end = start-1;
    while (i<strlen(reconstructed_temp)){
        while (reconstructed_temp[i] == 'M' ){
            i++;
            end++;
        }
        int chr_len = faidx_seq_len(seq_ref,hdr->target_name[b->core.tid]);
        char* data = faidx_fetch_seq(seq_ref, hdr->target_name[b->core.tid], start, end, &chr_len);
        for (int k=0;k<end-start+1;k++){
            myref[j] = toupper(data[k]);
            j++;
        }
        free(data);
        //        i++;
        start = end+1;
        end = start-1;
        while (reconstructed_temp[i] == 'D' ){
            i++;
            end++;
        }
        //        i++;
        start = end+1;
        end = start-1;
        while(reconstructed_temp[i] == 'S' || reconstructed_temp[i] == 'I'){
            i=i+1;
            //            Ns have already been added.
            //            myref[j] = 'N';
            myread[j] = 'N';
            j++;
        }
    }
}
