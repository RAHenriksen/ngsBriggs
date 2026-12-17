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

void wrapper(const bam1_t *b,const char * reconstructedReference,const std::vector<int> &  reconstructedReferencePos,const int & minQualBase, int MAXLENGTH,float **mm5p,float **mm3p,float incval,char myread[512],char myref[512]){
  const char *alphabetHTSLIB = "NACNGNNNTNNNNNNN";
  char refeBase;
  char readBase;
  int  qualBase;
  
    int i;

    int j=0;
    for(i=0;i<int(b->core.l_qseq);i++,j++){
 //     fprintf(stderr,"[%s] i:%d\n",__FUNCTION__,i);
    refeBase=toupper(reconstructedReference[j]);
    readBase=toupper( alphabetHTSLIB[ bam_seqi(bam_get_seq(b),i) ] ); //b->core.l_qseq[i]);

    qualBase=int(bam_get_qual(b)[i]);
  
    if( refeBase == 'S'){ //don't care about soft clipped or indels
        j--;
        continue;
    }
    
    if( refeBase == 'I'){ //don't care about soft clipped or indels
      //i--;
      continue;
    }

    if(refeBase == 'D'){//deletion
        //j++;
        i--;
        continue;
    }

    if(qualBase < minQualBase)
        continue;
    
    if(refeBase == 'M'){//match
        refeBase =  readBase;
    }

    //    refeBase = refToChar[refeBase];
    //readBase = refToChar[readBase];
//    fprintf(stderr,"[%d] en: %c to: %c\n",i,refeBase,readBase);
    myread[i] = readBase;
    myref[i] = refeBase;
    }
}


//A=0,C=1,G=2,T=3
char refToChar[256] = {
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

char toIndex[4][4]={
  {0,1,2,3},
  {4,5,6,7},
  {8,9,10,11},
  {12,13,14,15}
};

//a->t,c->g,g->c,t->a
char com[5] = {3,2,1,0,4};

typedef struct{
    char bp;
    int offset;
} mdField;

static char DUMMYCHAR='#';

void mdString2Vector2(const uint8_t *md,std::vector<mdField> &toReturn){
  const char *mdFieldToParse =(const char*) md+1;
  toReturn.clear();
    int i=0;
    // int addToOffset=0;
    mdField toadd;

    toadd.offset=0;
    toadd.bp='N';

    while(strlen(mdFieldToParse) != (size_t)i){
	if(isdigit(mdFieldToParse[i])){
	    toadd.offset=toadd.offset*10+mdFieldToParse[i]-'0';
	}else{
	    //deletions in read (insertion in reference)
	    if(mdFieldToParse[i] == '^'){
		if(toadd.offset != 0){
		    toadd.bp=DUMMYCHAR;
		    toReturn.push_back(toadd);
		    toadd.offset=0;
		    toadd.bp='N';
		}

		i++;
		mdField toadd2;
		toadd2.offset=0;
		toadd2.bp='^';
		while(isalpha(mdFieldToParse[i])){
		    i++;
		    toadd2.offset++;
		}
		toReturn.push_back(toadd2);
		i--;
	    }else{
		toadd.bp=mdFieldToParse[i];
		toReturn.push_back(toadd);

		toadd.offset=0;
		toadd.bp='N';
	    }

	}
	i++;
    }
}

void  reconstructRefWithPosHTS(const bam1_t   * b,std::pair< kstring_t *, std::vector<int> > &pp,char *reconstructedTemp){
  
  pp.first->l = 0;
  pp.second.clear();

  std::vector<mdField> parsedMD;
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
	memset(reconstructedTemp+at,opchr,oplen);
	at += oplen;
    }
    
    //get a vector representation of the MD field	
    mdString2Vector2(mdptr,parsedMD);
#if 0
    for(int i=0;i<parsedMD.size();i++)
      fprintf(stderr,"\t-> %d) %c %d\n",i,parsedMD[i].bp,parsedMD[i].offset);
#endif
        
    //int initialPositionControl=al->Position;
    int initialPositionControl=b->core.pos;

    //combine the CIGAR and MD into one single string
    int mdVectorIndex=0;

    for(unsigned int i=0;i<strlen(reconstructedTemp);i++){
	if(reconstructedTemp[i] == 'M' ) { //only look at matches and indels	    
		
	  if(mdVectorIndex < (int)parsedMD.size() ){ //still have mismatches

		if(parsedMD[mdVectorIndex].offset == 0){ //we have reached a mismatch				

		    if(parsedMD[mdVectorIndex].bp == DUMMYCHAR){ //no char to add, need to backtrack on the CIGAR
			i--;
		    }else{
		      kputc(parsedMD[mdVectorIndex].bp,pp.first);
		      pp.second.push_back(initialPositionControl++);
		    }
		    mdVectorIndex++;
		}else{ //wait until we reach a mismatch
		  kputc(reconstructedTemp[i],pp.first);
		  parsedMD[mdVectorIndex].offset--;
		  pp.second.push_back(initialPositionControl++);
		}

		while( (mdVectorIndex<(int)parsedMD.size()) && (parsedMD[mdVectorIndex].bp == '^' ) ){ 
		    initialPositionControl+=parsedMD[mdVectorIndex].offset;
		    mdVectorIndex++;
		}
		    
	    }else{
	      kputc(reconstructedTemp[i],pp.first);
	      pp.second.push_back(initialPositionControl++);
	    }
	}else{
	    if(reconstructedTemp[i] == 'S' || reconstructedTemp[i] == 'I'){ //soft clipped bases and indels
	      kputc(reconstructedTemp[i],pp.first);
	      pp.second.push_back(initialPositionControl);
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


std::map<int, mydataD> load_bdamage_full(const char* fname,int &printlength){
  //  fprintf(stderr,"./metadamage print file.bdamage.gz [-names file.gz -bam file.bam]\n");
  const char *infile = fname;
  //  fprintf(stderr,"infile: %s howmany: %d \n",infile,howmany);
  
  BGZF *bgfp = NULL;

  if(((bgfp = bgzf_open(infile, "r")))== NULL){
    fprintf(stderr,"Could not open input BAM file: %s\n",infile);
    exit(0);
  }

  std::map<int,mydataD> retmap;
  printlength =0;
  assert(sizeof(int)==bgzf_read(bgfp,&printlength,sizeof(int)));

  int ref_nreads[2];
 
  while(1){
    int nread=bgzf_read(bgfp,ref_nreads,2*sizeof(int));
    if(nread==0)
      break;
    assert(nread==2*sizeof(int));
    mydataD md;
    
    md.fwD = new double[16*printlength];
    md.bwD = new double[16*printlength];
    md.nreads = ref_nreads[1];

    float tmp[16];
    for(int i=0;i<printlength;i++){
      assert(16*sizeof(float)==bgzf_read(bgfp,tmp,sizeof(float)*16));
      for(int ii=0;ii<16;ii++)
	md.fwD[i*16+ii] = tmp[ii];
    }
  
    for(int i=0;i<printlength;i++){
      assert(16*sizeof(float)==bgzf_read(bgfp,tmp,sizeof(float)*16));
      for(int ii=0;ii<16;ii++)
	md.bwD[i*16+ii] = tmp[ii];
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


void wrapperwithref(const bam1_t   * b,const bam_hdr_t  *hdr, char myread[512], char myref[512],faidx_t *seq_ref){
    const char *alphabetHTSLIB = "NACNGNNNTNNNNNNN";
    char reconstructedTemp[512];
    memset(reconstructedTemp,0,512);
    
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
        memset(reconstructedTemp+at,opchr,oplen);
        at += oplen;
    }
    //std::cout<<"\n";
    int initialPositionControl=b->core.pos;
    
    for (int k=0;k<b->core.l_qseq;k++){
        myread[k] = toupper(alphabetHTSLIB[ bam_seqi(bam_get_seq(b),k) ]);
    }
    
    //combine the CIGAR and REF to reconstruct both Read and REF
    unsigned int i = 0;
    unsigned int j = 0;
    int start = initialPositionControl;
    int end = start-1;
    while (i<strlen(reconstructedTemp)){
        while (reconstructedTemp[i] == 'M' ){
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
        while (reconstructedTemp[i] == 'D' ){
            i++;
            end++;
        }
        //        i++;
        start = end+1;
        end = start-1;
        while(reconstructedTemp[i] == 'S' || reconstructedTemp[i] == 'I'){
            i=i+1;
            //            Ns have already been added.
            //            myref[j] = 'N';
            myread[j] = 'N';
            j++;
        }
    }
}
