#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <getopt.h>

#include <htslib/hts.h>

#include "ngsBriggs_cli.h"
#include "version.h"

void help_page(FILE *fp){
    fprintf(fp,
"\n"
"Program: ngsbriggs (estimate Briggs ancient DNA damage parameters and score reads)\n"
"Version: %s (htslib %s)\n"
"\n"
"Usage:   ngsbriggs [options] <in.bam>\n"
"         ngsbriggs [options] --tab FILE --len FILE\n"
"         ngsbriggs [options] --bdamage FILE --rlens FILE\n"
"\n"
"Input:\n"
"  -f, --fasta-ref FILE     faidx-indexed reference; without it the reference is\n"
"                           reconstructed from the MD tags of the reads\n"
"      --tab FILE           mismatch table (as written by --write-table) instead of a bam file\n"
"      --len FILE           read length distribution for --tab: length and count per line\n"
"      --bdamage FILE       mismatch matrix from metaDMG instead of a bam file\n"
"      --rlens FILE         read length distribution from metaDMG for --bdamage\n"
"\n"
"Model:\n"
"  -m, --model STR          b (biotin, Roche 454) or nb (non-biotin, Illumina) [nb]\n"
"  -e, --contamination FLOAT\n"
"                           fraction of modern contaminant reads, in [0,1) [0]\n"
"\n"
"Per read output (bam input only):\n"
"  -o, --output FILE        write all reads of <in.bam> to FILE with the AN, AO and PD tags\n"
"  -L, --length-model       also estimate the length distributions of ancient and modern\n"
"                           reads and use them in AN (AO is then the score without them)\n"
"  -@, --threads INT        threads for --length-model [1]\n"
"\n"
"Other output (bgzip compressed):\n"
"      --write-table FILE   mismatch table\n"
"      --write-lengths FILE read length distribution\n"
"      --write-params FILE  estimated damage parameters\n"
"\n"
"  -h, --help               print this help and exit\n"
"      --version            print the version and exit\n"
"\n"
"Examples:\n"
"  ngsbriggs -f data/chr22.fa.gz -m nb data/Chr22_024_36_68_0097.sorted.MD.bam\n"
"  ngsbriggs -m nb --tab data/mismatch2.txt --len data/len.txt\n"
"  ngsbriggs -m nb -e 0.1 -L -@ 4 -o scores.bam data/Chr22_024_36_68_0097_eps10.sorted.MD.coord.bam\n"
"\n",
            NGSBRIGGS_VERSION,hts_version());
}

enum{
    OPT_TAB = 256,
    OPT_LEN,
    OPT_BDAMAGE,
    OPT_RLENS,
    OPT_WRITE_TABLE,
    OPT_WRITE_LENGTHS,
    OPT_WRITE_PARAMS,
    OPT_VERSION
};

static void set_str(char **dst,const char *src){
    free(*dst);
    *dst = strdup(src);
}

// strtod/strtol that reject trailing garbage, so "-e 0,1" is an error and not 0
static int parse_double(const char *s,double &out){
    char *end = NULL;
    out = strtod(s,&end);
    return end!=s && *end=='\0';
}
static int parse_int(const char *s,int &out){
    char *end = NULL;
    long v = strtol(s,&end,10);
    out = (int) v;
    return end!=s && *end=='\0';
}

arg_struct *pars_briggs(int argc,char ** argv){
    arg_struct *pars = new arg_struct;

    pars->hts = NULL;
    pars->tab = NULL;
    pars->ref = NULL;
    pars->len = NULL;
    pars->ihts = NULL;
    pars->ohts = NULL;
    pars->otab = NULL;
    pars->oinf = NULL;
    pars->olen = NULL;
    pars->model = 1;
    pars->eps = 0;
    pars->dorecal = 0;
    pars->nthread = 1;
    pars->bdamage = NULL;
    pars->rlens = NULL;

    static const struct option lopts[] = {
        {"fasta-ref",     required_argument, NULL, 'f'},
        {"model",         required_argument, NULL, 'm'},
        {"contamination", required_argument, NULL, 'e'},
        {"output",        required_argument, NULL, 'o'},
        {"length-model",  no_argument,       NULL, 'L'},
        {"threads",       required_argument, NULL, '@'},
        {"help",          no_argument,       NULL, 'h'},
        {"tab",           required_argument, NULL, OPT_TAB},
        {"len",           required_argument, NULL, OPT_LEN},
        {"bdamage",       required_argument, NULL, OPT_BDAMAGE},
        {"rlens",         required_argument, NULL, OPT_RLENS},
        {"write-table",   required_argument, NULL, OPT_WRITE_TABLE},
        {"write-lengths", required_argument, NULL, OPT_WRITE_LENGTHS},
        {"write-params",  required_argument, NULL, OPT_WRITE_PARAMS},
        {"version",       no_argument,       NULL, OPT_VERSION},
        {NULL, 0, NULL, 0}
    };

    int c;
    int bad = 0;
    opterr = 0; // we print our own messages
    while((c = getopt_long(argc,argv,":f:m:e:o:L@:h",lopts,NULL)) != -1){
        switch(c){
        case 'f': set_str(&pars->ref,optarg); break;
        case 'm':
            if(strcmp(optarg,"b")==0)
                pars->model = 0;
            else if(strcmp(optarg,"nb")==0)
                pars->model = 1;
            else{
                fprintf(stderr,"[ngsbriggs] -m/--model must be b or nb, not '%s'\n",optarg);
                bad = 1;
            }
            break;
        case 'e':
            if(!parse_double(optarg,pars->eps) || pars->eps<0 || pars->eps>=1){
                fprintf(stderr,"[ngsbriggs] -e/--contamination must be a number in [0,1), not '%s'\n",optarg);
                bad = 1;
            }
            break;
        case 'o': set_str(&pars->ohts,optarg); break;
        case 'L': pars->dorecal = 1; break;
        case '@':
            if(!parse_int(optarg,pars->nthread) || pars->nthread<1){
                fprintf(stderr,"[ngsbriggs] -@/--threads must be a positive integer, not '%s'\n",optarg);
                bad = 1;
            }
            break;
        case 'h':
            help_page(stdout);
            arg_struct_destroy(pars);
            exit(0);
        case OPT_VERSION:
            printf("ngsbriggs %s\nUsing htslib %s\n",NGSBRIGGS_VERSION,hts_version());
            arg_struct_destroy(pars);
            exit(0);
        case OPT_TAB:           set_str(&pars->tab,optarg); break;
        case OPT_LEN:           set_str(&pars->len,optarg); break;
        case OPT_BDAMAGE:       set_str(&pars->bdamage,optarg); break;
        case OPT_RLENS:         set_str(&pars->rlens,optarg); break;
        case OPT_WRITE_TABLE:   set_str(&pars->otab,optarg); break;
        case OPT_WRITE_LENGTHS: set_str(&pars->olen,optarg); break;
        case OPT_WRITE_PARAMS:  set_str(&pars->oinf,optarg); break;
        case ':':
            fprintf(stderr,"[ngsbriggs] option '%s' needs an argument\n",argv[optind-1]);
            bad = 1;
            break;
        default:
            fprintf(stderr,"[ngsbriggs] unrecognized option '%s'\n",argv[optind-1]);
            bad = 1;
            break;
        }
    }

    if(optind < argc)
        set_str(&pars->hts,argv[optind++]);
    if(optind < argc){
        fprintf(stderr,"[ngsbriggs] only one input bam file can be given, got '%s' as well\n",argv[optind]);
        bad = 1;
    }

    int ninput = (pars->hts!=NULL) + (pars->tab!=NULL) + (pars->bdamage!=NULL);
    if(!bad && ninput==0){
        fprintf(stderr,"[ngsbriggs] no input: give a bam file, --tab with --len, or --bdamage with --rlens\n");
        bad = 1;
    }
    if(!bad && ninput>1){
        fprintf(stderr,"[ngsbriggs] give only one input: a bam file, --tab or --bdamage\n");
        bad = 1;
    }
    if(!bad && (pars->tab!=NULL) != (pars->len!=NULL)){
        fprintf(stderr,"[ngsbriggs] --tab and --len must be given together\n");
        bad = 1;
    }
    if(!bad && (pars->bdamage!=NULL) != (pars->rlens!=NULL)){
        fprintf(stderr,"[ngsbriggs] --bdamage and --rlens must be given together\n");
        bad = 1;
    }
    if(!bad && pars->hts==NULL && (pars->ohts!=NULL || pars->dorecal)){
        fprintf(stderr,"[ngsbriggs] -o/--output and -L/--length-model need a bam file as input\n");
        bad = 1;
    }
    if(!bad && pars->ohts==NULL && pars->dorecal){
        fprintf(stderr,"[ngsbriggs] -L/--length-model is only used for the per read scores, give -o/--output\n");
        bad = 1;
    }

    if(bad){
        fprintf(stderr,"[ngsbriggs] see 'ngsbriggs --help'\n");
        arg_struct_destroy(pars);
        return NULL;
    }
    if(pars->ohts!=NULL)
        pars->ihts = strdup(pars->hts);
    return pars;
}

void arg_struct_destroy(arg_struct *pars){
    free(pars->hts);
    free(pars->tab);
    free(pars->ref);
    free(pars->len);
    free(pars->ihts);
    free(pars->ohts);
    free(pars->otab);
    free(pars->oinf);
    free(pars->olen);
    free(pars->bdamage);
    free(pars->rlens);
    delete(pars);
}
