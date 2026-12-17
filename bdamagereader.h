#ifndef BDAMAGEREADER_H
#define BDAMAGEREADER_H

#include <cstring>
#include <cstdlib>
#include <cstdio>
#include <cassert>
#include <htslib/hts.h>
#include <htslib/sam.h>
#include <htslib/kstring.h>
#include <htslib/faidx.h>
#include "htslib/bgzf.h"
#include <zlib.h>
#include <map>
#include <iostream>
#include <vector>

void remove_counts(int*& rlen, double*& count, int& rlen_length, int& count_length,int len_limit,int &no_val);

void frag_array_reader_rlen(int len_limit, int &no_val,int*& rlen, double*& count,const char* filename);

void parse_bdamage_data(bdamage_data &md,double **dat,int howmany);

#endif
