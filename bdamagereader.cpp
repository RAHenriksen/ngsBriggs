#include <cstring>
#include <cstdlib>
#include <cstdio>
#include <cassert>
#include <htslib/hts.h>
#include <htslib/sam.h>
#include <htslib/kstring.h>
#include <htslib/faidx.h>
#include <htslib/faidx.h>
#include "htslib/bgzf.h"
#include <zlib.h>
#include <map>
#include <cassert>
#include <cstdlib>
#include <cstdio>
#include <cstring>
#include <zlib.h>
#include <iostream>
#include <vector>

#include "profile.h"

#define MAX_LENGTH 1000 // Define the maximum length as required
#define NUM_COLUMNS 16  // Define the number of columns to parse
#define STR_LENS 1024    // Define the maximum length of a line in the file

void parse_bdamage_data(bdamage_data &md,double **dat,int howmany) {
    
    for (int i = 0; i < 15; i++) {
        // Populate dat with counts for forward direction
        for (int j = 0; j < 16; j++) {
            dat[i][j] = md.fw_d[i *  16 + j]; // Assuming dat contains counts for each nucleotide
        }

        // Populate dat with counts for backward direction
        for (int j = 0; j < 16; j++) {
            dat[i+15][j] = md.bw_d[i * 16 + j]; // Assuming dat contains counts for each nucleotide
        }
    }
}


void remove_counts(int*& rlen, double*& count, int& rlen_length, int& count_length,int len_limit,int &no_val) {
    // Create vectors to store non-zero values temporarily
    std::vector<int> temp_rlen;
    std::vector<double> temp_count;

    // Iterate through the arrays and copy non-zero values to temporary vectors
    for (int i = 0; i < count_length; ++i) {
        if (rlen[i] > 0 && rlen[i] < len_limit) {
            //std::cout << " i val " << i << std::endl;
            temp_rlen.push_back(rlen[i]);
            temp_count.push_back(count[i]);
        }
    }

    // Update rlen and count arrays and their lengths
    rlen_length = temp_rlen.size();
    count_length = temp_count.size();

    // Deallocate the old memory
    delete[] rlen;
    delete[] count;

    // Allocate new memory
    rlen = new int[rlen_length];
    count = new double[count_length];

    // Copy values from vectors to arrays
    for (int i = 0; i < rlen_length; ++i) {
        rlen[i] = temp_rlen[i];
    }
    for (int i = 0; i < count_length; ++i) {
        count[i] = temp_count[i];
    }
    
    no_val = count_length;
}

void frag_array_reader_rlen(int len_limit,int &no_val,int*& rlen, double*& count,const char* filename) {
    const int STRLENS = 4096;


    char line[STRLENS];
    char *token;
    int line_number = 0; // Line number counter
    int n = 0;
    int m = 0;
    double count_sum = 0;
    gzFile file = gzopen(filename, "rb"); // Replace "your_file_name.txt.gz" with your actual gzipped file name
    
    // Read each line from the file
    while (gzgets(file, line, STRLENS) != NULL) {
        //fprintf(stderr,"Line %d:\n", line_number);

        // Tokenize the line using tab as delimiter
        token = strtok(line, "\t");

        // Skip the first token (id column)
        token = strtok(NULL, "\t");

        // Print each subsequent token (column) in the line
        while (token != NULL) {
            if (line_number == 0){
                // Check if the line length is greater than 4 characters
                if (strlen(token) > 4) {
                    // Copy the line content starting from the 5th character
                    memmove(token, token + 4, strlen(token) - 4 + 1);
                    rlen[n] = atoi(token);
                    //fprintf(stderr,"test %d \n",atoi(token));
                    n++;
                }
            }
            else if (line_number == 1) {
                count[m] = atof(token);
                count_sum += count[m];
                m++;
            }

            //printf("%s\n", token);
            token = strtok(NULL, "\t");
        }
        line_number++; // Increment line number

    }

    no_val = n;

    remove_counts(rlen, count, n, m,len_limit,no_val);

    for(int i=0;i<no_val;i++){
        count[i] = count[i]/count_sum;
    }

    gzclose(file);
}
