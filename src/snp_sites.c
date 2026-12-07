/*
 *  Wellcome Trust Sanger Institute
 *  Copyright (C) 2011  Wellcome Trust Sanger Institute
 *  
 *  This program is free software; you can redistribute it and/or
 *  modify it under the terms of the GNU General Public License
 *  as published by the Free Software Foundation; either version 2
 *  of the License, or (at your option) any later version.
 *  
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *  
 *  You should have received a copy of the GNU General Public License
 *  along with this program; if not, write to the Free Software
 *  Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301, USA.
 */


#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <regex.h>
#include <zlib.h>
#include "kseq.h"
#include "vcf.h"
#include "alignment_file.h"
#include "snp_sites.h"
#include "phylip_of_snp_sites.h"
#include "parse_phylip.h"
#include "string_cat.h"
#include "fasta_of_snp_sites.h"
#include "csv_of_snp_sites.h"

KSEQ_INIT(gzFile, gzread)

static inline unsigned char upper_no_n(unsigned char c)
{
	if (c >= 'a' && c <= 'z') c -= 32;
	if (c == 'N') c = '-';
	return c;
}

int generate_both_snp_sites(char filename[])
{
	gzFile fp = gzopen(filename, "r");
	if (!fp)
	{
		fprintf(stderr, "Cannot open file '%s'\n", filename);
		exit(EXIT_FAILURE);
	}
	kseq_t *seq = kseq_init(fp);

	int l = kseq_read(seq);
	if (l < 0)
	{
		kseq_destroy(seq);
		gzclose(fp);
		return 0;
	}

	int length_of_genome = (int)seq->seq.l;
	char *ref_gaps = (char *)malloc((size_t)(length_of_genome + 1));
	char *ref_nogaps = (char *)malloc((size_t)(length_of_genome + 1));

	int cap_samples = 64;
	int number_of_samples = 0;
	char **sequence_names = (char **)malloc((size_t)cap_samples * sizeof(char *));

	sequence_names[number_of_samples] = (char *)calloc(MAX_SAMPLE_NAME_SIZE, sizeof(char));
	size_t nlen = strlen(seq->name.s);
	if (nlen >= MAX_SAMPLE_NAME_SIZE) nlen = MAX_SAMPLE_NAME_SIZE - 1;
	memcpy(sequence_names[number_of_samples], seq->name.s, nlen);
	sequence_names[number_of_samples][nlen] = '\0';
	number_of_samples++;

	const char *s0 = seq->seq.s;
	for (int i = 0; i < length_of_genome; i++)
	{
		unsigned char b = upper_no_n((unsigned char)s0[i]);
		ref_gaps[i] = (char)b;
		ref_nogaps[i] = (char)b;
	}
	ref_gaps[length_of_genome] = '\0';
	ref_nogaps[length_of_genome] = '\0';

	int num_snps_gaps = 0;
	int num_snps_nogaps = 0;

	while ((l = kseq_read(seq)) >= 0)
	{
		if (number_of_samples >= cap_samples)
		{
			cap_samples *= 2;
			sequence_names = (char **)realloc(sequence_names, (size_t)cap_samples * sizeof(char *));
		}
		sequence_names[number_of_samples] = (char *)calloc(MAX_SAMPLE_NAME_SIZE, sizeof(char));
		nlen = strlen(seq->name.s);
		if (nlen >= MAX_SAMPLE_NAME_SIZE) nlen = MAX_SAMPLE_NAME_SIZE - 1;
		memcpy(sequence_names[number_of_samples], seq->name.s, nlen);
		sequence_names[number_of_samples][nlen] = '\0';
		number_of_samples++;

		const char *s = seq->seq.s;
		for (int i = 0; i < length_of_genome; i++)
		{
			unsigned char b = upper_no_n((unsigned char)s[i]);

			char rg = ref_gaps[i];
			if (rg != '*' && rg != (char)b)
			{
				ref_gaps[i] = '*';
				num_snps_gaps++;
			}

			char rn = ref_nogaps[i];
			if (rn == '-' && b != '-')
			{
				rn = (char)b;
				ref_nogaps[i] = rn;
			}
			if (rn != '*' && b != '-' && rn != (char)b)
			{
				ref_nogaps[i] = '*';
				num_snps_nogaps++;
			}
		}
	}
	kseq_destroy(seq);
	gzclose(fp);

	int *snp_locs_gaps = (int *)calloc((size_t)(num_snps_gaps + 1), sizeof(int));
	int *snp_locs_nogaps = (int *)calloc((size_t)(num_snps_nogaps + 1), sizeof(int));
	int cg = 0, cn = 0;
	for (int i = 0; i < length_of_genome; i++)
	{
		if (ref_gaps[i] == '*') snp_locs_gaps[cg++] = i;
		if (ref_nogaps[i] == '*') snp_locs_nogaps[cn++] = i;
	}
	free(ref_gaps);
	free(ref_nogaps);

	char **bases_gaps = (char **)malloc((size_t)num_snps_gaps * sizeof(char *));
	char **bases_nogaps = (char **)malloc((size_t)num_snps_nogaps * sizeof(char *));
	for (int i = 0; i < num_snps_gaps; i++)
		bases_gaps[i] = (char *)calloc((size_t)(number_of_samples + 1), sizeof(char));
	for (int i = 0; i < num_snps_nogaps; i++)
		bases_nogaps[i] = (char *)calloc((size_t)(number_of_samples + 1), sizeof(char));

	/* Pass 2: extract SNP bases for both modes in a single file scan */
	fp = gzopen(filename, "r");
	seq = kseq_init(fp);
	int seq_idx = 0;
	while ((l = kseq_read(seq)) >= 0)
	{
		const char *s = seq->seq.s;
		for (int i = 0; i < num_snps_gaps; i++)
		{
			bases_gaps[i][seq_idx] = (char)upper_no_n((unsigned char)s[snp_locs_gaps[i]]);
		}
		for (int i = 0; i < num_snps_nogaps; i++)
		{
			bases_nogaps[i][seq_idx] = (char)upper_no_n((unsigned char)s[snp_locs_nogaps[i]]);
		}
		seq_idx++;
	}
	kseq_destroy(seq);
	gzclose(fp);

	int *internal_nodes = (int *)calloc((size_t)number_of_samples, sizeof(int));
	char base_fn[MAX_FILENAME_SIZE];
	strip_directory_from_filename(filename, base_fn);

	char fn_gaps[MAX_FILENAME_SIZE];
	memcpy(fn_gaps, base_fn, MAX_FILENAME_SIZE);
	concat_strings_created_with_malloc(fn_gaps, ".gaps");

	create_vcf_file(fn_gaps, snp_locs_gaps, num_snps_gaps, bases_gaps, sequence_names, number_of_samples, internal_nodes, 1, length_of_genome);
	create_phylip_of_snp_sites(fn_gaps, num_snps_gaps, bases_gaps, sequence_names, number_of_samples, internal_nodes);
	create_fasta_of_snp_sites(fn_gaps, num_snps_gaps, bases_gaps, sequence_names, number_of_samples, internal_nodes);
	create_csv_of_snp_sites(fn_gaps, num_snps_gaps, bases_gaps, sequence_names, number_of_samples);

	create_vcf_file(base_fn, snp_locs_nogaps, num_snps_nogaps, bases_nogaps, sequence_names, number_of_samples, internal_nodes, 1, length_of_genome);
	create_phylip_of_snp_sites(base_fn, num_snps_nogaps, bases_nogaps, sequence_names, number_of_samples, internal_nodes);
	create_fasta_of_snp_sites(base_fn, num_snps_nogaps, bases_nogaps, sequence_names, number_of_samples, internal_nodes);

	for (int i = 0; i < num_snps_gaps; i++) free(bases_gaps[i]);
	for (int i = 0; i < num_snps_nogaps; i++) free(bases_nogaps[i]);
	free(bases_gaps);
	free(bases_nogaps);
	for (int i = 0; i < number_of_samples; i++) free(sequence_names[i]);
	free(sequence_names);
	free(internal_nodes);
	free(snp_locs_gaps);
	free(snp_locs_nogaps);
	return 1;
}

void build_snp_locations(int snp_locations[], char reference_sequence[])
{
	int i;
	int snp_counter = 0;
	
	for(i = 0; reference_sequence[i]; i++)
    {
		if(reference_sequence[i] == '*')
		{
			snp_locations[snp_counter] = i;
			snp_counter++;
		}
	}
}


int generate_snp_sites(char filename[],  int exclude_gaps, char suffix[])
{
	int length_of_genome;
	char * reference_sequence;
	int number_of_snps;
	int * snp_locations;
	int number_of_samples;
	int i;
	
	length_of_genome = genome_length(filename);
	reference_sequence = (char *) calloc((length_of_genome+1),sizeof(char));
	
	build_reference_sequence(reference_sequence,filename);
	number_of_snps = detect_snps(reference_sequence, filename, length_of_genome, exclude_gaps);
	
	snp_locations = (int *) calloc((number_of_snps+1),sizeof(int));
	build_snp_locations(snp_locations, reference_sequence);
	free(reference_sequence);
	
	number_of_samples = number_of_sequences_in_file(filename);
	
	// Find out the names of the sequences
	char* sequence_names[number_of_samples];
	sequence_names[number_of_samples-1] = "\0";
	for(i = 0; i < number_of_samples; i++)
	{
		sequence_names[i] = calloc(MAX_SAMPLE_NAME_SIZE,sizeof(char));
	}
	
	get_sample_names_for_header(filename, sequence_names, number_of_samples);
	
	int internal_nodes[number_of_samples];
	int a = 0;
	for(a =0; a < number_of_samples; a++)
	{
		internal_nodes[a] = 0;
	}
	
	char** bases_for_snps = malloc(number_of_snps * sizeof(char *));
	
	for(i = 0; i < number_of_snps; i++)
	{
		bases_for_snps[i] = calloc((number_of_samples+1),sizeof(char));
	}
	
	get_bases_for_each_snp(filename, snp_locations, bases_for_snps, length_of_genome, number_of_snps);
	
    char filename_without_directory[MAX_FILENAME_SIZE];
    strip_directory_from_filename(filename, filename_without_directory);
	
	concat_strings_created_with_malloc(filename_without_directory,suffix);
	
	create_vcf_file(filename_without_directory, snp_locations, number_of_snps, bases_for_snps, sequence_names, number_of_samples,internal_nodes,1,length_of_genome);
	create_phylip_of_snp_sites(filename_without_directory, number_of_snps, bases_for_snps, sequence_names, number_of_samples,internal_nodes);
	create_fasta_of_snp_sites(filename_without_directory, number_of_snps, bases_for_snps, sequence_names, number_of_samples,internal_nodes);

    // Generate CSV for ancestral state reconstruction - only need version with gaps
    if (exclude_gaps == 0)
    {
        create_csv_of_snp_sites(filename_without_directory, number_of_snps, bases_for_snps, sequence_names, number_of_samples);
    }
    
	free(snp_locations);
	return 1;
}

// Inefficient
void strip_directory_from_filename(char * input_filename, char * output_filename)
{
  int i;
  int end_index = 0;
  int last_forward_slash_index = -1;
  for(i = 0; i< MAX_FILENAME_SIZE; i++)
  {
    if(input_filename[i] == '/')
    {
      last_forward_slash_index = i;
    }
    
    if(input_filename[i] == '\0' || input_filename[i] == '\n')
    {
      end_index = i;
      break;
    }
  }
  
  int current_index = 0;
  for(i = last_forward_slash_index+1; i< end_index; i++)
  {
    output_filename[current_index] = input_filename[i];
    current_index++;
  }
  output_filename[current_index] = '\0';
}

// return new number of snps
int refilter_existing_snps(char * reference_bases, int number_of_snps, int * snp_locations, int * filtered_snp_locations, int internal_nodes[])
{
	// go through each snp column and check to see if there is still variation
	int i;
	int number_of_filtered_snps = number_of_snps;
	for(i = 0; i < number_of_snps; i++)
	{
		if( does_column_contain_snps(i, reference_bases[i]) == 0)
		{
			snp_locations[i] = -1;
			reference_bases[i] = '*';
			
			number_of_filtered_snps--;
		}
	}
	
	remove_filtered_snp_locations(filtered_snp_locations, snp_locations, number_of_snps);
	return number_of_filtered_snps;
}

void remove_filtered_snp_locations(int * filtered_snp_locations, int * snp_locations, int number_of_snps)
{
	int i;
	int filtered_counter=0;
	for(i = 0; i< number_of_snps; i++)
	{
		if(snp_locations[i] != -1)
		{
			filtered_snp_locations[filtered_counter] = snp_locations[i];
			filtered_counter++;
		}
	}
}













