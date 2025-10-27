
# mTRAc

**m**eta**tra**nscriptomic growth **c**lassifier


## Installation:

```bash

# Download tool
git clone git@github.com:SushiLab/mTRAc.git
# create environment
cd mTRAc
conda env create --name mTRAc --file=conda.yaml
conda activate mTRAc


```

## Tool Interface



```

$ python mtrac.py

Program: mtrac -  metatranscriptomic growth classifier
    Version: 0.0.3

    mtrac <command> [options]

        -- General
              extract   Extract marker genes from a genome

              align     Align reads against database and quantify
                        marker gene abundances

              merge     Merge multiple marker gene abundances
                        into a single file

              predict   TODO

        Type mtrac <command> to print the help menu for a specific command command

```

## Extract

Extracting 129 MGs from a genome:


```

$ python mtrac.py extract
Program: growth_pred
        Version: 0.0.2

        growth_pred extract [options]

        Input options:
           -f   FILE[ FILE]  input genome file. Can be gzipped
           -db  STR          Name of Database - new database will be stored in default database
                             folder.

```

Example: Extracting 129 MGs from `arectalisvpi0990.CP092643.1`

```

$python growth_pred.py  extract -f databases/arectalisvpi0990.CP092643.1/arectalisvpi0990.CP092643.1.fasta.gz -db updated_arectalisvpi0990


2025-07-28,12:24:24 INFO: growth_pred tool starting
2025-07-28,12:24:24 INFO: Calling genes
2025-07-28,12:24:26 INFO: Extracting markergenes
2025-07-28,12:24:29 INFO: Starting marker gene extraction from 1 protein files.
100%|████████████████████████████| 1/1 [00:01<00:00,  1.38s/protein files]
2025-07-28,12:24:31 INFO: Finished marker gene extraction.
2025-07-28,12:24:31 INFO: Found 128 / 129 markergenes
2025-07-28,12:24:31 INFO: Writing new database to growth-proxy/databases

```

## Align

Align reads against a genome and quantify abundances of 129 MGs. The added `updated_arectalisvpi0990` database can be used as well as the standard databases:



```
python growth_pred.py align
2025-07-28,12:25:52 INFO: growth_pred tool starting
Program: growth_pred - TODO
    Version: 0.0.2
    TODO

    growth_pred align [options]

    Input options:
       -f   FILE[ FILE]  input file(s) for reads in forward orientation, fastq(.gz)-formatted
       -r   FILE[ FILE]  input file(s) for reads in reverse orientation, fastq(.gz)-formatted
       -db  STR          genome database to use. Choices:
			 - updated_arectalisvpi0990
			 - arectalisvpi0990.CP092643.1
			 - eam.CP092643.1.CP092641.1.CP092639.1
			 - bthetavpi5482.CP092641.1
			 - ecoliHS.CP092639.1


    Output options:
       -o   FILE         output file prefix. Will create 3 files:
                            - prefix.bam
                            - prefix.fcnt
                            - prefix.fcnt.mgs

    Algorithm options:
       -t   INT          number of threads [1]



```

Example: Quantifying 129 MGs from of `arectalisvpi0990.CP092643.1` using the dataset `STAU23-2_Ere_Glu_5_9_37_Exp_3_ISOG`.

```


$ python growth_pred.py align -f STAU23-2_Ere_Glu_5_9_37_Exp_3_ISOG_subsample.1.fq.gz -r STAU23-2_Ere_Glu_5_9_37_Exp_3_ISOG_subsample.2.fq.gz -db arectalisvpi0990.CP092643.1 -o STAU23-2_Ere_Glu_5_9_37_Exp_3_ISOG_vs_arectalisvpi0990.CP092643.1 -t 4


2025-07-28,11:59:36 INFO: growth_pred tool starting
2025-07-28,11:59:36 INFO: Database arectalisvpi0990.CP092643.1 exists but is not built yet. Start building:
[bwa_index] Pack FASTA... 0.01 sec
[bwa_index] Construct BWT for the packed sequence...
[bwa_index] 0.40 seconds elapse.
[bwa_index] Update BWT... 0.01 sec
[bwa_index] Pack forward-only FASTA... 0.01 sec
[bwa_index] Construct SA from BWT and Occ... 0.15 sec
[main] Version: 0.7.19-r1273
[main] CMD: bwa index growth-proxy/databases/arectalisvpi0990.CP092643.1/arectalisvpi0990.CP092643.1.fasta
[main] Real time: 0.581 sec; CPU: 0.583 sec
2025-07-28,11:59:36 INFO: Start align command
2025-07-28,11:59:36 INFO: 	Start alignment
2025-07-28,11:59:36 INFO: 		Executing: bwa mem -a -t 4 growth-proxy/databases/arectalisvpi0990.CP092643.1/arectalisvpi0990.CP092643.1.fasta STAU23-2_Ere_Glu_5_9_37_Exp_3_ISOG_subsample.1.fq.gz STAU23-2_Ere_Glu_5_9_37_Exp_3_ISOG_subsample.2.fq.gz
2025-07-28,12:00:40 INFO: 	Finished alignment. Start sorting.
2025-07-28,12:00:58 INFO: 	Finished sorting. Start featureCounts.
2025-07-28,12:00:58 INFO: Executing: featureCounts -O -M --fraction -t gene -a /Users/hansr/growth-proxy/databases/arectalisvpi0990.CP092643.1/arectalisvpi0990.CP092643.1.gff3 -o arectalisvpi0990.CP092643.1.fcnt -F GTF -g locus_tag -p -B --verbose arectalisvpi0990.CP092643.1.bam --countReadPairs -T 4

        ==========     _____ _    _ ____  _____  ______          _____
        =====         / ____| |  | |  _ \|  __ \|  ____|   /\   |  __ \
          =====      | (___ | |  | | |_) | |__) | |__     /  \  | |  | |
            ====      \___ \| |  | |  _ <|  _  /|  __|   / /\ \ | |  | |
              ====    ____) | |__| | |_) | | \ \| |____ / ____ \| |__| |
        ==========   |_____/ \____/|____/|_|  \_\______/_/    \_\_____/
	  v2.0.3

//========================== featureCounts setting ===========================\\
||                                                                            ||
||             Input files : 1 BAM file                                       ||
||                                                                            ||
||                           arectalisvpi0990.CP092643.1.bam                  ||
||                                                                            ||
||             Output file : arectalisvpi0990.CP092643.1.fcnt                 ||
||                 Summary : arectalisvpi0990.CP092643.1.fcnt.summary         ||
||              Paired-end : yes                                              ||
||        Count read pairs : yes                                              ||
||              Annotation : arectalisvpi0990.CP092643.1.gff3 (GTF)           ||
||      Dir for temp files : ./                                               ||
||                                                                            ||
||                 Threads : 4                                                ||
||                   Level : meta-feature level                               ||
||      Multimapping reads : counted (fractional)                             ||
|| Multi-overlapping reads : counted                                          ||
||   Min overlapping bases : 1                                                ||
||                                                                            ||
\\============================================================================//

//================================= Running ==================================\\
||                                                                            ||
|| Load annotation file arectalisvpi0990.CP092643.1.gff3 ...                  ||
||    Features : 3283                                                         ||
||    Meta-features : 3283                                                    ||
||    Chromosomes/contigs : 1                                                 ||
||                                                                            ||
|| Process BAM file arectalisvpi0990.CP092643.1.bam...                        ||
||    Paired-end reads are included.                                          ||
||    Total alignments : 4619528                                              ||
||    Successfully assigned alignments : 4428247 (95.9%)                      ||
||    Running time : 0.05 minutes                                             ||
||                                                                            ||
|| Write the final count table.                                               ||
|| Write the read assignment summary.                                         ||
||                                                                            ||
|| Summary of counting results can be found in file "arectalisvpi0990.CP0926  ||
|| 43.1.fcnt.summary"                                                         ||
||                                                                            ||
\\============================================================================//

2025-07-28,12:01:01 INFO: 	Finished featureCounts. Start marker gene extraction.
2025-07-28,12:01:01 INFO: 	Finished marker gene extraction.
2025-07-28,12:01:01 INFO: Output file: STAU23-2_Ere_Glu_5_9_37_Exp_3_ISOG_vs_arectalisvpi0990.CP092643.1.mgs
2025-07-28,12:01:01 INFO: Finished align command

```

The align command will produce three files of which the *mgs file is the primary output:

```

head -n 10 STAU23-2_Ere_Glu_5_9_37_Exp_3_ISOG_vs_arectalisvpi0990.CP092643.1.mgs
#GENOME	ANNOTATION	GENE	CHROMOSOME	LENGTH	COUNT
arectalisvpi0990.CP092643.1	TIGR00362	MIO91_00005	CP092643.1	1362	2111
arectalisvpi0990.CP092643.1	TIGR00663	MIO91_00010	CP092643.1	1113	1732.50
arectalisvpi0990.CP092643.1	TIGR01059	MIO91_00025	CP092643.1	1938	3078.83
arectalisvpi0990.CP092643.1	TIGR01063	MIO91_00030	CP092643.1	2508	4110.33
arectalisvpi0990.CP092643.1	TIGR01146	MIO91_00570	CP092643.1	861	1622.50
arectalisvpi0990.CP092643.1	TIGR01039	MIO91_00575	CP092643.1	1392	2406.83
arectalisvpi0990.CP092643.1	TIGR00755	MIO91_01105	CP092643.1	867	1555.67
arectalisvpi0990.CP092643.1	TIGR00420	MIO91_01410	CP092643.1	1089	1769.50
arectalisvpi0990.CP092643.1	TIGR02397	MIO91_01495	CP092643.1	1572	2724.00

```

## Merge

The merge command is used to combine multiple marker gene abundance files (.mgs), generated by the `align` command from different samples, into a single, comprehensive file. This merged file is the required input for the predict command.

```

$python growth_pred.py merge

Program: growth_pred 
        Version: 0.0.2
        TODO

        growth_pred merge [options]

        Input options:
           -f   FILE[ FILE]  input files for merging. Have to be at least 2 output files
                             ([prefix].mgs) of predict step from two different runs against
                             the same database

        Output options:
           -o   FILE         output file
           
```

Example

```
growth_pred merge -f sample1.mgs sample2.mgs sample3.mgs -o merged_counts.tsv

```

Output Fromat Example:

```
#GENOME	ANNOTATION	GENE	CHROMOSOME	LENGTH	sample1	sample2	sample3
CP092639.1	COG0012	MJ392_00005	CP092639.1	1404	1028	1502	987
CP092639.1	COG0016	MJ392_00006	CP092639.1	1000	500	800	1200
...

```

## Predict

The predict command uses the merged marker gene count data to predict the growth state (Growth/No growth) for each genome within each sample, based on a pre-trained machine learning model.

### Usage

```
growth_pred predict [options]
2025-10-24,14:25:11 INFO: growth_pred tool starting
Program: growth_pred - TODO
        Version: 0.0.2
        TODO

        growth_pred predict [options]

        Input options:
           -i   FILE        Input CSV file with count(s) produced by extract/merge functions.

        Output options:   
           -o  STR          Output prefix
        
        Algorithm options:
           -m  STR          Normalisation method. Can be either MG or TPM. Default=TPM


```


### Example
Use the merged file from the previous example (merged_counts.tsv) and the default TPM normalisation method.

```
growth_pred predict -i merged_counts.tsv -m TPM -o growth_predictions

```

**Output File Format**:

```
Sample	Probability estimate	Classification
sample1	0.85	Growth
sample2	0.12	No growth
sample3	0.55	Growth

```

