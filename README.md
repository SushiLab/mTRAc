

```bash

# Download tool
git clone git@github.com:SushiLab/growth-proxy.git
# create environment
cd growth-proxy
conda env create --name growth-proxy --file=conda.yaml
conda activate growth-proxy

# Using the tool:


python growth_pred.py

        Program: growth_pred - TODO
            Version: 0.0.1
            TODO
        
            growth_pred <command> [options]
        
                -- General
                      align     Align reads against database and quantify
                                marker gene abundances
        
                      predict   TODO
                      
                      merge     Merge multiple marker gene abundances
                                into a single file
        
                Type growth_pred <command> to print the help menu for a specific command



# using the align routine:
ython growth_pred.py align

        2024-10-25,11:33:14 INFO: growth_pred tool starting
        Program: growth_pred - TODO
            Version: 0.0.1
            TODO
        
            growth_pred align [options]
        
            Input options:
               -f   FILE[ FILE]  input file(s) for reads in forward orientation, fastq(.gz)-formatted
               -r   FILE[ FILE]  input file(s) for reads in reverse orientation, fastq(.gz)-formatted
               -db  STR          genome database to use. Choices:
                                 - arectalisvpi0990.CP092643.1
                                 - bthetavpi5482.CP092641.1
                                 - eam.CP092643.1.CP092641.1.CP092639.1
                                 - ecoliHS.CP092639.1
                                    
            Output options:
               -o   FILE         output file prefix. Will create 2 files:
                                    - prefix.bam
                                    - prefix.fcnt
                                    - prefix.fcnt.mgs
        
            Algorithm options:
               -t   INT          number of threads [1]




# Running the align tool:
python main.py align -db arectalisvpi0990.CP092643.1 -f ../../data/example/arectalisvpi0990.CP092643.1/STAU23-2_Ere_Mal_7_0_37_Exp_1_ISOT_subsample.1.fq.gz \
-r ../../data/example/arectalisvpi0990.CP092643.1/STAU23-2_Ere_Mal_7_0_37_Exp_1_ISOT_subsample.2.fq.gz -o test -t 32

# will create the following files

    - test.bam
    - test.fcnt
    - test.fcnt.summary
    - test.mgs

head -n 10 test.mgs

        #GENOME ANNOTATION      GENE    CHROMOSOME      LENGTH  COUNT
        arectalisvpi0990.CP092643.1     TIGR00362       MIO91_00005     CP092643.1      1362    2492.83
        arectalisvpi0990.CP092643.1     TIGR00663       MIO91_00010     CP092643.1      1113    1522.33
        arectalisvpi0990.CP092643.1     TIGR01059       MIO91_00025     CP092643.1      1938    3032.58
        arectalisvpi0990.CP092643.1     TIGR01063       MIO91_00030     CP092643.1      2508    5219.17
        arectalisvpi0990.CP092643.1     TIGR01146       MIO91_00570     CP092643.1      861     1035.20
        arectalisvpi0990.CP092643.1     TIGR01039       MIO91_00575     CP092643.1      1392    1930.67
        arectalisvpi0990.CP092643.1     TIGR00755       MIO91_01105     CP092643.1      867     691.50
        arectalisvpi0990.CP092643.1     TIGR00420       MIO91_01410     CP092643.1      1089    12696.25
        arectalisvpi0990.CP092643.1     TIGR02397       MIO91_01495     CP092643.1      1572    2134.33


```