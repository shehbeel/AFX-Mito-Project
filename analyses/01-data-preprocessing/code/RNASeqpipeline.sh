#!/bin/bash
# Reference script: https://github.com/mousepixels/sanbomics_scripts/blob/main/salmon_to_deseq.Rmd
# Other: https://combine-lab.github.io/alevin-tutorial/2019/selective-alignment/
# Other: https://hbctraining.github.io/Intro-to-rnaseq-hpc-salmon-flipped/lessons/08_quasi_alignment_salmon.html
# Salmon document: https://salmon.readthedocs.io/en/latest/file_formats.html 
# Salmon vs RSEM for TPM discrepancy: https://github.com/COMBINE-lab/salmon/issues/612
SECONDS=0

# change working directory
cd /.../AFX-Mito-Project/


# Install Salmon
#conda config --add channels conda-forge
#conda config --add channels bioconda
#conda create -n salmon salmon

# Activate salmon environment
#conda activate salmon

# Check if salmon is working
#salmon -h

####### ANALYZE RNA-SEQ DATA WITH SALMON #######

# Obtaining a transcriptome and building an index
#curl -O https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.transcripts.fa.gz
#curl -O https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/GRCh38.primary_assembly.genome.fa.gz

#grep "^>" <(gunzip -c GRCh38.primary_assembly.genome.fa.gz) | cut -d " " -f 1 > decoys.txt
#sed -i -e 's/>//g' decoys.txt

#cat gencode.v44.transcripts.fa.gz GRCh38.primary_assembly.genome.fa.gz > GRCH38_and_decoys.fa.gz

# Build an index on our transcriptome
#salmon index -t GRCH38_and_decoys.fa.gz -d decoys.txt -p 8 -i GRCh38_salmon_index --gencode # 8 = number of cores



# Quantify single sample
#salmon quant -i GRCh38_salmon_index/ -l A -1 path_to_R1.fastq.gz -2 path_to_R2.fastq.gz --validateMappings -o salmon_out/out_directory


salmon quant -i GRCh38_salmon_index -l A \
         -1 fastq/SRR4034910/SRR4034910_1.fastq \
         -2 fastq/SRR4034910/SRR4034910_2.fastq \
         -p 12 --validateMappings -o salmon_out


duration=$SECONDS
echo "$(($duration / 60)) minutes and $(($duration % 60)) seconds elapsed."
