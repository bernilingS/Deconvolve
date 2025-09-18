# Deconvolve
Workflow to get from fastq files to Methatlas deconvolution
# Prerequisites
Necessary programs:
Methatlas (https://github.com/nloyfer/meth_atlas)
bwameth (https://github.com/brentp/bwa-meth)
samtools (https://www.htslib.org/)
MethylDackel (https://github.com/dpryan79/MethylDackel)
bedtools (https://bedtools.readthedocs.io/en/latest/)
perl (https://www.perl.org/)
nextflow (https://www.nextflow.io/)
TrimGalore (https://github.com/FelixKrueger/TrimGalore)

and all dependencies thereof.
# Installation
Most conveniently, you can use our conda yaml file to install most of the programs and dependiencies

conda env create -f deconvolve.yaml

conda activate Deconvolve
and then download and install Methatlas, and be sure to put deconvolve.py into your path or add the path and executable to the nextflow parameters:

Furthermore, You need a GRCh38 fasta file and a corresponding chrom sizes files
We used GRCh38-p14 primary assembly from gencode:
https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/GRCh38.primary_assembly.genome.fa.gz
and unzipped it (not sure whether this is necessary)

Before running the workflow, you need to create an index with bwameth.py index (or index-mem2)
as described here: 

https://github.com/brentp/bwa-meth?tab=readme-ov-file
# Usage
nextflow fastq2atlas.nf --samples Samplefile.txt --genome /path /to/genome_with_bwaindex/fastafile --chromsizes /path/to/chromosomesizesfile --atlas /path/to/descritporfile [default /path/to/Methatlas_descriptor_Sep25.csv] --gz 0 [whether fastqs are gzipped, default 1 for .gz files]
