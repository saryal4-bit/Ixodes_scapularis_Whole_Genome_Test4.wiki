# Preparation

Conda Environment
```bash
conda create -n assembly -c bioconda fastp fastplong hifiasm oatk samtools gfatools bbmap

# Environment for compleasm because it clashes with oatk.
conda create -n compleasm -c bioconda compleasm
```
Directory
```bash
mkdir /lustre/isaac24/proj/UTK0505/saryal4/test4/assembly
cd assembly
mkdir raw_data
cd raw_data/
```
# 1. Read Trimming
Linking the Hifi reads
```bash
#Hifi Reads
ln -s ../../ncbi_data/hifi_reads/*.fq.gz .

#Hi-C reads
ln -s ../../ncbi_data/hi-c_reads/*.fq.gz .
```

Trimming the short reads

```bash
#for sphinx
nano trim_short.sh

screen -S trim_short_reads

#for slurm
nano trim_short.qsh
```
```bash
#!/bin/bash
#SBATCH --job-name=fastp
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --mem=32G
#SBATCH -A ACF-UTK0011
#SBATCH --partition=campus
#SBATCH --qos=campus
#SBATCH -o outfiles/%x_%A_%a.out
#SBATCH -e outfiles/%x_%A_%a.err
#SBATCH --time=6:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=saryal4@vols.utk.edu

# activate conda environment
eval "$(conda shell.bash hook)"
conda activate assembly

# Read 1 and 2
READ_1=Isc_GN_Hi-C_Chicago_1.fq.gz
READ_2=$(basename $READ_1 | sed 's/_R1.fastq.gz/_R2.fastq.gz/')
PREFIX=$(basename $READ_1 | sed 's/_R1.fastq.gz//')

# designate trimmed reads files
TRIMMED_READ_1=$(basename $READ_1 | sed 's/_R1.fastq.gz/_trimmed_R1.fastq.gz/')
TRIMMED_READ_2=$(basename $READ_2 | sed 's/_R2.fastq.gz/_trimmed_R2.fastq.gz/')

# designate unpaired read file names
UNPAIRED_READ_1=$(basename $READ_1 | sed 's/_R1.fastq.gz/_unpaired_R1.fastq.gz/')
UNPAIRED_READ_2=$(basename $READ_2 | sed 's/_R2.fastq.gz/_unpaired_R2.fastq.gz/')

# Echo in- and outfiles in the outfiles
echo "Read 1: $READ_1"
echo "Read 2: $READ_2"
echo "Trimmed Read 1: $TRIMMED_READ_1"
echo "Trimmed Read 2: $TRIMMED_READ_2"

# Run fastp
fastp -i ${READ_1} -o ${TRIMMED_READ_1} \
        -I ${READ_2} -O ${TRIMMED_READ_2} \
        --detect_adapter_for_pe \
        --trim_poly_g \
        --thread 16 \
        --json ${PREFIX}.json \
        --html ${PREFIX}.html
```

Trimming Long Reads
```bash
#!/bin/bash
#SBATCH --job-name=fastplong
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --mem=60G
#SBATCH -A ACF-UTK0011
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=3:00:00
#SBATCH -o outfiles/%x_%A.out
#SBATCH -e outfiles/%x_%A.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=saryal4@vols.utk.edu

eval "$(conda shell.bash hook)"
conda activate fastplong
module load samtools

# Define variables
FASTQ=dd_as111_100X.fastq.gz
TRIMMED_FASTQ=$(basename $FASTQ | sed 's/.fastq.gz/.trimmed.fastq/')
FAILED_FASTQ=$(basename $FASTQ | sed 's/.fastq.gz/.FAILED.fastq/')
PREFIX=$(basename $FASTQ | sed 's/.fastq.gz//')

# Run fastplong
fastplong \
        --in $FASTQ \
        --out $TRIMMED_FASTQ \
        --disable_quality_filtering \
        --thread 16 \
        --json ${PREFIX}.fastplong-report.json \
        --html ${PREFIX}.fastplong-report.html

bgzip $TRIMMED_FASTQ
```

# 2. Assembly without Hi-C

# 3. Assembly with Hi-C

# 4. Assembly QC

# 5. Organelle Assembly (oatk)