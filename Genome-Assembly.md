# Preparation

Conda Environment for genome assembly.
```bash
conda create -n assembly -c bioconda fastp fastplong hifiasm oatk samtools gfatools bbmap

#Environment for compleasm because it clashes with oatk.
conda create -n compleasm -c bioconda compleasm
```
Directory for all the data for assembly data and analysis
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

Trimming the short reads using fastp.

```bash
mkdir /lustre/isaac24/proj/UTK0505/saryal4/test4/assembly/trimmed_reads
cd /lustre/isaac24/proj/UTK0505/saryal4/test4/assembly/trimmed_reads
mkdir trimmed_short_reads
cd trimmed_short_reads

#for sphinx
nano trim_short.sh

screen -S trim_short_reads
```
Bash file to run the short reads trimming. 
```bash
eval "$(conda shell.bash hook)"
conda activate assembly

PREFIX=Isc_GN_Hi-C_Chicago
RAW=/lustre/isaac24/proj/UTK0505/saryal4/test4/assembly/raw_data

READ_1=${RAW}/${PREFIX}_1.fq.gz
READ_2=${RAW}/${PREFIX}_2.fq.gz

TRIMMED_READ_1=${PREFIX}_1_trimmed.fq.gz
TRIMMED_READ_2=${PREFIX}_2_trimmed.fq.gz

UNPAIRED_READ_1=${PREFIX}_1_unpaired.fq.gz
UNPAIRED_READ_2=${PREFIX}_2_unpaired.fq.gz

# stop early if the inputs aren't there
ls -lh "$READ_1" "$READ_2"

echo "Read 1: $READ_1"
echo "Read 2: $READ_2"
echo "Trimmed Read 1: $TRIMMED_READ_1"
echo "Trimmed Read 2: $TRIMMED_READ_2"

fastp -i ${READ_1} -o ${TRIMMED_READ_1} \
      -I ${READ_2} -O ${TRIMMED_READ_2} \
      --unpaired1 ${UNPAIRED_READ_1} \
      --unpaired2 ${UNPAIRED_READ_2} \
      --detect_adapter_for_pe \
      --trim_poly_g \
      --thread 16 \
      --json ${PREFIX}.json \
      --html ${PREFIX}.html
```
Doing multiqc to check the quality of reads after trimming. 
```bash
multiqc . -n short_reads_mutliqc
```

Trimming Long Reads using fastplong

```bash
mkdir /lustre/isaac24/proj/UTK0505/saryal4/test4/assembly/trimmed_reads/trimmed_long_reads
cd trimmed_long_reads

nano trim_long.sh

```
Bash file to run the long read trimming.

```bash
eval "$(conda shell.bash hook)"
conda activate fastplong
module load samtools

for FASTQ in /lustre/isaac24/proj/UTK0505/saryal4/test4/assembly/raw_data/Pal_Lab_Ix_scap_low_HiFi90.fq.gz \
             /lustre/isaac24/proj/UTK0505/saryal4/test4/assembly/raw_data/Pal_Lab_Ix_scap_low_HiFi91.fq.gz \
             /lustre/isaac24/proj/UTK0505/saryal4/test4/assembly/raw_data/Pal_Lab_Ix_scap_uli_HiFi88.fq.gz \
             /lustre/isaac24/proj/UTK0505/saryal4/test4/assembly/raw_data/Pal_Lab_Ix_scap_uli_HiFi89.fq.gz; do

  # Define variables
  PREFIX=$(basename $FASTQ .fq.gz)
  TRIMMED_FASTQ=${PREFIX}.trimmed.fq
  FAILED_FASTQ=${PREFIX}.FAILED.fq

  echo "Input: $FASTQ"
  echo "Trimmed: $TRIMMED_FASTQ"

  # Run fastplong
  fastplong \
          --in $FASTQ \
          --out $TRIMMED_FASTQ \
          --failed_out $FAILED_FASTQ \
          --disable_quality_filtering \
          --thread 16 \
          --json ${PREFIX}.fastplong-report.json \
          --html ${PREFIX}.fastplong-report.html

  # Compress (produces .trimmed.fq.gz and .FAILED.fq.gz)
  bgzip $TRIMMED_FASTQ
  bgzip $FAILED_FASTQ
done
```
Doing multiqc to check the quality of reads after trimming. 
```bash
multiqc . -n long_reads_mutliqc
```

# 2. Assembly without Hi-C

# 3. Assembly with Hi-C

Directory Setup and linking the trimmed reads
## Using Slurm
```bash
mkdir hifiasm_hic_slurm
cd hifiasm_hic_slurm/
conda activate assembly

ln -s ../trimmed_reads/trimmed_long_reads/*trimmed.fq.gz .
ln -s ../trimmed_reads/trimmed_short_reads/*trimmed.fq.gz .

nano run_hifiasm_hic.qsh
```
Slurm file to run the hifiasm with Hi-C using long reads and Hi-C reads. 
```bash
#!/bin/bash
#SBATCH --job-name=hifiasm_HiC
#SBATCH --nodes=1
#SBATCH --cpus-per-task=40
#SBATCH --mem=300G
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=long-bigmem
#SBATCH --qos=long-bigmem
#SBATCH --time=48:00:00
#SBATCH -o outfiles/%x_%A.out
#SBATCH -e outfiles/%x_%A.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=saryal4@vols.utk.edu
set -eu
eval "$(conda shell.bash hook)"
conda activate assembly

HIFI_READS="Pal_Lab_Ix_scap_low_HiFi90.trimmed.fq.gz Pal_Lab_Ix_scap_low_HiFi91.trimmed.fq.gz Pal_Lab_Ix_scap_uli_HiFi88.trimmed.fq.gz Pal_Lab_Ix_scap_uli_HiFi89.trimmed.fq.gz"
HIC_R1=Isc_GN_Hi-C_Chicago_1_trimmed.fq.gz
HIC_R2=Isc_GN_Hi-C_Chicago_2_trimmed.fq.gz
PREFIX=Isc_HiC

hifiasm \
        -o $PREFIX \
        -t $SLURM_CPUS_PER_TASK \
        --n-hap 2 \
        --n-weight 10 \
        --f-perturb 0.25 \
        --n-perturb 100000 \
        --h1 $HIC_R1 \
        --h2 $HIC_R2 \
        $HIFI_READS \
        >& ${PREFIX}_hgsize2.1g_nhap2_nweight10_fperturb0.25_nperturb100000.log
```

## Using sphinx
Directory Setup and linking the trimmed reads
```bash
mkdir hifiasm_hic_sphinx
cd hifiasm_hic_sphinx/
conda activate assembly

ln -s ../trimmed_reads/trimmed_long_reads/*trimmed.fq.gz .
ln -s ../trimmed_reads/trimmed_short_reads/*trimmed.fq.gz .

nano run_hifiasm_hic.sh
```
Bash file to run the hifiasm with Hi-C using long reads and Hi-C reads. 
```bash

set -eu
eval "$(conda shell.bash hook)"
conda activate assembly

HIFI_READS="Pal_Lab_Ix_scap_low_HiFi90.trimmed.fq.gz Pal_Lab_Ix_scap_low_HiFi91.trimmed.fq.gz Pal_Lab_Ix_scap_uli_HiFi88.trimmed.fq.gz Pal_Lab_Ix_scap_uli_HiFi89.trimmed.fq.gz"
HIC_R1=Isc_GN_Hi-C_Chicago_1_trimmed.fq.gz
HIC_R2=Isc_GN_Hi-C_Chicago_2_trimmed.fq.gz
PREFIX=Isc_HiC

hifiasm \
        -o $PREFIX \
        -t 40 \
        --n-hap 2 \
        --n-weight 10 \
        --f-perturb 0.25 \
        --n-perturb 100000 \
        --h1 $HIC_R1 \
        --h2 $HIC_R2 \
        $HIFI_READS \
        >& ${PREFIX}_hgsize2.1g_nhap2_nweight10_fperturb0.25_nperturb100000.log
```

# 4. Assembly QC
new environment because compleasm and oatk clash.
```bash
conda create -n compleasm compleasm
```
Link your assembly!
```bash
```

Run bbmap to check basic assembly statistics

```bash
#!/bin/bash
#SBATCH --job-name=bbmap_stats
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --mem=8G
#SBATCH -A ACF-UTK0011
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=00:30:00
#SBATCH -o outfiles/%x_%A.out
#SBATCH -e outfiles/%x_%A.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=zsmith10@vols.utk.edux

eval "$(conda shell.bash hook)"
conda activate bbmap

for ASM in *p_ctg.fasta
do
        STATS=$(basename $ASM | sed 's/.fasta/.stats.txt/')

        stats.sh \
                -Xmx8g \
                in=$ASM \
                > $STATS
done
```

Run compleasm to check BUSCO completeness.

```bash
#!/bin/bash
#SBATCH --job-name=compleasm
#SBATCH --nodes=1
#SBATCH --ntasks=12
#SBATCH --mem=50G
#SBATCH -A ACF-UTK0011
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=3:00:00
#SBATCH -o outfiles/%x_%A.out
#SBATCH -e outfiles/%x_%A.err

eval "$(conda shell.bash hook)"
conda activate compleasm

ASM="dd_as111_assembly.hic.p_ctg.fasta"
LINEAGE="sordariomycetes_odb12"
OUTDIR=$(basename $ASM | sed 's/.fasta/.COMPLEASM/')

echo "$ASM"
echo "$OUTDIR"
echo "$LINEAGE"


# Run compleasm -- make sure you have version 0.2.8
compleasm --version

compleasm \
        run \
        -a $ASM \
        -o $OUTDIR \
        -t 12 \
        -l $LINEAGE
```

# 5. Organelle Assembly (oatk)