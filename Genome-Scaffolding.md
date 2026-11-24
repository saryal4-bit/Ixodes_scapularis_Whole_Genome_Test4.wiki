# 1. Mapping Hi-C Reads: Pairtools
Conda Environment
```bash
conda create -c bioconda -n scaffolding bwa-mem2 pairtools yahs samtools
```
making directories
```bash
mkdir scaffolding
cd scaffolding
mkdir pairstools
cd pairstools
```
Linking assembly and Hi-C reads

```bash
ln -s ../../assembly/hifiasm_hic_slurm/Isc_HiC.hic.p_ctg.fasta .
ln -s ../../ncbi_data/hi-c_reads/*fq.gz .
```

Making chromosome size file to run the pairstools

```bash
# Define draft reference assembly
REF=*fasta

# Index
samtools faidx $REF
bwa-mem2 index $REF

#File for chrom sizes
CHROM_SIZES=Isc_HiC.chrom.sizes

# Create chromosome sizes
cut -f1,2 ${REF}.fai > $CHROM_SIZES

```

Using pairtools for making Hi-C maps

```bash
#!/bin/bash
#SBATCH --job-name=pairtools
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --mem=60G
#SBATCH -A ACF-UTK0032
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --array=0
#SBATCH --time=3:00:00
#SBATCH -o outfiles/%x_%A_%a.out
#SBATCH -e outfiles/%x_%A_%a.err

# Load environment
eval "$(conda shell.bash hook)"
conda activate scaffolding

# Set variable names
HIC_READ1=$(ls -1 *_R1.fastq.gz)
HIC_READ2=$(basename $HIC_READ1 | sed 's/R1/R2/')
REF=${REF[SLURM_ARRAY_TASK_ID]}
SAM=$(basename $REF | sed 's/.fasta/.sam/')
CHROM_SIZES=$(basename $REF | sed 's/.fasta/.chrom_sizes.txt/')
PAIRS=$(basename $REF | sed 's/.fasta/.pairs.gz/')
PAIRS_SORTED=$(basename $REF | sed 's/.fasta/.sorted.pairs.gz/')
PAIRS_DEDUP=$(basename $REF | sed 's/.fasta/.dedup.pairs.gz/')
PAIRS_DUP=$(basename $REF | sed 's/.fasta/.dup.pairs.gz/')
PAIRS_UNMAPPED=$(basename $REF | sed 's/.fasta/.unmapped.pairs.gz/')
PAIRS_STATS=$(basename $REF | sed 's/.fasta/.dedup.stats/')
PAIRS_DEDUP_FILTERED=$(basename $REF | sed 's/.fasta/.MQ10.dedup.pairs.gz/')

# Run HiC Mapping Pipeline

# Sanity check
echo $REF
echo $HIC_READ1
echo $HIC_READ2
echo $CHROM_SIZES
echo $PAIRS_DEDUP
echo $PAIRS_DEDUP_FILTERED

# Run pipeline
# Bwa settings:
# -SP - skips pairing and mate rescue
# -a - reports ALL alignments, not just the best one
# -K - sets the batch size for reproducibility
# -t 40 - threads!
# Parse 2 essentially rescues internal ligation junction pairs.
# The following settings treat each pair as if they were unique, even when nested inside complex walks.

bwa-mem2 mem \
        -SP \
        -K 320000000 \
        -t 100 \
        $REF \
        $HIC_READ1 \
        $HIC_READ2 | \
pairtools parse2 \
        -c $CHROM_SIZES \
        --flip \
        --drop-sam \
        --add-columns mapq,pos5,pos3,dist_to_5,dist_to_3,cigar,matched_bp,read_len \
        --add-pair-index \
        --report-position outer \
        --report-orientation pair | \
pairtools sort | \
pairtools dedup \
        --output $PAIRS_DEDUP \
        --output-dups $PAIRS_DUP \
        --output-unmapped $PAIRS_UNMAPPED \
        --output-stats $PAIRS_STATS
```


# 2. Scaffolding: YaHS & Hi-C Contact Maps