# Preparation

<details>
<summary><h2>Preparation</h2></summary>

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
</details>


# 1. Read Trimming

<details>
<summary><h2>Read Trimming</h2></summary>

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
</details>


# 2. Assembly without Hi-C

<details>
<summary><h2>Assembly without Hi-C</h2></summary>


Directory Setup and linking the trimmed reads

## Using Slurm
```bash
mkdir assembly_without_HiC
cd assembly_without_HiC
mkdir hifiasm_slurm
cd hifiasm_slurm/
conda activate assembly

ln -s ../../assembly//trimmed_reads/trimmed_long_reads/*trimmed.fq.gz .

nano run_hifiasm.qsh
```
Slurm file to run the hifiasm using long reads  
```bash
#!/bin/bash
#SBATCH --job-name=hifiasm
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
PREFIX=Isc_hifiasm

hifiasm \
        -o $PREFIX \
        -t 40 \
        --n-hap 2 \
        $HIFI_READS \
        >& ${PREFIX}_nhap2.log
```

Using Sphinx
```bash
mkdir hifiasm_sphinx
cd hifiasm_sphinx/
conda activate assembly

ln -s ../../assembly//trimmed_reads/trimmed_long_reads/*trimmed.fq.gz .

cp ../hifiasm_slurm/run_hifiasm.qsh .
bash run_hifiasm.qsh
```

Getting GFA to FAST

```bash
nano gfa2fasta.qsh
```
Slurm code for gfa2fasta.qsh file
```bash
#!/bin/bash
#SBATCH --job-name=gfa2fasta
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --mem=30G
#SBATCH -A ACF-UTK0011
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=01:00:00
#SBATCH -o outfiles/%x_%A.out
#SBATCH -e outfiles/%x_%A.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=saryal4@vols.utk.edu

eval "$(conda shell.bash hook)"
conda activate assembly

# Convert gfa to fasta format
for GFA in *ctg.gfa; do
        FASTA=$(basename $GFA | sed 's/.gfa/.fasta/')
        gfatools gfa2fa $GFA > $FASTA
done

```
</details>

# 3. Assembly QC without Hi-C

<details>
<summary><h2>Assembly QC without Hi-C</h2></summary>

new environment because compleasm and oatk clash.
```bash
conda create -c bioconda -n compleasm compleasm
```
making directories
```bash
mkdir QC_hifiasm_slurm
cd QC_hifiasm_slurm
nano bbmap.qsh
nano compleasm.qsh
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
#SBATCH --mail-user=saryal4@vols.utk.edu

eval "$(conda shell.bash hook)"
conda activate assembly

for ASM in ../hifiasm_slurm/*p_ctg.fasta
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
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=saryal4@vols.utk.edu

eval "$(conda shell.bash hook)"
conda activate compleasm

LINEAGE="arachnida_odb12"

compleasm --version

for ASM in ../hifiasm_slurm/*p_ctg.fasta; do
    OUTDIR=$(basename $ASM | sed 's/.fasta/.COMPLEASM/')

    echo "$ASM"
    echo "$OUTDIR"
    echo "$LINEAGE"

    compleasm run \
        -a $ASM \
        -o $OUTDIR \
        -t 12 \
        -l $LINEAGE
done
```

For assembly from Sphinx
```bash
mkdir QC_hifiasm_sphinx
cd QC_hifiasm_sphinx
nano bbmap.qsh
nano compleasm.qsh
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
#SBATCH --mail-user=saryal4@vols.utk.edu

eval "$(conda shell.bash hook)"
conda activate assembly

for ASM in ../hifiasm_sphinx/*p_ctg.fasta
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
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=saryal4@vols.utk.edu

eval "$(conda shell.bash hook)"
conda activate compleasm

LINEAGE="arachnida_odb12"

compleasm --version

for ASM in ../hifiasm_sphinx/*p_ctg.fasta; do
    OUTDIR=$(basename $ASM | sed 's/.fasta/.COMPLEASM/')

    echo "$ASM"
    echo "$OUTDIR"
    echo "$LINEAGE"

    compleasm run \
        -a $ASM \
        -o $OUTDIR \
        -t 12 \
        -l $LINEAGE
done
```
</details>

# 4. Results from Assembly Hifiasm without Hi-C reads

Assembly statistics (BBMap)

| Metric | hap1 | hap2 | Primary |
|---|---|---|---|
| Contigs (= scaffolds, no gaps) | 15,843 | 9,004 | 10,053 |
| Total length (Mb) | 2,412.94 | 2,132.46 | 2,808.72 |
| Max contig length (Mb) | 12.80 | 12.57 | 13.70 |
| N50 (length) | 868.64 Kbp | 993.67 Kbp | 1.835 Mbp |
| L50 (contig count) | 652 | 514 | 384 |
| N90 (length) | 38.91 Kbp | 96.89 Kbp | 136.04 Kbp |
| L90 (contig count) | 6,201 | 2,820 | 2,239 |
| % of genome in contigs > 50 Kbp | 87.21% | 93.07% | 93.54% |
| GC content | 46.25% | 46.26% | 46.27% |
| Gaps (N) | 0.000% | 0.000% | 0.000% |

Contig length distribution

| Min length | hap1 contigs | hap1 total (Mb) | hap2 contigs | hap2 total (Mb) | Primary contigs | Primary total (Mb) |
|---|---|---|---|---|---|---|
| 50 Kbp | 4,665 | 2,104.27 | 3,803 | 1,984.62 | 3,560 | 2,627.24 |
| 100 Kbp | 3,016 | 1,994.77 | 2,786 | 1,915.94 | 2,447 | 2,552.22 |
| 500 Kbp | 1,141 | 1,534.15 | 1,116 | 1,486.08 | 1,254 | 2,246.15 |
| 1 Mbp | 549 | 1,111.04 | 505 | 1,057.77 | 712 | 1,853.25 |
| 2.5 Mbp | 121 | 467.61 | 117 | 470.34 | 258 | 1,140.75 |
| 5 Mbp | 18 | 122.26 | 23 | 148.08 | 68 | 477.10 |
| 10 Mbp | 2 | 25.56 | 1 | 12.57 | 7 | 89.45 |

Gene completeness (compleasm 0.2.10, arachnida_odb12, n = 1,123 BUSCOs)

| Category | hap1 | hap2 | Primary |
|---|---|---|---|
| Complete (S + D) | 94.74% (1,064) | 91.01% (1,022) | 99.47% (1,117) |
| Single-copy (S) | 77.38% (869) | 81.57% (916) | 74.71% (839) |
| Duplicated (D) | 17.36% (195) | 9.44% (106) | 24.76% (278) |
| Fragmented (F) | 2.14% (24) | 2.32% (26) | 0.27% (3) |
| Missing (M) | 3.12% (35) | 6.68% (75) | 0.27% (3) |
| I | 0.00% (0) | 0.00% (0) | 0.00% (0) |

## Key observations
- **Primary is the most contiguous and complete.** It has 10,053 contigs totalling 2,808.72 Mb, N50 1.835 Mbp (L50 384) and a largest contig of 13.70 Mb. 93.54% of the sequence is in contigs > 50 Kbp, and compleasm finds 99.47% of BUSCOs complete.
- **Primary retains haplotigs.** 24.76% of BUSCOs are duplicated (278 genes), and the assembly is about 0.6 Gb larger than the 2.2 Gb reference.
- **The haplotype assemblies are less contiguous and less complete.** hap1 is 2,412.94 Mb (15,843 contigs, N50 868.64 Kbp). hap2 is 2,132.46 Mb (9,004 contigs, N50 993.67 Kbp) and is missing 6.68% of BUSCOs (75 genes), so neither haplotype alone is a full genome.
- **Duplication differs between haplotypes.** hap1 has 17.36% duplicated BUSCOs and hap2 has 9.44%, so phasing is uneven.
- **All assemblies are contig-level.** There are no gaps (0% N), and GC is constant at about 46.3%.

<details>
<summary><h2>4.1 Results from bbmap and compleasm files</h2></summary>
## 4.1 Results as in the bbmap and compleasm files

Assembly statistics (BBMap stats.sh)

Base composition

| Metric | hap1 | hap2 | Primary |
|---|---|---|---|
| A | 0.2687 | 0.2688 | 0.2687 |
| C | 0.2314 | 0.2314 | 0.2314 |
| G | 0.2312 | 0.2311 | 0.2313 |
| T | 0.2688 | 0.2687 | 0.2686 |
| N | 0.0000 | 0.0000 | 0.0000 |
| IUPAC | 0.0000 | 0.0000 | 0.0000 |
| Other | 0.0000 | 0.0000 | 0.0000 |
| GC | 0.4625 | 0.4626 | 0.4627 |
| GC_stdev | 0.0388 | 0.0366 | 0.0402 |

Main genome summary

| Metric | hap1 | hap2 | Primary |
|---|---|---|---|
| Main genome scaffold total | 15,843 | 9,004 | 10,053 |
| Main genome contig total | 15,843 | 9,004 | 10,053 |
| Main genome scaffold sequence total | 2412.942 Mb | 2132.455 Mb | 2808.722 Mb |
| Main genome contig sequence total | 2412.942 Mb | 2132.455 Mb | 2808.722 Mb |
| Gap | 0.000% | 0.000% | 0.000% |
| Main genome scaffold N/L50 | 652 / 868.642 Kbp | 514 / 993.67 Kbp | 384 / 1.835 Mbp |
| Main genome contig N/L50 | 652 / 868.642 Kbp | 514 / 993.67 Kbp | 384 / 1.835 Mbp |
| Main genome scaffold N/L90 | 6,201 / 38.908 Kbp | 2,820 / 96.885 Kbp | 2,239 / 136.041 Kbp |
| Main genome contig N/L90 | 6,201 / 38.908 Kbp | 2,820 / 96.885 Kbp | 2,239 / 136.041 Kbp |
| Max scaffold length | 12.802 Mbp | 12.568 Mbp | 13.703 Mbp |
| Max contig length | 12.802 Mbp | 12.568 Mbp | 13.703 Mbp |
| Number of scaffolds > 50 KB | 4,665 | 3,803 | 3,559 |
| % main genome in scaffolds > 50 KB | 87.21% | 93.07% | 93.54% |


Length distribution

| Min scaffold length | Assembly | Scaffolds | Contigs | Total scaffold length (bp) | Total contig length (bp) | Scaffold contig coverage |
|---|---|---|---|---|---|---|
| All | hap1 | 15,843 | 15,843 | 2,412,942,160 | 2,412,942,160 | 100.00% |
| All | hap2 | 9,004 | 9,004 | 2,132,455,365 | 2,132,455,365 | 100.00% |
| All | Primary | 10,053 | 10,053 | 2,808,722,556 | 2,808,722,556 | 100.00% |
| 100 | hap1 | 15,843 | 15,843 | 2,412,942,160 | 2,412,942,160 | 100.00% |
| 100 | hap2 | — | — | — | — | — |
| 100 | Primary | 10,053 | 10,053 | 2,808,722,556 | 2,808,722,556 | 100.00% |
| 250 | hap1 | 15,842 | 15,842 | 2,412,941,947 | 2,412,941,947 | 100.00% |
| 250 | hap2 | — | — | — | — | — |
| 250 | Primary | 10,052 | 10,052 | 2,808,722,343 | 2,808,722,343 | 100.00% |
| 500 | hap1 | 15,834 | 15,834 | 2,412,938,923 | 2,412,938,923 | 100.00% |
| 500 | hap2 | — | — | — | — | — |
| 500 | Primary | 10,044 | 10,044 | 2,808,719,319 | 2,808,719,319 | 100.00% |
| 1 Kbp | hap1 | 15,832 | 15,832 | 2,412,937,615 | 2,412,937,615 | 100.00% |
| 1 Kbp | hap2 | — | — | — | — | — |
| 1 Kbp | Primary | 10,042 | 10,042 | 2,808,718,011 | 2,808,718,011 | 100.00% |
| 2.5 Kbp | hap1 | 15,831 | 15,831 | 2,412,936,515 | 2,412,936,515 | 100.00% |
| 2.5 Kbp | hap2 | — | — | — | — | — |
| 2.5 Kbp | Primary | 10,041 | 10,041 | 2,808,716,911 | 2,808,716,911 | 100.00% |
| 5 Kbp | hap1 | 15,831 | 15,831 | 2,412,936,515 | 2,412,936,515 | 100.00% |
| 5 Kbp | hap2 | 9,004 | 9,004 | 2,132,455,365 | 2,132,455,365 | 100.00% |
| 5 Kbp | Primary | 10,041 | 10,041 | 2,808,716,911 | 2,808,716,911 | 100.00% |
| 10 Kbp | hap1 | 15,820 | 15,820 | 2,412,837,859 | 2,412,837,859 | 100.00% |
| 10 Kbp | hap2 | 9,003 | 9,003 | 2,132,445,605 | 2,132,445,605 | 100.00% |
| 10 Kbp | Primary | 10,033 | 10,033 | 2,808,644,922 | 2,808,644,922 | 100.00% |
| 25 Kbp | hap1 | 10,772 | 10,772 | 2,312,857,302 | 2,312,857,302 | 100.00% |
| 25 Kbp | hap2 | 6,839 | 6,839 | 2,089,230,184 | 2,089,230,184 | 100.00% |
| 25 Kbp | Primary | 7,228 | 7,228 | 2,753,283,527 | 2,753,283,527 | 100.00% |
| 50 Kbp | hap1 | 4,665 | 4,665 | 2,104,269,427 | 2,104,269,427 | 100.00% |
| 50 Kbp | hap2 | 3,803 | 3,803 | 1,984,619,260 | 1,984,619,260 | 100.00% |
| 50 Kbp | Primary | 3,560 | 3,560 | 2,627,244,563 | 2,627,244,563 | 100.00% |
| 100 Kbp | hap1 | 3,016 | 3,016 | 1,994,765,957 | 1,994,765,957 | 100.00% |
| 100 Kbp | hap2 | 2,786 | 2,786 | 1,915,938,079 | 1,915,938,079 | 100.00% |
| 100 Kbp | Primary | 2,447 | 2,447 | 2,552,218,323 | 2,552,218,323 | 100.00% |
| 250 Kbp | hap1 | 1,925 | 1,925 | 1,817,194,288 | 1,817,194,288 | 100.00% |
| 250 Kbp | hap2 | 1,884 | 1,884 | 1,763,957,859 | 1,763,957,859 | 100.00% |
| 250 Kbp | Primary | 1,794 | 1,794 | 2,443,734,355 | 2,443,734,355 | 100.00% |
| 500 Kbp | hap1 | 1,141 | 1,141 | 1,534,145,995 | 1,534,145,995 | 100.00% |
| 500 Kbp | hap2 | 1,116 | 1,116 | 1,486,084,681 | 1,486,084,681 | 100.00% |
| 500 Kbp | Primary | 1,254 | 1,254 | 2,246,150,176 | 2,246,150,176 | 100.00% |
| 1 Mbp | hap1 | 549 | 549 | 1,111,042,629 | 1,111,042,629 | 100.00% |
| 1 Mbp | hap2 | 505 | 505 | 1,057,770,566 | 1,057,770,566 | 100.00% |
| 1 Mbp | Primary | 712 | 712 | 1,853,252,848 | 1,853,252,848 | 100.00% |
| 2.5 Mbp | hap1 | 121 | 121 | 467,613,017 | 467,613,017 | 100.00% |
| 2.5 Mbp | hap2 | 117 | 117 | 470,342,247 | 470,342,247 | 100.00% |
| 2.5 Mbp | Primary | 258 | 258 | 1,140,750,406 | 1,140,750,406 | 100.00% |
| 5 Mbp | hap1 | 18 | 18 | 122,262,198 | 122,262,198 | 100.00% |
| 5 Mbp | hap2 | 23 | 23 | 148,083,196 | 148,083,196 | 100.00% |
| 5 Mbp | Primary | 68 | 68 | 477,102,578 | 477,102,578 | 100.00% |
| 10 Mbp | hap1 | 2 | 2 | 25,564,888 | 25,564,888 | 100.00% |
| 10 Mbp | hap2 | 1 | 1 | 12,568,393 | 12,568,393 | 100.00% |
| 10 Mbp | Primary | 7 | 7 | 89,449,434 | 89,449,434 | 100.00% |

Gene completeness (compleasm)

| | hap1 | hap2 | Primary |
|---|---|---|---|
| compleasm version | 0.2.10 | 0.2.10 | 0.2.10 |
| Lineage dataset | arachnida_odb12 | arachnida_odb12 | arachnida_odb12 |
| Lineage creation date | 2026-05-22 | 2026-05-22 | 2026-05-22 |
| Genomes in lineage | 34 | 34 | 34 |
| Number of BUSCOs (N) | 1,123 | 1,123 | 1,123 |

| Category | hap1 | hap2 | Primary |
|---|---|---|---|
| S: Complete, single-copy | 77.38% (869) | 81.57% (916) | 74.71% (839) |
| D: Complete, duplicated | 17.36% (195) | 9.44% (106) | 24.76% (278) |
| F: Fragmented | 2.14% (24) | 2.32% (26) | 0.27% (3) |
| I | 0.00% (0) | 0.00% (0) | 0.00% (0) |
| M: Missing | 3.12% (35) | 6.68% (75) | 0.27% (3) |
| N: Total BUSCOs | 1,123 | 1,123 | 1,123 |

</details>

# 5. Assembly with Hi-C

<details>
<summary><h2>Assembly with Hi-C</h2></summary>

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
k-mer histogram from Slurm

```bash
grep "ha_hist_line" Isc_HiC_hgsize2.1g_nhap2_nweight10_fperturb0.25_nperturb100000.log | sed 's/.*\] *//' > hifiasm_kmer_hist.txt
cat hifiasm_kmer_hist.txt

#Note: Divide total number of bases/ genome size

(base) /lustre/isaac24/proj/UTK0505/saryal4/test4/assembly/hifiasm_hic_slurm$ cat hifiasm_kmer_hist.txt 
2: ****************************************************************************************************> 162087019
3: ****************************************************************************************************> 112231168
4: ****************************************************************************************************> 76254564
5: ******************************************************************************* 52764342
6: ************************************************************ 39925941
7: *************************************************** 34211026
8: ************************************************** 33155259
9: **************************************************** 34488643
10: ******************************************************* 36915992
11: ************************************************************ 39991977
12: ***************************************************************** 43093713
13: ********************************************************************* 46007980
14: ************************************************************************** 49068467
15: ****************************************************************************** 52244524
16: *********************************************************************************** 55050954
17: *************************************************************************************** 57914720
18: ****************************************************************************************** 60350665
19: ********************************************************************************************** 62564267
20: ************************************************************************************************* 64390986
21: ************************************************************************************************** 65716305
22: **************************************************************************************************** 66633765
23: **************************************************************************************************** 66720047
24: *************************************************************************************************** 66262051
25: ************************************************************************************************** 65189842
26: *********************************************************************************************** 63348111
27: ******************************************************************************************* 60763966
28: *************************************************************************************** 57736724
29: ********************************************************************************* 54192174
30: *************************************************************************** 50310889
31: ********************************************************************** 46417985
32: *************************************************************** 42224836
33: ********************************************************* 38110902
34: *************************************************** 34059041
35: ********************************************* 30201768
36: **************************************** 26664810
37: *********************************** 23564389
38: ******************************* 20723006
39: *************************** 18242945
40: ************************ 15981800
41: ********************* 14239459
42: ******************* 12737150
43: ***************** 11549256
44: **************** 10598088
45: *************** 9832671
46: ************** 9235994
47: ************* 8744519
48: ************* 8424668
49: ************ 8143990
50: ************ 7882998
51: *********** 7658664
52: *********** 7477093
53: *********** 7290377
54: *********** 7130706
55: ********** 6940993
56: ********** 6751708
57: ********** 6530195
58: ********* 6280787
59: ********* 5997959
60: ********* 5749446
61: ******** 5463344
62: ******** 5168363
63: ******* 4863017
64: ******* 4548307
65: ****** 4260248
66: ****** 3938643
67: ***** 3634677
68: ***** 3363915
69: ***** 3091102
70: **** 2834889
71: **** 2596922
72: **** 2354005
73: *** 2153365
74: *** 1953510
75: *** 1784761
76: ** 1613965
77: ** 1467905
78: ** 1348695
79: ** 1227643
80: ** 1134471
81: ** 1041719
82: * 968132
83: * 906652
84: * 848901
85: * 787967
86: * 744724
87: * 706096
88: * 671651
89: * 641887
90: * 611462
91: * 590348
92: * 565464
93: * 539403
94: * 524660
95: * 505693
96: * 488836
97: * 474859
98: * 454764
99: * 441100
100: * 431157
101: * 418946
102: * 410722
103: * 397153
104: * 384242
105: * 369772
106: * 355082
107: * 352947
108: * 338898
rest: ******************************************* 28906315
```

Getting GFA to FAST

```bash
nano gfa2fasta.qsh
```
Slurm file for the process
```bash
#!/bin/bash
#SBATCH --job-name=gfa2fasta
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --mem=30G
#SBATCH -A ACF-UTK0011
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=01:00:00
#SBATCH -o outfiles/%x_%A.out
#SBATCH -e outfiles/%x_%A.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=saryal4@vols.utk.edu

eval "$(conda shell.bash hook)"
conda activate assembly

# Convert gfa to fasta format
for GFA in *ctg.gfa; do
        FASTA=$(basename $GFA | sed 's/.gfa/.fasta/')
        gfatools gfa2fa $GFA > $FASTA
done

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
Converting gfa to fast

```bash
bash gfa2fasta.qsh
```

</details>

# 6. Assembly QC Hifiasm with HiC

<details>
<summary><h2>Assembly QC with Hi-C</h2></summary>

new environment because compleasm and oatk clash.
```bash
conda create -c bioconda -n compleasm compleasm
```
making directories
```bash
mkdir QC_hifiasm_hic_slurm
cd QC_hifiasm_hic_slurm
nano bbmap.qsh
nano compleasm.qsh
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
#SBATCH --mail-user=saryal4@vols.utk.edu

eval "$(conda shell.bash hook)"
conda activate assembly

for ASM in ../hifiasm_hic_slurm/*p_ctg.fasta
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
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=saryal4@vols.utk.edu

eval "$(conda shell.bash hook)"
conda activate compleasm

LINEAGE="arachnida_odb12"

compleasm --version

for ASM in ../hifiasm_hic_slurm/*p_ctg.fasta; do
    OUTDIR=$(basename $ASM | sed 's/.fasta/.COMPLEASM/')

    echo "$ASM"
    echo "$OUTDIR"
    echo "$LINEAGE"

    compleasm run \
        -a $ASM \
        -o $OUTDIR \
        -t 12 \
        -l $LINEAGE
done
```

For assembly from Sphinx
```bash
mkdir QC_hifiasm_hic_sphinx
cd QC_hifiasm_hic_sphinx
nano bbmap.qsh
nano compleasm.qsh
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
#SBATCH --mail-user=saryal4@vols.utk.edu

eval "$(conda shell.bash hook)"
conda activate assembly

for ASM in ../hifiasm_hic_sphinx/*p_ctg.fasta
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
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=saryal4@vols.utk.edu

eval "$(conda shell.bash hook)"
conda activate compleasm

LINEAGE="arachnida_odb12"

compleasm --version

for ASM in ../hifiasm_hic_sphinx/*p_ctg.fasta; do
    OUTDIR=$(basename $ASM | sed 's/.fasta/.COMPLEASM/')

    echo "$ASM"
    echo "$OUTDIR"
    echo "$LINEAGE"

    compleasm run \
        -a $ASM \
        -o $OUTDIR \
        -t 12 \
        -l $LINEAGE
done
```
Run compleasm to check BUSCO completeness with arachnida_odb10 (reference assembly used it)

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
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=saryal4@vols.utk.edu

eval "$(conda shell.bash hook)"
conda activate compleasm

LINEAGE="arachnida_odb10"

compleasm --version

for ASM in ../../hifiasm_hic_sphinx/*p_ctg.fasta; do
    OUTDIR=$(basename $ASM | sed 's/.fasta/.COMPLEASM/')

    echo "$ASM"
    echo "$OUTDIR"
    echo "$LINEAGE"

    compleasm run \
        -a $ASM \
        -o $OUTDIR \
        -t 12 \
        -l $LINEAGE
done
```
</details>


# 7. Results from Hifiasm with Hi-C reads

Assembly statistics (BBMap)

| Metric | hap1 | hap2 | Primary |
|---|---:|---:|---:|
| Contigs (= scaffolds, no gaps) | 10,074 | 15,958 | 9,648 |
| Total length (Mb) | 1,861.03 | 2,721.20 | 2,809.79 |
| Max contig length (Mb) | 9.03 | 10.89 | 13.70 |
| N50 (length) | 695.98 Kbp | 794.75 Kbp | 1.861 Mbp |
| L50 (contig count) | 678 | 844 | 378 |
| N90 (length) | 61.42 Kbp | 45.88 Kbp | 145.39 Kbp |
| L90 (contig count) | 3,642 | 6,055 | 2,166 |
| % of genome in contigs > 50 Kbp | 91.22% | 89.17% | 93.79% |
| GC content | 46.20% | 46.30% | 46.27% |
| Gaps (N) | 0.000% | 0.000% | 0.000% |

Contig length distribution (contigs ≥ threshold)

| Min length | hap1 contigs | hap1 total (Mb) | hap2 contigs | hap2 total (Mb) | Primary contigs | Primary total (Mb) |
|---|---:|---:|---:|---:|---:|---:|
| 50 Kbp | 4,056 | 1,697.72 | 5,584 | 2,426.58 | 3,551 | 2,635.22 |
| 100 Kbp | 3,038 | 1,627.86 | 3,688 | 2,299.57 | 2,416 | 2,559.07 |
| 500 Kbp | 1,002 | 1,120.96 | 1,409 | 1,717.62 | 1,249 | 2,259.58 |
| 1 Mbp | 395 | 693.09 | 612 | 1,154.77 | 719 | 1,874.65 |
| 2.5 Mbp | 53 | 191.26 | 111 | 401.76 | 259 | 1,153.66 |
| 5 Mbp | 8 | 49.08 | 11 | 73.83 | 74 | 518.51 |
| 10 Mbp | 0 | 0 | 1 | 10.89 | 7 | 89.46 |

Gene completeness (compleasm 0.2.10, `arachnida_odb12`, n = 1,123 BUSCOs)

| Category | hap1 | hap2 | Primary |
|---|---:|---:|---:|
| **Complete (S + D)** | **94.03% (1,056)** | **97.51% (1,095)** | **99.55% (1,118)** |
| Single-copy (S) | 89.40% (1,004) | 80.68% (906) | 75.33% (846) |
| Duplicated (D) | 4.63% (52) | 16.83% (189) | 24.22% (272) |
| Fragmented (F) | 1.96% (22) | 1.51% (17) | 0.27% (3) |
| Missing (M) | 4.01% (45) | 0.98% (11) | 0.18% (2) |
| I | 0.00% (0) | 0.00% (0) | 0.00% (0) 

## Key Observations

- **Primary is nearly unchanged.** It has 9,648 contigs, 2,809.79 Mb, N50 1.861 Mbp and 99.55% complete BUSCOs, with 24.22% duplicated.
- **The haplotypes are strongly unbalanced.** hap1 is 1,861.03 Mb and hap2 is 2,721.20 Mb. hap2 is larger than a single haplotype (about 2.2 Gb) should be, so it likely contains unphased or collapsed material.
- **hap1 has the cleanest duplication.** Only 4.63% of BUSCOs are duplicated (52 genes), close to the reference's 5.2%. hap1 is also the least contiguous assembly: N50 695.98 Kbp, largest contig 9.03 Mb, no contigs ≥ 10 Mbp.
- **hap2 is the most complete haplotype.** It has 97.51% complete BUSCOs and 0.98% missing, but 16.83% duplicated.
- **Everything is still contig-level.** hifiasm uses Hi-C for phasing, not scaffolding, so no chromosome-scale structure is expected.

<details>
<summary><h2>7.1 Results from bbmap and compleasm files</h2></summary>
## 7.1 Results from bbmap and compleasm files

Base composition

| Metric | hap1 | hap2 | Primary |
|---|---:|---:|---:|
| A | 0.2689 | 0.2687 | 0.2687 |
| C | 0.2312 | 0.2315 | 0.2315 |
| G | 0.2308 | 0.2315 | 0.2313 |
| T | 0.2691 | 0.2683 | 0.2686 |
| N | 0.0000 | 0.0000 | 0.0000 |
| IUPAC | 0.0000 | 0.0000 | 0.0000 |
| Other | 0.0000 | 0.0000 | 0.0000 |
| GC | 0.4620 | 0.4630 | 0.4627 |
| GC_stdev | 0.0385 | 0.0367 | 0.0401 |

Main genome summary

| Metric | hap1 | hap2 | Primary |
|---|---:|---:|---:|
| Main genome scaffold total | 10,074 | 15,958 | 9,648 |
| Main genome contig total | 10,074 | 15,958 | 9,648 |
| Main genome scaffold sequence total | 1861.031 Mb | 2721.205 Mb | 2809.795 Mb |
| Main genome contig sequence total | 1861.031 Mb | 2721.205 Mb | 2809.795 Mb |
| Gap | 0.000% | 0.000% | 0.000% |
| Main genome scaffold N/L50 | 678 / 695.978 Kbp | 844 / 794.748 Kbp | 378 / 1.861 Mbp |
| Main genome contig N/L50 | 678 / 695.978 Kbp | 844 / 794.748 Kbp | 378 / 1.861 Mbp |
| Main genome scaffold N/L90 | 3,642 / 61.416 Kbp | 6,055 / 45.882 Kbp | 2,166 / 145.39 Kbp |
| Main genome contig N/L90 | 3,642 / 61.416 Kbp | 6,055 / 45.882 Kbp | 2,166 / 145.39 Kbp |
| Max scaffold length | 9.03 Mbp | 10.892 Mbp | 13.703 Mbp |
| Max contig length | 9.03 Mbp | 10.892 Mbp | 13.703 Mbp |
| Number of scaffolds > 50 KB | 4,056 | 5,584 | 3,550 |
| % main genome in scaffolds > 50 KB | 91.22% | 89.17% | 93.79% |

Length distribution

| Min scaffold length | Assembly | Scaffolds | Contigs | Total scaffold length (bp) | Total contig length (bp) | Scaffold contig coverage |
|---|---|---:|---:|---:|---:|---:|
| All | hap1 | 10,074 | 10,074 | 1,861,030,496 | 1,861,030,496 | 100.00% |
| All | hap2 | 15,958 | 15,958 | 2,721,204,408 | 2,721,204,408 | 100.00% |
| All | Primary | 9,648 | 9,648 | 2,809,794,858 | 2,809,794,858 | 100.00% |
| 100 | hap1 | 10,074 | 10,074 | 1,861,030,496 | 1,861,030,496 | 100.00% |
| 100 | hap2 | — | — | — | — | — |
| 100 | Primary | 9,648 | 9,648 | 2,809,794,858 | 2,809,794,858 | 100.00% |
| 250 | hap1 | 10,073 | 10,073 | 1,861,030,283 | 1,861,030,283 | 100.00% |
| 250 | hap2 | 15,958 | 15,958 | 2,721,204,408 | 2,721,204,408 | 100.00% |
| 250 | Primary | 9,647 | 9,647 | 2,809,794,645 | 2,809,794,645 | 100.00% |
| 500 | hap1 | 10,068 | 10,068 | 1,861,028,461 | 1,861,028,461 | 100.00% |
| 500 | hap2 | 15,955 | 15,955 | 2,721,203,206 | 2,721,203,206 | 100.00% |
| 500 | Primary | 9,640 | 9,640 | 2,809,791,927 | 2,809,791,927 | 100.00% |
| 1 Kbp | hap1 | 10,066 | 10,066 | 1,861,027,153 | 1,861,027,153 | 100.00% |
| 1 Kbp | hap2 | 15,955 | 15,955 | 2,721,203,206 | 2,721,203,206 | 100.00% |
| 1 Kbp | Primary | 9,638 | 9,638 | 2,809,790,619 | 2,809,790,619 | 100.00% |
| 2.5 Kbp | hap1 | 10,065 | 10,065 | 1,861,026,053 | 1,861,026,053 | 100.00% |
| 2.5 Kbp | hap2 | 15,955 | 15,955 | 2,721,203,206 | 2,721,203,206 | 100.00% |
| 2.5 Kbp | Primary | 9,637 | 9,637 | 2,809,789,519 | 2,809,789,519 | 100.00% |
| 5 Kbp | hap1 | 10,065 | 10,065 | 1,861,026,053 | 1,861,026,053 | 100.00% |
| 5 Kbp | hap2 | 15,955 | 15,955 | 2,721,203,206 | 2,721,203,206 | 100.00% |
| 5 Kbp | Primary | 9,637 | 9,637 | 2,809,789,519 | 2,809,789,519 | 100.00% |
| 10 Kbp | hap1 | 10,063 | 10,063 | 1,861,007,649 | 1,861,007,649 | 100.00% |
| 10 Kbp | hap2 | 15,945 | 15,945 | 2,721,113,194 | 2,721,113,194 | 100.00% |
| 10 Kbp | Primary | 9,629 | 9,629 | 2,809,717,530 | 2,809,717,530 | 100.00% |
| 25 Kbp | hap1 | 7,202 | 7,202 | 1,804,375,067 | 1,804,375,067 | 100.00% |
| 25 Kbp | hap2 | 11,684 | 11,684 | 2,636,192,986 | 2,636,192,986 | 100.00% |
| 25 Kbp | Primary | 7,230 | 7,230 | 2,761,961,199 | 2,761,961,199 | 100.00% |
| 50 Kbp | hap1 | 4,056 | 4,056 | 1,697,716,411 | 1,697,716,411 | 100.00% |
| 50 Kbp | hap2 | 5,584 | 5,584 | 2,426,582,369 | 2,426,582,369 | 100.00% |
| 50 Kbp | Primary | 3,551 | 3,551 | 2,635,218,911 | 2,635,218,911 | 100.00% |
| 100 Kbp | hap1 | 3,038 | 3,038 | 1,627,856,245 | 1,627,856,245 | 100.00% |
| 100 Kbp | hap2 | 3,688 | 3,688 | 2,299,565,517 | 2,299,565,517 | 100.00% |
| 100 Kbp | Primary | 2,416 | 2,416 | 2,559,066,742 | 2,559,066,742 | 100.00% |
| 250 Kbp | hap1 | 1,887 | 1,887 | 1,437,068,801 | 1,437,068,801 | 100.00% |
| 250 Kbp | hap2 | 2,441 | 2,441 | 2,092,548,421 | 2,092,548,421 | 100.00% |
| 250 Kbp | Primary | 1,778 | 1,778 | 2,453,787,042 | 2,453,787,042 | 100.00% |
| 500 Kbp | hap1 | 1,002 | 1,002 | 1,120,955,546 | 1,120,955,546 | 100.00% |
| 500 Kbp | hap2 | 1,409 | 1,409 | 1,717,623,460 | 1,717,623,460 | 100.00% |
| 500 Kbp | Primary | 1,249 | 1,249 | 2,259,578,994 | 2,259,578,994 | 100.00% |
| 1 Mbp | hap1 | 395 | 395 | 693,085,680 | 693,085,680 | 100.00% |
| 1 Mbp | hap2 | 612 | 612 | 1,154,774,324 | 1,154,774,324 | 100.00% |
| 1 Mbp | Primary | 719 | 719 | 1,874,646,815 | 1,874,646,815 | 100.00% |
| 2.5 Mbp | hap1 | 53 | 53 | 191,260,774 | 191,260,774 | 100.00% |
| 2.5 Mbp | hap2 | 111 | 111 | 401,762,047 | 401,762,047 | 100.00% |
| 2.5 Mbp | Primary | 259 | 259 | 1,153,662,756 | 1,153,662,756 | 100.00% |
| 5 Mbp | hap1 | 8 | 8 | 49,076,632 | 49,076,632 | 100.00% |
| 5 Mbp | hap2 | 11 | 11 | 73,831,521 | 73,831,521 | 100.00% |
| 5 Mbp | Primary | 74 | 74 | 518,510,028 | 518,510,028 | 100.00% |
| 10 Mbp | hap1 | — | — | — | — | — |
| 10 Mbp | hap2 | 1 | 1 | 10,891,573 | 10,891,573 | 100.00% |
| 10 Mbp | Primary | 7 | 7 | 89,462,062 | 89,462,062 | 100.00% |

Gene completeness (compleasm)

| | hap1 | hap2 | Primary |
|---|---|---|---|
| compleasm version | 0.2.10 | 0.2.10 | 0.2.10 |
| Lineage dataset | arachnida_odb12 | arachnida_odb12 | arachnida_odb12 |
| Lineage creation date | 2026-05-22 | 2026-05-22 | 2026-05-22 |
| Genomes in lineage | 34 | 34 | 34 |
| Number of BUSCOs (N) | 1,123 | 1,123 | 1,123 |

| Category | hap1 | hap2 | Primary |
|---|---:|---:|---:|
| S: Complete, single-copy | 89.40% (1,004) | 80.68% (906) | 75.33% (846) |
| D: Complete, duplicated | 4.63% (52) | 16.83% (189) | 24.22% (272) |
| F: Fragmented | 1.96% (22) | 1.51% (17) | 0.27% (3) |
| I | 0.00% (0) | 0.00% (0) | 0.00% (0) |
| M: Missing | 4.01% (45) | 0.98% (11) | 0.18% (2) |
| N: Total BUSCOs | 1,123 | 1,123 | 1,123 |

</details>

# 8. Comparison : hifiasm with Hi-C vs without Hi-C

### Assembly contiguity

| Metric | hap1 (+Hi-C) | hap1 (no Hi-C) | hap2 (+Hi-C) | hap2 (no Hi-C) | Primary (+Hi-C) | Primary (no Hi-C) |
|---|---|---|---|---|---|---|
| Contigs | 10,074 | 15,843 | 15,958 | 9,004 | 9,648 | 10,053 |
| Total length (Mb) | 1,861.03 | 2,412.94 | 2,721.20 | 2,132.46 | 2,809.79 | 2,808.72 |
| Max contig (Mb) | 9.03 | 12.80 | 10.89 | 12.57 | 13.70 | 13.70 |
| N50 (Kbp) | 695.98 | 868.64 | 794.75 | 993.67 | 1,861 | 1,835 |
| L50 | 678 | 652 | 844 | 514 | 378 | 384 |
| N90 (Kbp) | 61.42 | 38.91 | 45.88 | 96.89 | 145.39 | 136.04 |
| L90 | 3,642 | 6,201 | 6,055 | 2,820 | 2,166 | 2,239 |
| % in contigs > 50 Kbp | 91.22 | 87.21 | 89.17 | 93.07 | 93.79 | 93.54 |
| Contigs ≥ 1 Mbp | 395 | 549 | 612 | 505 | 719 | 712 |
| Contigs ≥ 10 Mbp | 0 | 2 | 1 | 1 | 7 | 7 |
| GC (%) | 46.20 | 46.25 | 46.30 | 46.26 | 46.27 | 46.27 |

## Gene completeness (compleasm, arachnida_odb12, n = 1,123)

| Category | hap1 (+Hi-C) | hap1 (no Hi-C) | hap2 (+Hi-C) | hap2 (no Hi-C) | Primary (+Hi-C) | Primary (no Hi-C) |
|---|---|---|---|---|---|---|
| Complete (S+D) | 94.03% | 94.74% | 97.51% | 91.01% | 99.55% | 99.47% |
| Single-copy (S) | 89.40% | 77.38% | 80.68% | 81.57% | 75.33% | 74.71% |
| Duplicated (D) | 4.63% | 17.36% | 16.83% | 9.44% | 24.22% | 24.76% |
| Fragmented (F) | 1.96% | 2.14% | 1.51% | 2.32% | 0.27% | 0.27% |
| Missing (M) | 4.01% | 3.12% | 0.98% | 6.68% | 0.18% | 0.27% |


## Gene completeness comparison (reference vs assemblies)

| Category | Reference (GCF_016920785.2)* | hap1 (+Hi-C) | hap1 (no Hi-C) | hap2 (+Hi-C) | hap2 (no Hi-C) | Primary (+Hi-C) | Primary (no Hi-C) |
|---|---|---|---|---|---|---|---|
| Complete (S+D) | 98.8% | 94.03% | 94.74% | 97.51% | 91.01% | 99.55% | 99.47% |
| Single-copy (S) | 93.6% | 89.40% | 77.38% | 80.68% | 81.57% | 75.33% | 74.71% |
| Duplicated (D) | 5.2% | 4.63% | 17.36% | 16.83% | 9.44% | 24.22% | 24.76% |
| Fragmented (F) | 0.1% | 1.96% | 2.14% | 1.51% | 2.32% | 0.27% | 0.27% |
| Missing (M) | 1.1% | 4.01% | 3.12% | 0.98% | 6.68% | 0.18% | 0.27% |
| Tool / lineage | BUSCO 4.1.4, arachnida_odb10 (n = 2,934) | compleasm 0.2.10, arachnida_odb12 (n = 1,123) | same | same | same | same | same |

\*Reference values are from the NCBI genome page. They were generated with a different BUSCO version and lineage dataset than the assemblies, so they are shown for context only and are not directly comparable.

## Key Observations
- The reference is a merged, haploid-style assembly, so its duplication is low (5.2%). Your primary assemblies have ~24% duplicated BUSCOs, which supports retained haplotigs.
- Completeness of the primary assemblies (99.5%) is similar to the reference (98.8%). It is slightly higher, but the gene sets differ, so this should not be over-interpreted.
- Only the hap1 (+Hi-C) assembly has a duplication level (4.63%) close to the reference (5.2%), consistent with cleaner haplotype separation there.

# 8.Genome Size (Reference vs Assemblies)

| Assembly | With Hi-C | Without Hi-C |
|---|---|---|
| Reference 1 (GCF_016920785.2, Pal lab) | - | 2.23 |
| Reference 2 (GCA_031841145.2, IscGN) | 2.51 | - |
| hap1 | 1.86 | 2.41 |
| hap2 | 2.72 | 2.13 |
| Primary | 2.81 | 2.81 |


## Key observations

- Primary assembly is essentially unchanged by Hi-C. Size (~2.81 Gb), N50 (1.86 vs 1.84 Mbp), max contig (13.70 Mb) and BUSCO completeness (99.55% vs 99.47%) are nearly identical.
- **Haplotype assemblies differ most.** With Hi-C, hap1 is 1.86 Gb and hap2 is 2.72 Gb (strongly unbalanced). Without Hi-C they are 2.41 Gb and 2.13 Gb. The combined hap1 + hap2 size is similar (4.58 vs 4.55 Gb).
- **Contiguity of the haplotype assemblies was higher without Hi-C** (N50 869/994 Kbp vs 696/795 Kbp; more contigs ≥ 10 Mbp).
- **BUSCO per haplotype:** Hi-C gave a more complete hap2 (97.51% vs 91.01%; missing 0.98% vs 6.68%). hap1 completeness is similar (94.03% vs 94.74%), but hap1 duplication is much lower with Hi-C (4.63% vs 17.36%), consistent with cleaner phasing of hap1.
- **Primary is not haplotype-resolved.** Its 2.81 Gb length and ~24% duplicated BUSCOs point to retained haplotigs. Purging (e.g., purge_dups) would likely reduce size and duplication.



# 9. Comparison with published Genome
## Comparison with published *Ixodes scapularis* reference genomes (NCBI)

| Metric | Ref 1: ASM1692078v2 (GCF_016920785.2) | Ref 2: IscGN (GCA_031841145.2) | Mine: Primary (+Hi-C) | Mine: Primary (no Hi-C) |
|---|---|---|---|---|
| Assembly level | Scaffold (no assembled chromosomes) | Chromosome (13 autosomes + X + Y) | Contig | Contig |
| Assembly method | hifiasm; purge_dups; Proximo Hi-C | hifiasm v0.16.1; ALLHiC | hifiasm (+Hi-C) | hifiasm (HiFi only) |
| Genome size / total ungapped (Gb) | 2.23 | 2.5 | 2.81 | 2.81 |
| Number of scaffolds | 648 | 584 (569 unplaced) | 9,648 (= contigs) | 10,053 (= contigs) |
| Scaffold N50 | 132.1 Mb | 208.1 Mb | 1.861 Mb | 1.835 Mb |
| Scaffold L50 | 6 | 5 | 378 | 384 |
| Number of contigs | 3,313 | 50,837 | 9,648 | 10,053 |
| Contig N50 | 1.4 Mb | 60.4 kb | 1.861 Mb | 1.835 Mb |
| Contig L50 | 434 | 11,987 | 378 | 384 |
| Largest sequence | not listed | 299.4 Mb (chr 1) | 13.70 Mb | 13.70 Mb |
| GC (%) | 46 | 46 | 46.27 | 46.27 |
| Genome coverage | 41x | 713.1x | not stated | not stated |
| Sequencing | PacBio HiFi; Hi-C | PacBio HiFi; Illumina NovaSeq | PacBio HiFi + Hi-C | PacBio HiFi |
| BUSCO complete | 98.8% (BUSCO 4.1.4, arachnida_odb10, n = 2,934) | not on NCBI page | 99.55% (compleasm, arachnida_odb12, n = 1,123) | 99.47% (compleasm, arachnida_odb12, n = 1,123) |
| BUSCO duplicated | 5.2% | not on NCBI page | 24.22% | 24.76% |

## Key Observations
- **Ref 1 used the same core pipeline as you.** It was built with hifiasm, followed by purge_dups and Hi-C scaffolding. Its contig N50 (1.4 Mb) is close to your primary contig N50 (~1.8 Mb), so your contig-level result is on par with a published assembly.
- **Size and duplication are the main difference from Ref 1.** Ref 1 is 2.2 Gb with 5.2% duplicated BUSCOs and 3,313 contigs. Your primaries are 2.81 Gb with ~24% duplicated BUSCOs and ~10,000 contigs. The ~0.6 Gb excess and the high duplication point to uncollapsed haplotigs. Running purge_dups should bring size, contig count and duplication closer to Ref 1.
- **Scaffolding is the main difference from both references.** Ref 1 reaches a scaffold N50 of 132.1 Mb and IscGN 208.1 Mb. Your contig-level N50 is ~1.8 Mb, about 70 times smaller than Ref 1 and 110 times smaller than IscGN. Your assemblies are unscaffolded, so Hi-C scaffolding (Juicebox/YaHS, Option 3) would close this gap.
- **IscGN has the best chromosome-scale structure but poor contigs.** Its 15 chromosomes and N50 of 208.1 Mb come from ALLHiC scaffolding. Its contig N50 is only 60.4 kb, with 50,837 contigs and a contig L50 of 11,987. Your assemblies are far more contiguous at the contig level, and IscGN is far better scaffolded. IscGN is also larger (2.5 Gb), and 569 of its 584 scaffolds are unplaced.
- **Hi-C vs no Hi-C.** Your two primaries are nearly identical. In hifiasm, Hi-C is used for phasing, not scaffolding, so any benefit shows up in the hap1/hap2 assemblies.
- **BUSCO caveat.** The reference and your values use different tools and lineage versions (BUSCO 4.1.4 odb10 vs compleasm odb12). Compare them only as a broad indication of high completeness. A fair test would rerun compleasm with arachnida_odb12 on both references.

# 10. Reflection
**Question and answer.** I asked whether adding Hi-C to hifiasm improves the *Ixodes scapularis* assembly compared with HiFi-only. For the primary assembly, it does not: N50 was 1.861 vs 1.835 Mbp, total size 2.81 Gb in both, and BUSCO completeness 99.55% vs 99.47%. The effect shows up only in the haplotype assemblies. hap1 duplication fell from 17.36% to 4.63%, and hap2 completeness rose from 91.01% to 97.51% (missing 6.68% → 0.98%). But the haplotypes became more unbalanced (1.86 vs 2.72 Gb, against 2.41 vs 2.13 Gb without Hi-C) and less contiguous (hap1 N50 696 vs 869 Kbp). So Hi-C improved haplotype quality unevenly, at some cost in contiguity.

**Comparison and evaluation.** I made two comparisons: with vs without Hi-C, and my primaries vs the published references. My primaries have contig N50 of about 1.8 Mbp, versus 1.4 Mb for GCF_016920785.2 and 60.4 kb for IscGN, so contiguity is competitive with published work. However, 24% duplicated BUSCOs and 2.81 Gb (vs 2.2 Gb) show that haplotigs were not purged. The lack of scaffolding leaves my N50 about 70 times below Ref 1's scaffold N50 (132.1 Mb).

**Weakest part.** The Hi-C data (SRR18358741) comes from the IscGN project, while the HiFi reads are from the Pal lab. Different individuals mean the Hi-C may not phase my HiFi reads well, which could explain the unbalanced haplotypes. I cannot separate a Hi-C effect from a sample-mismatch effect. Also, the reference BUSCO values (BUSCO 4.1.4, arachnida_odb10, n = 2,934) are not comparable to my compleasm odb12 values (n = 1,123), so that comparison is context only.

**Strongest part.** The with-vs-without-Hi-C comparison is controlled: same HiFi reads, same tools and the same metrics (BBMap stats and compleasm) for all six assemblies. This makes the differences between the haplotype assemblies interpretable.

**Changes from the November 19 plan.** The plan assumed Hi-C would be available in the Pal-lab BioProject (PRJNA678334). It was not, so I had to use external Hi-C data. This taught me to check data provenance before building a plan, because a plan that depends on matched data can fail when the data does not match. [Add any scope reductions you made for scaffolding or annotation.]

**Next step.**
1. Run purge_dups on the primary assembly to reduce size and duplication toward the reference.
2. Rerun compleasm with arachnida_odb12 on both references for a fair comparison.
3. Scaffold with YaHS and Juicebox (Option 3) to close the scaffold N50 gap.
4. Test whether Hi-C from the same individual as the HiFi reads gives more balanced haplotypes.