# Data Download
Directory for the data
```bash
mkdir /lustre/isaac24/proj/UTK0505/saryal4/test4

conda create -c bioconda -n sra sra-tools
conda activate sra

mkdir ncbi_data
cd ncbi_data
```

## Hi-Fi Reads from Pal lab
Making directories for HiFi reads.
```bash
mkdir hifi_reads
cd hifi_reads
```

Checking all SRAs are working before starting download.

```bash
srapath SRR13103088
sra-stat --quick SRR13103088

srapath SRR13103089
sra-stat --quick SRR13103089

srapath SRR13103090
sra-stat --quick SRR13103090

srapath SRR13103091
sra-stat --quick SRR13103091
```
Slurm file to download the HiFi reads from NCBI.
```bash
nano hifi_reads.qsh

#!/bin/bash
#SBATCH --job-name hifi_reads
#SBATCH --nodes=1
#SBATCH --cpus-per-task=10
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=02:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=saryal4@vols.utk.edu

# Activate the conda environment
eval "$(conda shell.bash hook)"
conda activate sra

# Pal-lab Genome (GCF_016920785.2)
# HiFi sequencing of Ixodes Scapularis Ultra low Input
prefetch SRR13103088
fasterq-dump SRR13103088

prefetch SRR13103089
fasterq-dump SRR13103089

# HiFi sequencing of Ixodes Scapularis low Input
prefetch SRR13103090
fasterq-dump SRR13103090

prefetch SRR13103091
fasterq-dump SRR13103091

# Compress
pigz *.fastq 

# Clean up the large temporary directories left behind
rm -rf SRR13103088 SRR13103089 SRR13103090 SRR13103091

# Rename read files to have meaningful names
mv SRR13103088.fastq.gz Pal_Lab_Ix_scap_uli_HiFi88.fq.gz
mv SRR13103089.fastq.gz Pal_Lab_Ix_scap_uli_HiFi89.fq.gz
mv SRR13103090.fastq.gz Pal_Lab_Ix_scap_low_HiFi90.fq.gz
mv SRR13103091.fastq.gz Pal_Lab_Ix_scap_low_HiFi91.fq.gz

```


## Hi-C_reads from Gulia-Nuss Ixodes scapularis MGN assembly
Making directories for Hi-C reads.
```bash
cd /lustre/isaac24/proj/UTK0505/saryal4/test4/ncbi_data
mkdir Hi-C_reads

nano hi-c_reads.qsh
```

Slurm file to download the hi-c reads from NCBI
```bash
#!/bin/bash
#SBATCH --job-name hi-c_reads
#SBATCH --nodes=1
#SBATCH --cpus-per-task=10
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=campus
#SBATCH --qos=campus
#SBATCH --time=04:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=saryal4@vols.utk.edu

# Activate the conda environment
eval "$(conda shell.bash hook)"
conda activate sra

#Ixodes scapularis Genome sequencing (SRR18358741) from IscGN genome (GCA_031841145.2) 
#Hi-C/Chicago, Illumina NovaSeq 6000, Paired-end
prefetch SRR18358741
fasterq-dump SRR18358741

# Compress
pigz *.fastq 

# Clean up the large temporary directories left behind
rm -rf SRR18358741

# Rename read files to have meaningful names
mv SRR18358741_1.fastq.gz Isc_GN_Hi-C_Chicago_1.fq.gz
mv SRR18358741_2.fastq.gz Isc_GN_Hi-C_Chicago_2.fq.gz
```

## Other Reads from Pal lab
Making directories for other reads.
```bash
mkdir other_reads
nano other_reads.qsh
```
Slurm file to download allother reads.
```
#!/bin/bash
#SBATCH --job-name other_reads
#SBATCH --nodes=1
#SBATCH --cpus-per-task=10
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=campus
#SBATCH --qos=campus
#SBATCH --time=04:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=saryal4@vols.utk.edu

# Activate the conda environment
eval "$(conda shell.bash hook)"
conda activate sra

#Illumina NovaSeq from pal lab
prefetch SRR13103093 --max-size 100G
fasterq-dump SRR13103093

# Compress
pigz *.fastq 

# Clean up the large temporary directories left behind
rm -rf SRR13103093

# Rename read files to have meaningful names
mv SRR13103093.fastq.gz Pal_Lab_Ix_scap_ILM.fq.gz

#Iso-Seq high-quality (HQ) transcripts from pal lab
prefetch SRR13103092
fasterq-dump SRR13103092

# Compress
pigz *.fastq 

# Clean up the large temporary directories left behind
rm -rf SRR13103092

# Rename read files to have meaningful names
mv SRR13103092.fastq.gz Pal_Lab_Ix_scap_IsoSeq_hq_transcripts.fq.gz

#Iso-Seq HiFi from pal lab
prefetch SRR13103094
fasterq-dump SRR13103094

# Compress
pigz *.fastq 

# Clean up the large temporary directories left behind
rm -rf SRR13103094

# Rename read files to have meaningful names
mv SRR13103094.fastq.gz Pal_Lab_Ix_scap_IsoSeq_HiFi.fq.gz
```

## Reference Assembly

Making conda Environment to download the genome for reference. 
```bash
conda create -n cli -c conda-forge ncbi-datasets-cli -y
conda activate cli
```

Pal-lab reference genome assembly
```bash
mkdir pal-lab-assembly
datasets download genome accession GCF_016920785.2 --include genome,gff3 --filename Pal-lab.zip
unzip Pal-lab.zip
```

Gulia-Nuss Ixodes scapularis MGN assembly
```bash
mkdir Isc-GN-assembly
datasets download genome accession GCA_031841145.2 --include genome,gff3 --filename Isc-GN-Assembly.zip
unzip Isc-GN-Assembly.zip

```

