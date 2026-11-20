Data Download

Conda Environment
```bash
conda create -n assembly fastp fastplong hifiasm oatk samtools gfatools bbmap

# Environment for compleasm because it clashes with oatk.
conda create -n compleasm compleasm
```

Directory for the data
```bash
mkdir /lustre/isaac24/proj/UTK0505/saryal4/test4

conda create -c bioconda -n sra sra-tools
conda activate sra

mkdir ncbi_data
cd ncbi_data
```


# Hi-Fi Reads from Pal lab
```bash
mkdir hifi_reads
cd hifi_reads

#Checking all SRAs are working
srapath SRR13103088
sra-stat --quick SRR13103088

srapath SRR13103089
sra-stat --quick SRR13103089

srapath SRR13103090
sra-stat --quick SRR13103090

srapath SRR13103091
sra-stat --quick SRR13103091
```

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
Question from Previous Step "How to know how much time requires"


# Hi-C_reads from Gulia-Nuss Ixodes scapularis MGN assembly

```bash
cd /lustre/isaac24/proj/UTK0505/saryal4/test4/ncbi_data
mkdir Hi-C_reads

nano hi-c_reads.qsh
```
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


Other Reads from Pal lab
```bash
mkdir Other_reads

#Illumina NovaSeq from pal lab
prefetch SRX9548589
fasterq-dump SRX9548589

# Compress
pigz *.fastq 

# Clean up the large temporary directories left behind
rm -rf SRX9548589

# Rename read files to have meaningful names
mv SRX9548589.fastq.gz Pal_Lab_Ix_scap_ILM.fq.gz

#Iso-Seq high-quality (HQ) transcripts from pal lab
prefetch SRX9548586
fasterq-dump SRX9548586

# Compress
pigz *.fastq 

# Clean up the large temporary directories left behind
rm -rf SRX9548586

# Rename read files to have meaningful names
mv SRX9548586.fastq.gz Pal_Lab_Ix_scap_IsoSeq_hq_transcripts.fq.gz

#Iso-Seq HiFi from pal lab
prefetch SRX9548585
fasterq-dump SRX9548585

# Compress
pigz *.fastq 

# Clean up the large temporary directories left behind
rm -rf SRX9548585

# Rename read files to have meaningful names
mv SRX9548585.fastq.gz Pal_Lab_Ix_scap_IsoSeq_HiFi.fq.gz
```

Refrence Assembly

Pal-lab reference genome
```bash
#Pal-Assembly
prefetch GCF_016920785.2
fasterq-dump GCF_016920785.2

# Compress
pigz *.fastq 

# Clean up the large temporary directories left behind
rm -rf GCF_016920785.2

# Rename read files to have meaningful names
mv GCF_016920785.2.fastq.gz Pal-lab_reference_genome.fq.gz
```

Gulia-Nuss Ixodes scapularis MGN assembly
```bash
#Isc-GN-Assembly
prefetch GCA_031841145.2
fasterq-dump GCA_031841145.2

# Compress
pigz *.fastq 

# Clean up the large temporary directories left behind
rm -rf GCA_031841145.2

# Rename read files to have meaningful names
mv GCA_031841145.2.fastq.gz Isc-GN-Assembly.fq.gz
```
