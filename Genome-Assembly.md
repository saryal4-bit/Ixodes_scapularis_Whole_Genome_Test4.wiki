# Preparation

Conda Environment
```bash
conda create -n assembly fastp fastplong hifiasm oatk samtools gfatools bbmap

# Environment for compleasm because it clashes with oatk.
conda create -n compleasm compleasm
```
Directory
```bash
mkdir /lustre/isaac24/proj/UTK0505/saryal4/test4/assembly
cd assembly

```
# 1. Read Trimming
Linking the Hifi reads
```bash
#Hifi Reads
ln -s ../ncbi_data/hifi_reads/*.fq.gz

#Hi-C reads
ln -s ../ncbi_data/hi-c_reads/*.fq.gz
```
Trimming the short reads

```bash

```
