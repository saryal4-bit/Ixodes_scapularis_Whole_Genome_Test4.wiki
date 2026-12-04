## 1. What am I doing?

Whole-genome HiFi assembly and Hi-C scaffolding of Ixodes scapularis (~2.2 Gbp), benchmarked against two independently published assemblies of the same species.

* Assemble all four Pal-lab HiFi runs (93.5 Gb, ~42×) with hifiasm (Pal-lab reference (GCF_016920785.2)) → primary contigs.
* Scaffold those contigs with the Hi-C run SRR18358741 from another Gulia-Nuss Hi-C assembly (GCA_031841145.2) (IScGN Genome)
* Curate and visualize the contact map in Juicebox, documenting any manual corrections.
* Evaluate contiguity, completeness, consensus accuracy, and structural agreement against two published references.
* Annotate and compare gene recovery to the RefSeq annotation
* If possible, I will try to compare all three assemblies for my gene of interest.

## 2. The question. What will you be able to say at the end that you can't say now?

* Can I improve the assembly and annotation of the Ixodes scapularis using the Hi-C data from recent one to improve assembly of well established genome?

## 3. Data. Species, accessions/BioProjects, genome sizes, file sizes, assembly quality stats. Where it will live on disk. Confirm you have already located it.

HiFi reads — the assembly input
Accession (EXP) |Accession (Run) | Library | Platform | Spots | Bases | Download
-- | -- |-- | -- | -- | -- | --
SRX9548591 | SRR13103088 |Pal_Lab_Ix_scap_uli_HiFi | Sequel II | 2.6 M | 27.7 Gb | 17.1 GB
SRX9548590 | SRR13103089 |Pal_Lab_Ix_scap_uli_HiFi | Sequel II | 2.4 M | 25.6 Gb | 16.6 GB
SRX9548588 | SRR13103090 |Pal_Lab_Ix_scap_low_HiFi | Sequel II | 2.3 M | 20.5 Gb | 12.9 GB
SRX9548587 | SRR13103091 |Pal_Lab_Ix_scap_low_HiFi | Sequel II | 2.3 M | 19.7 Gb | 12.1 GB

Hi-C Data and Other data
| Accession (EXP) | Accession (EXP) | Type / Description | Bases / Data Volume |
|---|---|---|---|
| SRX14493459|  SRR18358741 |Hi-C/Chicago, Illumina NovaSeq 6000, Paired-end | 274.1 M spots; 78.2 Gb (30.9 GB) |
| SRX9548589 |  SRR13103093  |Illumina NovaSeq | 374.1 M spots; 111.6 Gb (35.9 GB) |
| SRX9548586 |  SRR13103092 |Iso-Seq high-quality (HQ) transcripts | 142 K spots; 337.6 Mb |
| SRX9548585 |  SRR13103094 |Iso-Seq HiFi | 5.4 Gb |
| GCF_016920785.2 |  - |Pal-lab reference genome (FASTA + GFF) | 2.23 Gbp |
| GCA_031841145.2 |  - |Gulia-Nuss *Ixodes scapularis* MGN assembly | 2.47 Gbp |

Location: Can I use our project directory? I need suggestions for this.

## 4. Analyses and tools

I will follow the analysis tools that we used in class.
fastplong, hifiasm — conda, BBMap, Juicebox, compleasm, Helixer, minimap2 

## 5. Fall Back
* I am really new to this. 
* Data size is very high. 

## 6. What I need from you?
* Guidance
* Resources to run the analysis




