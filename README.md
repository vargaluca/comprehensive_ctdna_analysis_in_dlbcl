# Phased variant and ctDNA fragment filtering tool
_Created as part of the the **Integrative genomic and fragmentomic analysis of cell-free DNA in DLBCL reveals locus- and patient-specific fragmentation patterns associated with progression-free survival** article._

This tool is designed with minimal requirements in mind, so that analysis can be performed without the installation of specialised tools. The scripts utilise data from bam files to determine the allelic orientation of variant pairs in close proximity, such as MD tags and sequence patterns to identify cis-occurring variant pairs. The tool gathers variants in <170bp distance - the approximate length of cfDNA fragments, determines allelic orientation, recalls PVs from corresponding cfDNA bam files, and extracts ctDNA fragments to a separate bam file.

Separate processes can create
- unfiltered PV file (all potential PVs) - *call, only-call*
- filtered PV file (only true PVs) - *call, only-filter*
- recalled PV file (identified PVs recalled from cfDNA file) - *recall*
- ctDNA fragments bam (bam file containing only PV-containing fragments) - *extract*

Options:
```
    -h, --help                show brief help
    -p, --process             'call', 'only-call', 'only-filter', 'extract', 'recall'
    -i, --input               specify input variants csv file
    -b, --bam                 specify corresponding input bam file
    -o, --outdir              specify output directory
    -t, --ct-variants         specify ctdna variants file
    -m, --mode                0, 1, 2 variant requirements for recall function
```

## Software requirements:
- samtools (developed with: v1.23)
- Rscript (developed with: v4.4.1)
- R packages: dplyr, readr

## Installation:
It is recommended to use the associated docker image:
```
docker pull lutstree/phased_variant_capture_tool:v1
```
*note for docker desktop app on Apple silicon: set file sharing implementation to gRPC FUSE, as VirtioFS fails to read newly written files*

It is also possible to use the phased_variants.sh script on its own. In this case, paths to dependencies (samtools, Rscript) need to be specified in the provided config.sh file.

## Data processing:

For processing, a pre-filtered variant list must be supplied in the correct format (the script will fail with missing data and/or a different order).
Example input file (comma-delimited csv):

| chromosome | gene | entrez_id | position | reference_allele | tumor_allele | flanking_bps | t_depth | t_ref_count | t_alt_count |
|------------|------|-----------|----------|------------------|--------------|--------------|---------|-------------|-------------|
| chr3 | BCL6 | 604 | 187442528 | C | A | CCA | 95 | 91 | 4 |
| chr3 | BCL6 | 604 | 187443812 | G | T | GGC | 114 | 110 | 4 |
| chr3 | BCL6 | 604 | 187444954 | G | A | GGG | 137 | 133 | 4 |
| chr3 | BCL6 | 604 | 187444998 | C | A | CCC | 56 | 52 | 4 |
| chr3 | BCL6 | 604 | 187445002 | G | A | AGA | 65 | 61 | 4 |
| chr3 | BCL6 | 604 | 187446453 | C | T | CCC | 81 | 78 | 3 |
| chr3 | BCL6 | 604 | 187446535 | C | T | CCG | 88 | 82 | 6 |
| chr3 | BCL6 | 604 | 187448857 | C | A | TCA | 142 | 138 | 4 |
| chr3 | BCL6 | 604 | 187451862 | A | T | CAC | 55 | 51 | 4 |
| chr3 | BCL6 | 604 | 187451865 | G | A | TGT | 54 | 48 | 6 |
| chr3 | BCL6 | 604 | 187451913 | C | T | CCG | 7 | 6 | 1 |
| chr3 | BCL6 | 604 | 187453978 | C | T | TCC | 112 | 108 | 4 |
| chr3 | BCL6 | 604 | 187457523 | G | A | CGT | 113 | 107 | 6 |
| chr3 | BCL6 | 604 | 187458718 | G | A | GGT | 94 | 90 | 4 |
| chr3 | BCL6 | 604 | 187461920 | T | G | ATA | 90 | 47 | 43 |


For example, the third and fourtn BCL6 variants in this table are potential phased variants, as they are <170 bp distance. The *call* process will piece together an unfiltered list of variant pairs that can be called from the respective bam file. The *filter* process then searches the patterns created by *call*: 

- a search pattern to find likely fragments (GAG.........................................CAC)\
The pattern will use flanking bases altered to include mutations and the number of wildcards between them.

- an MD-tag pattern (G43C)\
This confirms that the fragments retrieved by the mutation patterns are results of mutation and not wild-type sequences captured by mistake.
Results of the capture can be output into a separate bam file containing only ctDNA fragments by using *extract*, and can be validated manually using IGV if needed.

## Processes:
### call
Outputs two csv files:
- unfiltered: containing all potential PV pairs
- filtered: only containing true PVs confirmed from corresponding bam files

Parameters: 
- input (-i): csv file with pre-filtered variants in the correct format (see example csv)
- bam (-b): corresponding bam file from which variant calling was performed
- outdir (-o): directory where output files are saved
```
bash phased_variants.sh -p call -i /data/variants.csv -b /data/tissue.bam -o /data/outfolder
```
### recall
Recalls identified PV pairs from corresponding cfDNA bam file and creates an output csv file with variant pairs.

Parameters:
- input (-i): csv file containing filtered PVs created by the *call* function
- bam (-b): cfDNA bam file from which PVs are searched
- ctDNA (-t): csv file with pre-filtered variants called from the cfDNA bam file in the correct format (see example csv)
- outdir (-o): directory where output files are saved
- mode (-m, optional): requires 0, 1, 2 variants identified from the ctDNA variants csv file (default: 1)
```
bash phased_variants.sh -p recall -i /data/filtered_pv.csv -b /data/cfdna.bam -t /data/cfdna_variants.csv -o /data/outfolder -m 1
```

### extract
Creates bam file only containing reads with identified PV pairs from the cfDNA sample

Parameters:
- input (-i): csv file containing PVs created by the *recall* function
- bam (-b): cfDNA bam file from which PVs are searched
- outdir (-o): directory where output files are saved
```
bash phased_variants.sh -p extract -i /data/recalled_pv.csv -b /data/cfdna.bam -o /data/outfolder
```

### only-call
Outputs a csv file with potential phased variant pairs\
(has not been checked for allelic position)

Parameters:
- input (-i): csv file with pre-filtered variants in the correct format (see example csv)
- outdir (-o): directory where output files are saved
```
bash phased_variants.sh -p only-call -i /data/variants.csv -o /data/outfolder
```

### only-filter
Outputs a filtered PV file checked for allelic positions\
(only works with one already existing unfiltered file created by either the *call* or *only-call* function)

Parameters:
- input (-i): unfiltered pv csv 
- bam (-b): corresponding bam file from which variant calling was performed
- outdir (-o): directory where output files are saved
```
bash phased_variants.sh -p only-filter -i /data/unfiltered_pv.csv -b /data/tissue.bam -o /data/outfolder
```

