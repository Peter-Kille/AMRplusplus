# Resistome and gene counts on Slurm

A plain Slurm version of the AMR++ resistome analysis, built on the same design as [metagenomic_slurm](https://github.com/Peter-Kille/metagenomic_slurm) (its [PIPELINE_GUIDE.md](https://github.com/Peter-Kille/metagenomic_slurm/blob/main/PIPELINE_GUIDE.md) explains the driver job, `run()` and the done markers). Nextflow is not needed.

It does the QC of `metagenomic_slurm`, maps the trimmed reads with **BWA and KMA side by side**, and counts read pairs:

- against **MEGARes**: per gene, group, mechanism, class and type, with SNP verification
- against **your own genes**: per gene and per taxonomic level, from a FASTA file and a taxonomy file

```mermaid
flowchart LR
    R["1 rename"] --> Q["2A FastQC<br/>2B fastp<br/>2C FastQC"]
    R --> D["3A containers<br/>3B check files,<br/>build indexes"]
    Q --> G(["wait for both"])
    D --> G
    G --> B["4A BWA"]
    G --> K["4B KMA"]
    B --> C["5A count genes and levels"]
    K --> C
    C --> S["5B SNP verification<br/>(MEGARes)"]
    S --> M["6 tables, BWA vs KMA<br/>X MultiQC"]
```

## Quick start

```bash
cd AMRplusplus/resistome_slurm

# once, on the login node: the SNP verification tool (skip this if bin/AmrPlusPlus_SNP is already there)
git clone --depth 1 https://github.com/Microbial-Ecology-Group/AmrPlusPlus_SNP.git ../bin/AmrPlusPlus_SNP

# resistome only, raw reads in ./raw_data
./deploy.sh -n run1 -p epyc

# resistome and your own genes, from reads that metagenomic_slurm has already trimmed
./deploy.sh -n run1 -p epyc -t /path/to/metagenomic_slurm/work/3B-trim -g genes.fasta -x taxonomy.tsv

# only your own genes, with stricter filters
./deploy.sh -n run2 -p epyc -w work_run2 -t /path/to/trimmed -G -g genes.fasta -x taxonomy.tsv -i 0.9 -q 0.8
```

Follow a run with `tail -f work/0-log/0_driver_<jobid>.out`. If a stage fails, fix the cause and give the same command again: finished stages are skipped. `./deploy.sh -h` lists all options.

## Your own genes

**FASTA (`-g`)**: nucleotide sequences. The sequence ID is the header up to the first space, and must be unique.

**Taxonomy (`-x`)**: a tab- or comma-separated text file with one line per sequence. Two layouts work.

One column per rank, with a header line. The optional `gene` column groups the same gene from different organisms, which adds a table per gene name:

```text
id        gene   domain     phylum           class                 order              family              genus          species
amoA_001  amoA   Bacteria   Pseudomonadota   Betaproteobacteria    Nitrosomonadales   Nitrosomonadaceae   Nitrosomonas   Nitrosomonas europaea
```

Or a single lineage column, as in GTDB, SILVA or QIIME files (no header line needed):

```text
amoA_001  d__Bacteria;p__Pseudomonadota;c__Betaproteobacteria;o__Nitrosomonadales;f__Nitrosomonadaceae;g__Nitrosomonas;s__Nitrosomonas europaea
```

- **One line per organism** also works: put the organism name in the first column, as it is written in the FASTA headers (`[Nitrosomonas europaea]`, `OS=Nitrosomonas europaea`, or directly after the ID).
- **Other levels** are fine. Any column names are used as levels, in the order given, so a table of `pathway`, `enzyme` works as well.
- **Gaps** are named after the last known rank (`unclassified_Nitrosomonadaceae`), so each level adds up to the same reads. Sequences without a taxonomy line are counted as `unclassified`.
- **Check** `outdir/<run>/<genes>/<genes>.report.txt`. It lists the levels, unmatched sequences, and identical sequences with different lineages.

## Results

In `outdir/<run>/<database>/`, where the database is `megares` or the name of your FASTA file (change it with `-d`). Every table has one column per sample.

| File | Contents |
|---|---|
| `*_bwa_gene_counts.tsv`, `*_kma_gene_counts.tsv` | Read pairs per gene, with gene length and lineage |
| `*_<level>_counts.tsv` | Read pairs per level: `type` to `group` for MEGARes, `domain` to `species` for a taxonomy |
| `*_genename_counts.tsv` | Read pairs per gene name (if the taxonomy file has a `gene` column) |
| `*_gene_breadth.tsv` | Fraction of each gene covered by reads |
| `*_SNPconfirmed_*` | MEGARes counts after SNP verification |
| `*_analytic_matrix.csv` | Gene counts in the format of the AMR++ Nextflow pipeline |
| `*_bwa_vs_kma.tsv` | BWA and KMA counts next to each other |
| `*_mapping_summary.tsv` | Read pairs after trimming, read pairs counted, genes found. Use it to normalise |
| `kma_res/` | KMA's own table per sample: identity, coverage and depth per gene |

The BAM files, and KMA's consensus sequences (`.fsa`), are in `work/4-mapping/<database>/<aligner>/`.

## How reads are counted

- **A read pair counts once.** If its two reads hit different genes, both genes get a count, unless they are the same gene in name (`gene` column) or the same MEGARes group. Gene counts are identical to those of `bin/alignment_analyzer.py` at the AMR++ default settings, except that a `gene` column can merge such pairs.
- **Levels.** For a taxonomy, a pair counts once per taxon at each level. For MEGARes, levels are the sum of the gene counts, as is usual for AMR++.
- **BWA or KMA?** When a read fits several near-identical genes equally well, BWA picks one at random and KMA picks the gene best supported by all reads. BWA therefore finds many more genes, most with few reads, while the totals and the higher levels agree. For counts per gene or species, prefer KMA. If you use BWA for them, look at `reads_mapq0` in `work/5-counts/<database>/bwa/<sample>.coverage.tsv`: the reads that BWA could not place uniquely.
- **Filters are off by default**, as in AMR++. For your own genes, a good starting point is `-i 0.9 -q 0.8`: at least 90% identity over at least 80% of the read. `-f 0.5` also requires half of the gene to be covered.
- **`-m` (mapping quality)** only makes sense with `-a bwa`, because KMA uses a different scale.

## Changing something and running again

Give the same command with the new setting. The driver compares the samples, databases, filters and aligners with the last run in the same work folder, and repeats only the stages that depend on what changed. New filters, for example, only repeat the counting. For a second gene set, either rerun with the new `-g`/`-x`, or keep both by using a new `-n` and `-w` with `-t work/2B-trim`, which skips the QC.

If you edit a module script, delete its marker (`rm work/.done_<stage>`) and those of the stages after it.

## Set-up notes

- **Software.** FastQC, fastp, MultiQC and Apptainer are modules, listed in `config/programs`. BWA, samtools, python and KMA come from the two containers that the Nextflow pipeline uses. Step 3A looks for them in `/mnt/ecotox/GROUP-smbpk/resources/containers/` (`amrplusplus_4.0.0.sif`, `kma_1.7.2.sif`), then in the Nextflow `work/` folder, and otherwise downloads them once into `singularities/`.
- **Queue limits.** Every array task counts towards the submit limit: 100 on `epyc_bigram`, 500 on `epyc`. Up to 47 samples on `epyc_bigram`, or 240 on `epyc`, BWA and KMA run side by side; above that they run one after the other. The driver stops with a message if there are more samples than the queue takes (95 and 480).
- **Resources** are at the top of each script in `modules/`.
- **Paths** may not contain spaces, commas or colons.
- **Host reads** are not removed, the same as `--pipeline resistome` in the Nextflow version.
