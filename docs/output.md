# nf-core/genephylo: Output

## Introduction

This document describes the output produced by the pipeline. The MultiQC report summarises the number of sequences kept at each step for each gene, the run parameters and the software versions.

The directories listed below will be created in the results directory after the pipeline has finished. All paths are relative to the top-level results directory. Gene files are named after the gene's `id` in the samplesheet (`<gene>` below).

Sequences are renamed `SPECIES|GENE|ACCESSION` once their species is known (from `initial/<gene>_filtered.fasta` onwards), where `SPECIES` is the species code (see the [usage documentation](usage.md#species-tree)).

## Pipeline overview

The pipeline is built using [Nextflow](https://www.nextflow.io/) and processes data using the following steps:

- [BLAST search](#blast-search) - BLAST database, hits and their sequences
- [Initial sequences and gene tree](#initial-sequences-and-gene-tree) - Renamed sequences, coding sequences, initial alignment and tree
- [Orthogroups](#orthogroups) - Reconciled gene tree and the seed gene's orthogroup
- [Isoform selection](#isoform-selection) - One isoform per species in the orthogroup (skipped with `--skip_isoform_selection`)
- [Final alignment and tree](#final-alignment-and-tree) - Codon-aware alignment and maximum-likelihood tree
- [SeqKit stats](#seqkit-stats) - Number and length of the sequences kept at the main steps
- [MultiQC](#multiqc) - Aggregate report describing results and QC from the whole pipeline
- [Pipeline information](#pipeline-information) - Report metrics generated during the workflow execution

### BLAST search

<details markdown="1">
<summary>Output files</summary>

- `blast/`
  - `BLASTDB/`: the BLAST database with `--blastdb_option update` (downloaded) or `build` (built from `--blastdb_build`), only with `--save_blastdb`. A downloaded NCBI database can be very large.
  - `taxdb/`: NCBI's BLAST taxonomy files (`taxdb.btd`, `taxdb.bti`), when they were downloaded separately from the database, only with `--save_blastdb`. Can be reused offline with `--blastdb_taxdb`.
  - `<gene>.txt`: BLAST hits of the seed sequence, tabular (`sseqid staxids sscinames`).
  - `<gene>_accessions.txt`: accessions of the hits, one per line.
  - `<gene>.fasta`: sequences of the hits, retrieved from the database.

</details>

[BLAST+](https://blast.ncbi.nlm.nih.gov/) searches each seed sequence against the database with `blastn` (nucleotide seed) or `tblastn` (protein seed, detected from its letters), and `blastdbcmd` retrieves the full sequences of the hits.

### Initial sequences and gene tree

<details markdown="1">
<summary>Output files</summary>

- `initial/`
  - `<gene>_uniq.fasta`, `<gene>_uniq.log`: hit sequences without duplicate sequences ([SeqKit](https://bioinf.shenwei.me/seqkit/) `rmdup`), and its log.
  - `<gene>_filtered.fasta`: sequences renamed `SPECIES|GENE|ACCESSION`, keeping one copy of identical sequences within a species.
  - `<gene>_speciescodes.txt`: scientific name and species code of each species. Codes must match the leaves of `--species_tree`.
  - `<gene>_orfs/longorfs/`: open reading frames found by [TD2](https://github.com/Markusjsommer/TD2) `LongOrfs` (`longest_orfs.cds`, `.pep` and `.gff3`).
  - `<gene>_clean.fasta`: the longest ORF of each sequence, with cleaned sequence names.
  - `<gene>_mafft.fas`: initial alignment of the coding sequences ([MAFFT](https://mafft.cbrc.jp/alignment/software/)).
  - `<gene>_fasttree.nwk`, `<gene>_fasttree_tree.log`: initial gene tree ([FastTree](http://www.microbesonline.org/fasttree/), GTR model) and its log.

</details>

### Orthogroups

<details markdown="1">
<summary>Output files</summary>

- `orthogroups/`
  - `<gene>_pruned.nwk`: the initial gene tree without the sequences of species missing from the species tree, as given to Treerecs.
  - `<gene>_pruned.log`: sequences removed from the gene tree, as their species is not in the species tree.
  - `<gene>.recphylo.xml`: the initial gene tree reconciled with the species tree ([Treerecs](https://project.inria.fr/treerecs/)), in recPhyloXML format, with duplication and loss events.
  - `<gene>.nhx`: the same reconciled gene tree in NHX format, each node flagged as a duplication (`D=Y`) or not (`D=N`); the orthogroup is selected from it. Treerecs writes a `> family ...` header line before the tree, which most Newick readers do not accept.
  - `<gene>_orthogroup_ids.txt`: names of the sequences in the seed gene's orthogroup.
  - `<gene>_orthogroup.log`: how the orthogroup was selected in the reconciled tree.
  - `<gene>_reintegrated_ids.txt`: names of the sequences in the orthogroup, with the sequences of missing species added back (unless `--skip_missing_species`).
  - `<gene>_reintegrated.log`: whether each sequence of a missing species was added back to the orthogroup, and why (unless `--skip_missing_species`).
  - `<gene>_orthogroup.fa`: coding sequences of the orthogroup.

</details>

### Isoform selection

<details markdown="1">
<summary>Output files</summary>

- `isoforms/`
  - `<gene>_orthogroup_protein.fasta`: the orthogroup translated to protein ([SeqKit](https://bioinf.shenwei.me/seqkit/) `translate`).
  - `<gene>_isoforms.tsv`: species of each sequence, which [IsoSel](https://gitlab.in2p3.fr/guy.perriere/isosel) uses to group the isoforms of a species.
  - `<gene>_isosel.aln`, `<gene>_isosel.scores`, `<gene>_isosel.log`: IsoSel alignment, isoform scores and log.
  - `<gene>_isosel_filtered.fasta`: the protein sequences IsoSel kept, one per species.
  - `<gene>_isosel_ids.fasta`: names of the kept sequences.
  - `<gene>_isosel_cds.fa`: coding sequences of the kept sequences.

</details>

With `--skip_isoform_selection`, this step does not run and `isoforms/` is not created: every sequence of the orthogroup goes on to the final alignment.

### Final alignment and tree

<details markdown="1">
<summary>Output files</summary>

- `final/`
  - `<gene>_mafft.fas`: alignment of the selected coding sequences ([MAFFT](https://mafft.cbrc.jp/alignment/software/)).
  - `<gene>_mafft_NT.fas`, `<gene>_mafft_AA.fas`: codon-aware alignment refined by [MACSE](https://www.agap-ge2pop.org/macse/), in nucleotides and its translation.
  - `<gene>.treefile`: final maximum-likelihood gene tree, in Newick format ([IQ-TREE](http://www.iqtree.org/)), with the branch supports as node labels (`SH-aLRT/UFBoot` by default; see `--iqtree_alrt`, `--iqtree_ufboot` and `--iqtree_abayes`).
  - `<gene>.tcs`: Transitive Consistency Score of the protein alignment ([T-Coffee](https://tcoffee.org/) TCS), from 0 (unreliable) to 100: overall, for each sequence and for each residue (from 0 to 9).
  - `<gene>_tcs_removed.tsv`: sequences removed from the alignment, with their longest run of residues of TCS 0 to 3 (header only when none is removed). A run of at least `--tcs_low_run` residues (30 by default) marks a likely chimeric sequence, such as a misassembled gene model or an ORF read through into an intron.
  - `<gene>_tcs_filtered_NT.fas`, `<gene>_tcs_filtered_AA.fas`, `<gene>_tcs_filtered.tcs`: when sequences are removed, the alignment of the remaining ones refined again by MACSE, and its TCS. This is the final alignment, used by IQ-TREE.
  - `<gene>.iqtree`: IQ-TREE report, with the substitution model and the tree's log-likelihood.
  - `<gene>.log`: IQ-TREE log, with the percentage of gaps and the composition chi2 test of each sequence.
  - `<gene>.contree`, `<gene>.splits.nex`: consensus tree and support of each split from the ultrafast bootstrap (unless `--iqtree_ufboot 0`).
  - other IQ-TREE files (e.g. `<gene>.mldist`), depending on the options given to IQ-TREE.

</details>

### SeqKit stats

<details markdown="1">
<summary>Output files</summary>

- `stats/`
  - `<gene>_seqkit_stats.tsv`: one row for each step that can change the number of sequences, in pipeline order: longest ORFs, in the initial gene tree (`*_clean`), orthogroup (`*_orthogroup`) and final codon alignment, after isoform selection (`*_mafft_NT`).

</details>

[SeqKit](https://bioinf.shenwei.me/seqkit/) `stats` reports the number of sequences and their lengths in each file. Following one gene across the steps shows where sequences were lost. The tables are also plotted in the MultiQC report, where the rows of each gene are named after the step, in pipeline order: `<gene>_1_initial`, `<gene>_2_orthogroup` and `<gene>_3_final`.

### MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: directory containing parsed statistics from the different tools used in the pipeline.
  - `multiqc_plots/`: directory containing static images from the report in various formats.

</details>

[MultiQC](http://multiqc.info) is a visualization tool that generates a single HTML report summarising all samples in your project. Most of the pipeline QC results are visualised in the report and further statistics are available in the report data directory.

For this pipeline, the report starts with a "Sequences per gene" table: the number of sequences of each gene in the initial gene tree, in the orthogroup and in the final alignment and phylogeny. A gene skipped by the pipeline (see `pipeline_info/skipped_genes.tsv`) has no value after the step where it stopped. The table is also saved as `multiqc_data/multiqc_gene_sequences_table.txt`. The General Statistics table describes the final alignment and phylogeny of each gene: number of sequences, sequences removed for a long run of low TCS, alignment length, highest percentage of gaps in a sequence (a partial or misaligned sequence stands out), Transitive Consistency Score of the alignment and of its least reliable sequence, and number of sequences failing IQ-TREE's composition chi2 test. The report then contains the `seqkit stats` tables, the run parameters, a methods description and the software versions. The pipeline has special steps which also allow the software versions to be reported in the MultiQC output for future traceability. For more information about how to use MultiQC reports, see <http://multiqc.info>.

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report_<date>.html`, `execution_timeline_<date>.html`, `execution_trace_<date>.txt` and `pipeline_dag_<date>.html`, where `<date>` is the start time of the run (or `--trace_report_suffix`).
  - Software versions: `nf_core_genephylo_software_mqc_versions.yml`.
  - Reports generated by the pipeline: `pipeline_report.html` and `pipeline_report.txt`. They will only be present if the `--email` / `--email_on_fail` parameters are used when running the pipeline.
  - Parameters used by the pipeline run: `params_<date>.json`.
  - Genes skipped by the pipeline, with the step and the reason: `skipped_genes.tsv` (header only when no gene is skipped).

</details>

[Nextflow](https://docs.seqera.io/platform-cloud/reports/overview) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.
