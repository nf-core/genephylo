//
// Subworkflow with functionality specific to the nf-core/genephylo pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN     } from '../../nf-core/utils_nfschema_plugin'
include { paramsSummaryMap          } from 'plugin/nf-schema'
include { samplesheetToList         } from 'plugin/nf-schema'
include { completionEmail           } from '../../nf-core/utils_nfcore_pipeline'
include { completionSummary         } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE     } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE   } from '../../nf-core/utils_nextflow_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_INITIALISATION {

    take:
    version           // boolean: Display version and exit
    validate_params   // boolean: Boolean whether to validate parameters against the schema at runtime
    monochrome_logs   // boolean: Do not use coloured log outputs
    nextflow_cli_args //   array: List of positional nextflow CLI args
    outdir            //  string: The output directory where the results will be saved
    input             //  string: Path to input samplesheet
    help              // boolean: Display help message and exit
    help_full         // boolean: Show the full help message
    show_hidden       // boolean: Show hidden parameters in the help message

    main:

    ch_versions = channel.empty()

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE (
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1
    )

    //
    // Validate parameters and generate parameter summary to stdout
    //

    def before_text = ""
    def after_text = ""
    before_text = """
-\033[2m----------------------------------------------------\033[0m-
                                        \033[0;32m,--.\033[0;30m/\033[0;32m,-.\033[0m
\033[0;34m        ___     __   __   __   ___     \033[0;32m/,-._.--~\'\033[0m
\033[0;34m  |\\ | |__  __ /  ` /  \\ |__) |__         \033[0;33m}  {\033[0m
\033[0;34m  | \\| |       \\__, \\__/ |  \\ |___     \033[0;32m\\`-._,-`-,\033[0m
                                        \033[0;32m`._,._,\'\033[0m
\033[0;35m  nf-core/genephylo ${workflow.manifest.version}\033[0m
-\033[2m----------------------------------------------------\033[0m-
"""
    after_text = """${workflow.manifest.doi ? "\n* The pipeline\n" : ""}${workflow.manifest.doi.tokenize(",").collect { doi -> "    https://doi.org/${doi.trim().replace('https://doi.org/','')}"}.join("\n")}${workflow.manifest.doi ? "\n" : ""}
* The nf-core framework
    https://doi.org/10.1038/s41587-020-0439-x

* Software dependencies
    https://github.com/nf-core/genephylo/blob/master/CITATIONS.md
"""
    if (monochrome_logs) {
        before_text = before_text.replaceAll(/\033\[[0-9;]*m/, '')
    }

    command = "nextflow run ${workflow.manifest.name} -profile <docker/singularity/.../institute> --input samplesheet.csv --species_tree species_tree.nwk --outdir <OUTDIR>"

    UTILS_NFSCHEMA_PLUGIN (
        workflow,
        validate_params,
        null,
        help,
        help_full,
        show_hidden,
        before_text,
        after_text,
        command,
        null
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE (
        nextflow_cli_args
    )

    //
    // Custom validation for pipeline parameters
    //
    validateInputParameters()

    //
    // Create channel from input file provided through params.input
    //

    // settings of each gene: its own from the samplesheet or the pipeline's parameters,
    // and a nucleotide or protein seed, searched with blastn or tblastn
    def genes = samplesheetToList(input, "${projectDir}/assets/schema_input.json")
        .collect { meta, fasta -> [ geneSettings(meta) + [ seq_type: seedType(file(fasta)) ], fasta ] }

    // BLAST filters by taxid only with NCBI's taxonomy4blast.sqlite3, which comes with taxdb, not with a names table;
    // a warning rather than an error, as an existing database folder (current) may hold the file
    if (params.blastdb_taxnames && genes.any { meta, _fasta -> meta.blast_taxids }) {
        log.warn("BLAST taxids (--blast_taxids or the blast_taxids column of the samplesheet) need NCBI's taxonomy file taxonomy4blast.sqlite3, which is not downloaded with --blastdb_taxnames: unless the database folder holds it, BLAST will ignore them and search the whole database.")
    }

    channel
        .fromList(genes)
        .set { ch_samplesheet }

    emit:
    samplesheet = ch_samplesheet
    versions    = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {

    take:
    email           //  string: email address
    email_on_fail   //  string: email address sent on pipeline failure
    plaintext_email // boolean: Send plain-text email instead of HTML
    outdir          //    path: Path to output directory where results will be published
    monochrome_logs // boolean: Disable ANSI colour codes in log output
    multiqc_report  //  string: Path to MultiQC report

    main:
    summary_params = paramsSummaryMap(parameters_schema: "nextflow_schema.json")
    def multiqc_reports = multiqc_report.toList()

    //
    // Completion email and summary
    //
    workflow.onComplete {
        if (email || email_on_fail) {
            completionEmail(
                summary_params,
                email,
                email_on_fail,
                plaintext_email,
                outdir,
                monochrome_logs,
                multiqc_reports.isBound() ? multiqc_reports.getVal() : [],
            )
        }

        completionSummary(monochrome_logs)

        skippedGenesSummary(outdir)

    }

    workflow.onError {
        log.error "Pipeline failed. Please refer to troubleshooting docs for common issues: https://nf-co.re/docs/running/troubleshooting"
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
//
// Type of a seed sequence: 'nt' when at least 90% of its letters are A, C, G, T, U or N, else 'aa'
//
def seedType(fasta) {
    def letters = fasta.readLines()
        .findAll { line -> !line.startsWith('>') }
        .join('')
        .toUpperCase()
        .replaceAll(/[^A-Z]/, '')
    if (!letters) {
        error("The seed file ${fasta} holds no sequence.")
    }
    def nucleotides = letters.replaceAll(/[^ACGTUN]/, '').length()
    return nucleotides >= 0.9 * letters.length() ? 'nt' : 'aa'
}

//
// Settings of a gene: the optional columns of the samplesheet, empty ([]) when not given, fall back to the parameter
// of the same name
//
def geneSettings(meta) {
    def species_tree = geneSetting(meta, 'species_tree', params.species_tree ? file(params.species_tree, checkIfExists: true) : null)
    if (!species_tree) {
        error("Gene ${meta.id} has no species tree: give one with --species_tree, or in the species_tree column of the samplesheet.")
    }
    return meta + [
        species_tree:   species_tree,
        // a single taxid is read as a number
        blast_taxids:   geneSetting(meta, 'blast_taxids', params.blast_taxids ?: '').toString(),
        blast_identity: geneSetting(meta, 'blast_identity', params.blast_identity),
        blast_coverage: geneSetting(meta, 'blast_coverage', params.blast_coverage),
        blast_evalue:   geneSetting(meta, 'blast_evalue', params.blast_evalue),
        blast_hits:     geneSetting(meta, 'blast_hits', params.blast_hits)
    ]
}

def geneSetting(meta, name, fallback) {
    return meta[name] == null || meta[name] == [] ? fallback : meta[name]
}

//
// Gene checks: a gene goes on with at least 3 sequences, as IsoSel and IQ-TREE fail with fewer.
// Stub runs write empty files: every gene goes on
//
def fastaNames(fasta) {
    return fasta.readLines()
        .findAll { line -> line.startsWith('>') }
        .collect { line -> line.substring(1).trim().split(/\s+/)[0] }
}

// leaf names of a Newick tree: they follow '(' or ','; [comments] and quotes are dropped
def newickLeaves(tree) {
    def text = tree.text.replaceAll(/\[[^\]]*\]/, '').replace("'", '')
    return text.findAll(/[(,]\s*([^(),:;\s]+)/) { _match, name -> name } as Set
}

// reason to skip a gene before the gene tree, or null: the species missing from the species tree are left out of the
// reconciliation, so only the sequences (SPECIES|GENE|ACCESSION) of the species of the tree are counted
def cdsSkipReason(fasta, species) {
    if (workflow.stubRun) {
        return null
    }
    def n = fastaNames(fasta).count { name -> name.split(/\|/, -1)[0] in species }
    return n < 3 ? "fewer than 3 sequences of species in the species tree after the BLAST search and ORF selection (${n})" : null
}

// reason to skip a gene with fewer than 3 sequences after a step, or null
def countSkipReason(fasta, step) {
    if (workflow.stubRun) {
        return null
    }
    def n = fastaNames(fasta).size()
    return n < 3 ? "fewer than 3 sequences ${step} (${n})" : null
}

// list the genes skipped by GENEPHYLO at the end of a successful run, as their warnings scroll away during a long run
def skippedGenesSummary(outdir) {
    def skipped_genes = file("${outdir}/pipeline_info/skipped_genes.tsv")
    if (workflow.success && skipped_genes.exists()) {
        def skipped = skipped_genes.readLines().drop(1).findAll { line -> line }
        if (skipped) {
            log.warn("${skipped.size()} gene(s) skipped (${skipped_genes}):\n" + skipped.collect { line -> "  " + line.split('\t').join(', ') }.join('\n'))
        }
    }
}

//
// MultiQC custom content: the number of sequences of each gene (rows, by name) at each step (columns, in pipeline
// order), from [ gene, step, count ] items. A gene skipped before a step has no value for it
//
def geneSequencesMultiqc(counts) {
    def columns = [
        initial:    [ 'Initial', 'Sequences retrieved by BLAST with an ORF, in the initial gene tree', '{:,.0f}' ],
        orthogroup: [ 'Orthogroup', "Sequences in the seed gene's orthogroup, with those of species missing from the species tree added back", '{:,.0f}' ],
        final_seqs: [ 'Final', 'Sequences in the final alignment and phylogeny, after isoform selection', '{:,.0f}' ]
    ]
    return ([
        "id: 'gene_sequences'",
        "section_name: 'Sequences per gene'",
        "description: 'Number of sequences of each gene at the steps that can change it. A gene skipped by the pipeline (see <code>pipeline_info/skipped_genes.tsv</code>) has no value after the step where it stopped.'",
        "plot_type: 'table'",
        "pconfig:",
        "    id: 'gene_sequences_table'",
        "    title: 'Sequences per gene'",
        "    col1_header: 'Gene'"
    ] + geneMultiqcData(columns, counts)).join('\n') + '\n'
}

//
// MultiQC General Statistics: the final alignment and phylogeny of each gene, from [ gene, column, value ] items
//
def geneAlignmentMultiqc(values) {
    def columns = [
        final_seqs:         [ 'Sequences', 'Sequences in the final alignment', '{:,.0f}' ],
        tcs_removed:        [ 'TCS removed', 'Sequences removed from the alignment for a long run of residues with a low Transitive Consistency Score (--tcs_low_run), likely chimeric', '{:,.0f}' ],
        sites:              [ 'Sites', 'Length of the final codon alignment, in nucleotides', '{:,.0f}' ],
        max_gaps:           [ 'Max gaps', 'Gaps in the most gapped sequence of the final alignment, in % of the alignment length', '{:,.1f}', "        suffix: '%'\n        max: 100" ],
        tcs:                [ 'TCS', 'Transitive Consistency Score of the protein alignment (T-Coffee), from 0 (unreliable) to 100', '{:,.1f}', "        max: 100" ],
        tcs_min:            [ 'Min TCS', 'Lowest Transitive Consistency Score of a sequence of the protein alignment', '{:,.0f}', "        max: 100" ],
        composition_failed: [ 'Composition failed', 'Sequences failing the composition chi2 test of IQ-TREE (p < 5%)', '{:,.0f}' ]
    ]
    return ([
        "id: 'gene_alignment'",
        "plot_type: 'generalstats'"
    ] + geneMultiqcData(columns, values)).join('\n') + '\n'
}

// headers and data of a MultiQC custom content table: one row for each gene (by name), and the columns in the given
// order; a gene with no value for a column leaves it empty
def geneMultiqcData(columns, items) {
    def headers = columns.collect { column, header ->
        def lines = [ "    ${column}:", "        title: '${header[0]}'", "        description: \"${header[1]}\"", "        format: '${header[2]}'", "        scale: false" ]
        (header.size() > 3 ? lines + [ header[3] ] : lines).join('\n')
    }
    def data = items
        .groupBy { gene, _column, _value -> gene }
        .sort()
        .collect { gene, gene_items ->
            def values = gene_items.collectEntries { _gene, column, value -> [ column, value ] }
            def lines = columns.keySet().findAll { column -> values[column] != null }.collect { column -> "        ${column}: ${values[column]}" }
            "    ${gene}:\n" + lines.join('\n')
        }
    return [ "headers:" ] + headers + [ "data:" ] + data
}

//
// Final alignment: number of sequences, length and highest gap percentage of a sequence; empty (stub) gives 0 sequences
//
def alignmentStats(alignment) {
    def sequences = alignment.text.split(/(?m)^>/).findAll { record -> record.trim() }
        .collect { record -> record.readLines().drop(1).join('').replaceAll(/\s/, '') }
    if (!sequences) {
        return [ final_seqs: 0 ]
    }
    def sites = sequences*.length().max()
    def max_gaps = sequences.collect { sequence -> sequence.replaceAll(/[^-]/, '').length() * 100.0 / sites }.max()
    return [ final_seqs: sequences.size(), sites: sites, max_gaps: max_gaps.round(1) ]
}

// TCS of the alignment and lowest TCS of a sequence, from the score_ascii output of T-Coffee; empty (stub) gives none
def tcsScores(tcs) {
    def lines = tcs.readLines()
    // the alignment score is out of 1000, the sequence scores out of 100
    def score = lines.findResult { line -> (line =~ /^SCORE=(\d+)/).with { m -> m.find() ? (m.group(1) as Integer) / 10 : null } }
    def sequence_scores = lines.findResults { line -> (line =~ /^(\S+)\s+:\s+(\d+)\s*$/).with { m -> m.find() && m.group(1) != 'cons' ? m.group(2) as Integer : null } }
    return [ tcs: score, tcs_min: sequence_scores ? sequence_scores.min() : null ]
}

// number of sequences removed for a long run of low TCS, with a warning listing them
def tcsRemoved(gene, removed) {
    def sequences = removed.readLines().drop(1).findAll { line -> line }.collect { line -> line.split('\t')[0] }
    if (sequences) {
        log.warn("Gene ${gene}: ${sequences.size()} sequence(s) removed from the final alignment for a long run of low TCS (likely chimeric): ${sequences.join(', ')}")
    }
    return [ tcs_removed: sequences.size() ]
}

// number of sequences failing IQ-TREE's composition chi2 test, from its log; empty (stub) gives none
def compositionFailed(log) {
    def m = log.text =~ /(\d+) sequences? failed composition chi2 test/
    return [ composition_failed: m.find() ? m.group(1) as Integer : null ]
}

//
// Check and validate pipeline parameters
//
def validateInputParameters() {
    // taxdb and a names table are two sources of species names: the table would silently override taxdb
    if (params.blastdb_taxdb && params.blastdb_taxnames) {
        error("--blastdb_taxdb and --blastdb_taxnames cannot be used together: species names come either from BLAST's taxdb (--blastdb_taxdb) or from a table of names (--blastdb_taxnames). Remove one of them.")
    }
    // each --blastdb_option needs its own inputs: check them here, as PREPARE_BLASTDB would fail on a missing path with an unclear error
    if (params.blastdb_option == 'update' && !params.blastdb_update) {
        error("--blastdb_option update needs --blastdb_update, the name of the NCBI database to download (e.g. core_nt).")
    }
    if (params.blastdb_option == 'build' && !(params.blastdb_build && params.blastdb_buildmap)) {
        error("--blastdb_option build needs both --blastdb_build (FASTA file of the sequences) and --blastdb_buildmap (sequence id to taxid map).")
    }
    if (params.blastdb_option == 'current' && !params.blastdb_dir) {
        error("--blastdb_option current needs --blastdb_dir, the folder holding the existing BLAST database.")
    }
    // IQ-TREE's ultrafast bootstrap needs at least 1000 replicates: catch a smaller number before the whole pipeline runs
    if (params.iqtree_ufboot && params.iqtree_ufboot < 1000) {
        error("--iqtree_ufboot must be 0 (no ultrafast bootstrap) or at least 1000: IQ-TREE's ultrafast bootstrap needs 1000 replicates or more.")
    }
}

//
// Generate methods description for MultiQC
//
def toolCitationText() {
    // cite only the steps and IQ-TREE methods the run used
    def iqtree_methods = [
        params.iqtree_model  ? null : "ModelFinder (Kalyaanamoorthy et al. 2017)",
        params.iqtree_alrt   ? "SH-aLRT (Guindon et al. 2010)" : null,
        params.iqtree_ufboot ? "UFBoot (Hoang et al. 2018)" : null,
        params.iqtree_abayes ? "aBayes (Anisimova et al. 2011)" : null
    ].findAll { method -> method }
    def citation_text = [
            "Tools used in the workflow included:",
            "BLAST+ (Altschul et al. 1990; Camacho et al. 2009),",
            "SeqKit (Shen et al. 2016),",
            "GNU Awk,",
            "TD2 (Mao et al. 2025),",
            "MAFFT (Katoh and Standley 2013),",
            "FastTree (Price et al. 2010),",
            "Treerecs (Comte et al. 2020),",
            "python-newick (Forkel et al.),",
            params.skip_isoform_selection ? "" : "IsoSel (Philippon et al. 2017),",
            "MACSE (Ranwez et al. 2011; Ranwez et al. 2018),",
            "T-Coffee TCS (Notredame et al. 2000; Chang et al. 2014),",
            iqtree_methods ? "IQ-TREE (Wong et al. 2026) with ${iqtree_methods.join(', ')}" : "IQ-TREE (Wong et al. 2026)",
            "and MultiQC (Ewels et al. 2016)."
        ].findAll { text -> text }.join(' ').trim()

    return citation_text
}

def toolBibliographyText() {
    def reference_text = [
            "<li>Altschul, S. F., Gish, W., Miller, W., Myers, E. W., & Lipman, D. J. (1990). Basic local alignment search tool. Journal of Molecular Biology, 215(3), 403–410. doi: 10.1016/S0022-2836(05)80360-2</li>",
            "<li>Camacho, C., Coulouris, G., Avagyan, V., Ma, N., Papadopoulos, J., Bealer, K., & Madden, T. L. (2009). BLAST+: architecture and applications. BMC Bioinformatics, 10, 421. doi: 10.1186/1471-2105-10-421</li>",
            "<li>Shen, W., Le, S., Li, Y., & Hu, F. (2016). SeqKit: A Cross-Platform and Ultrafast Toolkit for FASTA/Q File Manipulation. PLoS One, 11(10), e0163962. doi: 10.1371/journal.pone.0163962</li>",
            "<li>GNU Awk, URL: https://www.gnu.org/software/gawk/</li>",
            "<li>Mao, A., Ji, H. J., Haas, B., Salzberg, S., & Sommer, M. J. (2025). TD2: finding protein coding regions in transcripts. bioRxiv. doi: 10.1101/2025.04.13.648579</li>",
            "<li>Katoh, K., & Standley, D. M. (2013). MAFFT multiple sequence alignment software version 7: improvements in performance and usability. Molecular Biology and Evolution, 30(4), 772–780. doi: 10.1093/molbev/mst010</li>",
            "<li>Price, M. N., Dehal, P. S., & Arkin, A. P. (2010). FastTree 2 – approximately maximum-likelihood trees for large alignments. PLoS One, 5(3), e9490. doi: 10.1371/journal.pone.0009490</li>",
            "<li>Comte, N., Morel, B., Hasić, D., Guéguen, L., Boussau, B., Daubin, V., Penel, S., Scornavacca, C., Gouy, M., Stamatakis, A., Tannier, E., & Parsons, D. P. (2020). Treerecs: an integrated phylogenetic tool, from sequences to reconciliations. Bioinformatics, 36(18), 4822–4824. doi: 10.1093/bioinformatics/btaa615</li>",
            "<li>Forkel, R., List, J.-M., Greenhill, S. J., Maurits, L., et al. python-newick: read and write Newick files. Zenodo. doi: 10.5281/zenodo.1215488</li>",
            params.skip_isoform_selection ? "" : "<li>Philippon, H., Souvane, A., Brochier-Armanet, C., & Perrière, G. (2017). IsoSel: Protein Isoform Selector for phylogenetic reconstructions. PLoS One, 12(3), e0174250. doi: 10.1371/journal.pone.0174250</li>",
            "<li>Ranwez, V., Harispe, S., Delsuc, F., & Douzery, E. J. P. (2011). MACSE: Multiple Alignment of Coding SEquences accounting for frameshifts and stop codons. PLoS One, 6(9), e22594. doi: 10.1371/journal.pone.0022594</li>",
            "<li>Ranwez, V., Douzery, E. J. P., Cambon, C., Chantret, N., & Delsuc, F. (2018). MACSE v2: Toolkit for the Alignment of Coding Sequences Accounting for Frameshifts and Stop Codons. Molecular Biology and Evolution, 35(10), 2582–2584. doi: 10.1093/molbev/msy159</li>",
            "<li>Notredame, C., Higgins, D. G., & Heringa, J. (2000). T-Coffee: A novel method for fast and accurate multiple sequence alignment. Journal of Molecular Biology, 302(1), 205–217. doi: 10.1006/jmbi.2000.4042</li>",
            "<li>Chang, J.-M., Di Tommaso, P., & Notredame, C. (2014). TCS: a new multiple sequence alignment reliability measure to estimate alignment accuracy and improve phylogenetic tree reconstruction. Molecular Biology and Evolution, 31(6), 1625–1637. doi: 10.1093/molbev/msu117</li>",
            "<li>Wong, T. K. F., Ly-Trong, N., Ren, H., Demotte, P., Banos, H., Roger, A. J., Susko, E., Bielow, C., De Maio, N., Goldman, N., Hahn, M. W., dos Reis, M., Vinh, L. S., Huttley, G., Lanfear, R., & Minh, B. Q. (2026). IQ-TREE 3: Phylogenomic Inference Software using Complex Evolutionary Models. Molecular Biology and Evolution, msag117. doi: 10.1093/molbev/msag117</li>",
            params.iqtree_model ? "" : "<li>Kalyaanamoorthy, S., Minh, B. Q., Wong, T. K. F., von Haeseler, A., & Jermiin, L. S. (2017). ModelFinder: fast model selection for accurate phylogenetic estimates. Nature Methods, 14(6), 587–589. doi: 10.1038/nmeth.4285</li>",
            params.iqtree_alrt ? "<li>Guindon, S., Dufayard, J.-F., Lefort, V., Anisimova, M., Hordijk, W., & Gascuel, O. (2010). New algorithms and methods to estimate maximum-likelihood phylogenies: assessing the performance of PhyML 3.0. Systematic Biology, 59(3), 307–321. doi: 10.1093/sysbio/syq010</li>" : "",
            params.iqtree_ufboot ? "<li>Hoang, D. T., Chernomor, O., von Haeseler, A., Minh, B. Q., & Vinh, L. S. (2018). UFBoot2: Improving the Ultrafast Bootstrap Approximation. Molecular Biology and Evolution, 35(2), 518–522. doi: 10.1093/molbev/msx281</li>" : "",
            params.iqtree_abayes ? "<li>Anisimova, M., Gil, M., Dufayard, J.-F., Dessimoz, C., & Gascuel, O. (2011). Survey of branch support methods demonstrates accuracy, power, and robustness of fast likelihood-based approximation schemes. Systematic Biology, 60(5), 685–699. doi: 10.1093/sysbio/syr041</li>" : "",
            "<li>Ewels, P., Magnusson, M., Lundin, S., & Käller, M. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics, 32(19), 3047–3048. doi: 10.1093/bioinformatics/btw354</li>"
        ].findAll { text -> text }.join(' ').trim()

    return reference_text
}

def methodsDescriptionText(mqc_methods_yaml) {
    // Convert  to a named map so can be used as with familiar NXF ${workflow} variable syntax in the MultiQC YML file
    def meta = [:]
    meta.workflow = workflow.toMap()
    meta["manifest_map"] = workflow.manifest.toMap()

    // Pipeline DOI
    if (meta.manifest_map.doi) {
        // Using a loop to handle multiple DOIs
        // Removing `https://doi.org/` to handle pipelines using DOIs vs DOI resolvers
        // Removing ` ` since the manifest.doi is a string and not a proper list
        def temp_doi_ref = ""
        def manifest_doi = meta.manifest_map.doi.tokenize(",")
        manifest_doi.each { doi_ref ->
            temp_doi_ref += "(doi: <a href=\'https://doi.org/${doi_ref.replace("https://doi.org/", "").replace(" ", "")}\'>${doi_ref.replace("https://doi.org/", "").replace(" ", "")}</a>), "
        }
        meta["doi_text"] = temp_doi_ref.substring(0, temp_doi_ref.length() - 2)
    } else meta["doi_text"] = ""
    meta["nodoi_text"] = meta.manifest_map.doi ? "" : "<li>If available, make sure to update the text to include the Zenodo DOI of version of the pipeline used. </li>"

    // Tool references
    meta["tool_citations"] = toolCitationText().replaceAll(", \\.", ".").replaceAll("\\. \\.", ".").replaceAll(", \\.", ".")
    meta["tool_bibliography"] = toolBibliographyText()


    def methods_text = mqc_methods_yaml.text

    def engine =  new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}
