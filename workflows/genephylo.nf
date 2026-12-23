/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// BLAST DATABASE
include { PREPARE_BLASTDB } from '../subworkflows/local/prepare_blastdb/main'

// INITIAL SEQUENCE RETRIEVAL
include { RETRIEVE_SEQUENCES } from '../subworkflows/local/retrieve_sequences/main'
include { PREPARE_CDS } from '../subworkflows/local/prepare_cds/main'

// INITIAL ALIGNMENT AND TREE
include { BUILD_GENE_TREE } from '../subworkflows/local/build_gene_tree/main'

// DUPLICATION AND ISOFORMS
include { EXTRACT_ORTHOGROUP } from '../subworkflows/local/extract_orthogroup/main'
include { SELECT_ISOFORMS } from '../subworkflows/local/select_isoforms/main'

// FINAL ALIGNMENT AND TREE
include { INFER_PHYLOGENY } from '../subworkflows/local/infer_phylogeny/main'

// REPORTING
include { SEQKIT_STATS } from '../modules/nf-core/seqkit/stats/main'
include { MULTIQC } from '../modules/nf-core/multiqc/main'

// PIPELINE
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_genephylo_pipeline'
include { newickLeaves; fastaNames; cdsSkipReason; countSkipReason; geneSequencesMultiqc; geneAlignmentMultiqc; alignmentStats; tcsScores; compositionFailed; tcsRemoved } from '../subworkflows/local/utils_nfcore_genephylo_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow GENEPHYLO {

    take:
    ch_samplesheet              // channel: samplesheet read in from --input
    multiqc_config              // string: path to a custom MultiQC config (optional)
    multiqc_logo                // string: path to a custom MultiQC logo (optional)
    multiqc_methods_description // string: path to a custom methods description (optional)

    main:

    ch_versions = channel.empty()
    ch_multiqc_files = channel.empty()

    //
    // SUBWORKFLOW: build BLAST database for subsequent analyses (3 options)
    //

    PREPARE_BLASTDB (
        params.blastdb_option,
        params.blastdb_update,
        params.blastdb_build,
        params.blastdb_buildmap,
        params.blastdb_dir,
        params.blastdb_taxdb,
        params.blastdb_taxnames
    )
    ch_blastdb = PREPARE_BLASTDB.out.db

    //
    // SUBWORKFLOW: run BLAST on target sequences and retrieve the unique hit sequences
    //

    RETRIEVE_SEQUENCES (
        ch_samplesheet.map { meta, fasta -> tuple(meta, file(fasta)) },
        ch_blastdb,
        PREPARE_BLASTDB.out.taxdb,
        file("${projectDir}/assets/awk/blastextract.awk", checkIfExists: true)
    )
    ch_rmdup = RETRIEVE_SEQUENCES.out.fasta
    ch_blast_out = RETRIEVE_SEQUENCES.out.blast

    //
    // SUBWORKFLOW: rename the hit sequences and keep the longest ORF of each one
    //

    // species names come from BLAST's taxdb, or from the --blastdb_taxnames table when given
    PREPARE_CDS (
        ch_rmdup.join(ch_blast_out),
        params.blastdb_taxnames
            ? channel.value([ file(params.blastdb_taxnames, checkIfExists: true) ])
            : channel.value([]),
        file("${projectDir}/assets/awk/cleanorfs.awk", checkIfExists: true),
        params.min_orf_length
    )

    // A gene that cannot go through the whole pipeline is skipped with a warning, so that it does not stop the run.
    // Before the gene tree: at least 3 sequences of species in the gene's species tree
    def ch_cds = PREPARE_CDS.out.fasta
        .map { meta, fasta -> [ meta, fasta, cdsSkipReason(fasta, newickLeaves(meta.species_tree)) ] }
        .branch { _meta, _fasta, reason ->
            skipped: reason
            kept: true
        }
    ch_aln_in = ch_cds.kept.map { meta, fasta, _reason -> [ meta, fasta ] }

    //
    // SUBWORKFLOW: align the CDS and build the initial gene tree
    //

    BUILD_GENE_TREE ( ch_aln_in )

    ch_fasttree_out = BUILD_GENE_TREE.out.tree

    //
    // SUBWORKFLOW: reconcile the gene tree with the species tree and extract the orthogroup of the gene
    //

    EXTRACT_ORTHOGROUP (
        ch_fasttree_out,
        ch_aln_in,
        ch_blast_out,
        params.skip_missing_species
    )

    // at least 3 sequences in the orthogroup
    def ch_orthogroup = EXTRACT_ORTHOGROUP.out.fasta
        .map { meta, fasta -> [ meta, fasta, countSkipReason(fasta, 'in the orthogroup') ] }
        .branch { _meta, _fasta, reason ->
            skipped: reason
            kept: true
        }
    ch_orthogroup_out = ch_orthogroup.kept.map { meta, fasta, _reason -> [ meta, fasta ] }

    //
    // SUBWORKFLOW: keep the best-aligned isoform of each species with IsoSel
    // (with --skip_isoform_selection, every isoform of the orthogroup goes on to the final alignment)
    //

    ch_isosel_out = ch_orthogroup_out
    def ch_isosel_skipped = channel.empty()
    if (!params.skip_isoform_selection) {
        SELECT_ISOFORMS (
            ch_orthogroup_out,
            file("${projectDir}/assets/awk/isosel_buildmap.awk", checkIfExists: true)
        )
        // at least 3 sequences once the best isoform of each species is kept
        def ch_isosel = SELECT_ISOFORMS.out.fasta
            .map { meta, fasta -> [ meta, fasta, countSkipReason(fasta, 'after isoform selection') ] }
            .branch { _meta, _fasta, reason ->
                skipped: reason
                kept: true
            }
        ch_isosel_out = ch_isosel.kept.map { meta, fasta, _reason -> [ meta, fasta ] }
        ch_isosel_skipped = ch_isosel.skipped.map { meta, _fasta, reason -> [ meta.id, 'isoform selection', reason ] }
    }

    //
    // SUBWORKFLOW: final alignment, codon-aware refinement with MACSE and final phylogeny with IQ-TREE
    //

    INFER_PHYLOGENY ( ch_isosel_out )
    ch_macse_out = INFER_PHYLOGENY.out.alignment

    //
    // Skipped genes: a warning for each, and pipeline_info/skipped_genes.tsv (header only when none is skipped)
    //
    ch_cds.skipped.map { meta, _fasta, reason -> [ meta.id, 'sequence retrieval', reason ] }
        .mix(
            ch_orthogroup.skipped.map { meta, _fasta, reason -> [ meta.id, 'orthogroup selection', reason ] },
            ch_isosel_skipped
        )
        .map { id, step, reason ->
            log.warn("Gene ${id} skipped at ${step}: ${reason}")
            "${id}\t${step}\t${reason}"
        }
        .toList()
        .map { lines -> (["gene\tstep\treason"] + lines.sort()).join('\n') + '\n' }
        .collectFile(name: 'skipped_genes.tsv', storeDir: "${params.outdir}/pipeline_info")

    //
    // MultiQC table of the number of sequences of each gene at the steps that can change it, in pipeline order:
    // the initial gene tree, the orthogroup and the final alignment and phylogeny
    // (skipped genes included, up to the step they reached)
    //
    PREPARE_CDS.out.fasta.map { meta, fasta -> [ meta.id, 'initial', fastaNames(fasta).size() ] }
        .mix(
            EXTRACT_ORTHOGROUP.out.fasta.map { meta, fasta -> [ meta.id, 'orthogroup', fastaNames(fasta).size() ] },
            ch_macse_out.map { meta, alignment -> [ meta.id, 'final_seqs', fastaNames(alignment).size() ] }
        )
        .toList()
        .map { counts -> geneSequencesMultiqc(counts) }
        .collectFile(name: 'gene_sequences_mqc.yaml')
        .set { ch_gene_sequences }
    ch_multiqc_files = ch_multiqc_files.mix(ch_gene_sequences)

    //
    // MultiQC General Statistics: the final alignment and phylogeny of each gene (sequences, sequences removed for a
    // long run of low TCS, with a warning, length, gaps, Transitive Consistency Score and IQ-TREE's composition test)
    //
    ch_macse_out.map { meta, alignment -> [ meta.id, alignmentStats(alignment) ] }
        .mix(
            INFER_PHYLOGENY.out.tcs.map { meta, tcs -> [ meta.id, tcsScores(tcs) ] },
            INFER_PHYLOGENY.out.iqtree_log.map { meta, log -> [ meta.id, compositionFailed(log) ] },
            INFER_PHYLOGENY.out.removed.map { meta, removed -> [ meta.id, tcsRemoved(meta.id, removed) ] }
        )
        .flatMap { id, values -> values.collect { column, value -> [ id, column, value ] } }
        .toList()
        .map { values -> geneAlignmentMultiqc(values) }
        .collectFile(name: 'gene_alignment_mqc.yaml')
        .set { ch_gene_alignment }
    ch_multiqc_files = ch_multiqc_files.mix(ch_gene_alignment)

    //
    // MODULE: number and length of the sequences of each gene at the same steps as the table above, one table per gene,
    // in pipeline order (skipped genes included, up to the step they reached)
    //
    ch_seqkit_stats_in = PREPARE_CDS.out.fasta.map { meta, fasta -> [ meta, [ 1, fasta ] ] }
        .mix(
            EXTRACT_ORTHOGROUP.out.fasta.map { meta, fasta -> [ meta, [ 2, fasta ] ] },
            ch_macse_out.map { meta, alignment -> [ meta, [ 3, alignment ] ] }
        )
        .groupTuple()
        .map { meta, steps -> tuple(meta, steps.sort { step -> step[0] }.collect { step -> step[1] }) }

    SEQKIT_STATS ( ch_seqkit_stats_in )

    ch_multiqc_files = ch_multiqc_files.mix(SEQKIT_STATS.out.stats.map { _meta, stats -> stats })

    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name: 'nf_core_'  +  'genephylo_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))

    MULTIQC (
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [ id: 'genephylo' ],
                files,
                multiqc_config
                    ? file(multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )

    emit:
    multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions.toList()                 // channel: [ path(versions.yml) ]

}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
