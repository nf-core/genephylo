nextflow.enable.types = true

include { MAFFT_ALIGN as MAFFT_FINAL                  } from '../../../modules/nf-core/mafft/align/main'
include { MACSE_REFINEALIGNMENT                       } from '../../../modules/nf-core/macse/refinealignment/main'
include { MACSE_REFINEALIGNMENT as MACSE_TCS_FILTERED } from '../../../modules/nf-core/macse/refinealignment/main'
include { IQTREE                                      } from '../../../modules/nf-core/iqtree/main'
include { TCOFFEE_TCS                                 } from '../../../modules/nf-core/tcoffee/tcs/main'
include { TCOFFEE_TCS as TCOFFEE_TCS_FILTERED         } from '../../../modules/nf-core/tcoffee/tcs/main'
include { FILTER_TCS                                  } from '../../../modules/local/filter/tcs/main'

workflow INFER_PHYLOGENY {

    take:
    ch_fasta: Channel<Tuple>  // CDS of the selected isoforms, one per species: [ meta, fasta ]

    main:
    // final alignment of the CDS, with no added sequences or profile
    def ch_mafft = MAFFT_FINAL (
        ch_fasta,
        tuple([:], []),
        tuple([:], []),
        tuple([:], []),
        tuple([:], []),
        tuple([:], []),
        false
    ).fas

    // codon-aware refinement of the alignment
    def macse = MACSE_REFINEALIGNMENT ( ch_mafft )

    // reliability of the alignment (Transitive Consistency Score), computed on the protein alignment, with no library
    def ch_tcs_initial = TCOFFEE_TCS ( macse.aa, tuple([:], []) ).tcs

    // remove the sequences with a long run of unreliable residues (chimeric gene models, ORFs read through into an
    // intron; --tcs_low_run in ext.args, 0 removes none); typed channels can only join records
    def filter = FILTER_TCS (
        ch_tcs_initial
            .map { meta, tcs -> record(id: meta.id, meta: meta, tcs: tcs) }
            .join( macse.nt.map { meta, alignment -> record(id: meta.id, alignment: alignment) }, by: 'id' )
            .map { r -> tuple(r.meta, r.tcs, r.alignment) }
    )
    def ch_genes = macse.nt
        .map { meta, alignment -> record(id: meta.id, meta: meta, alignment: alignment) }
        .join( ch_tcs_initial.map { meta, tcs -> record(id: meta.id, tcs: tcs) }, by: 'id' )
        .join( filter.alignment.map { meta, alignment -> record(id: meta.id, filtered: alignment) }, by: 'id' )
        .join( filter.removed.map { meta, removed -> record(id: meta.id, removed: removed) }, by: 'id' )
    // the removed list has a header line, then one line for each removed sequence
    def ch_unchanged = ch_genes.filter { r -> r.removed.readLines().size() <= 1 }
    def ch_changed = ch_genes.filter { r -> r.removed.readLines().size() > 1 }

    // MACSE refines the alignment of the remaining sequences again, starting from the current one (no new MAFFT
    // alignment), and TCS is computed again
    def macse_filtered = MACSE_TCS_FILTERED ( ch_changed.map { r -> tuple(r.meta, r.filtered) } )
    def ch_tcs_filtered = TCOFFEE_TCS_FILTERED ( macse_filtered.aa, tuple([:], []) ).tcs

    def ch_alignment = ch_unchanged.map { r -> tuple(r.meta, r.alignment) }.mix( macse_filtered.nt )
    def ch_tcs = ch_unchanged.map { r -> tuple(r.meta, r.tcs) }.mix( ch_tcs_filtered )

    // final phylogeny, with no starting tree or other optional inputs
    def iqtree = IQTREE (
        ch_alignment.map { meta, alignment -> tuple(meta, alignment, []) },
        [], [], [], [], [], [], [], [], [], [], [], []
    )

    emit:
    alignment: Channel<Tuple>  = ch_alignment      // final codon-aware alignment, in nucleotides: [ meta, fas ]
    tree: Channel<Tuple>       = iqtree.phylogeny  // final phylogeny: [ meta, treefile ]
    iqtree_log: Channel<Tuple> = iqtree.log        // IQ-TREE log, with the composition test of each sequence: [ meta, log ]
    tcs: Channel<Tuple>        = ch_tcs            // TCS of the final protein alignment, overall and for each sequence: [ meta, tcs ]
    removed: Channel<Tuple>    = filter.removed    // sequences removed for a long run of low TCS: [ meta, tsv ]
}
