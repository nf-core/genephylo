nextflow.enable.types = true

include { MAFFT_ALIGN as MAFFT_FINAL } from '../../../modules/nf-core/mafft/align/main'
include { MACSE_REFINEALIGNMENT      } from '../../../modules/nf-core/macse/refinealignment/main'
include { IQTREE                     } from '../../../modules/nf-core/iqtree/main'
include { TCOFFEE_TCS                } from '../../../modules/nf-core/tcoffee/tcs/main'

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
    def ch_alignment = macse.nt

    // reliability of the alignment (Transitive Consistency Score), computed on the protein alignment, with no library
    def ch_tcs = TCOFFEE_TCS ( macse.aa, tuple([:], []) ).tcs

    // final phylogeny, with no starting tree or other optional inputs
    def iqtree = IQTREE (
        ch_alignment.map { meta, alignment -> tuple(meta, alignment, []) },
        [], [], [], [], [], [], [], [], [], [], [], []
    )

    emit:
    alignment: Channel<Tuple>  = ch_alignment      // codon-aware alignment, in nucleotides: [ meta, fas ]
    tree: Channel<Tuple>       = iqtree.phylogeny  // final phylogeny: [ meta, treefile ]
    iqtree_log: Channel<Tuple> = iqtree.log        // IQ-TREE log, with the composition test of each sequence: [ meta, log ]
    tcs: Channel<Tuple>        = ch_tcs            // TCS of the protein alignment, overall and for each sequence: [ meta, tcs ]
}
