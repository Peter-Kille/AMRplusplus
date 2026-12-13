/*
 * Alignment of reads to the AMR database with the mapper chosen by
 * --aligner (kma, the default, or bwa).
 *
 * Each workflow emits the same BAM files whichever mapper is used, so the
 * resistome, rarefaction, SNP and dedup steps that follow do not need to know.
 */

include { index ; bwa_align ; bwa_merged_align ; bwa_align_se } from '../modules/Alignment/bwa'
include { kma_index ; kma_map ; kma_bam ; kma_map_merged ; kma_bam_merged ; kma_map_se ; kma_bam_se } from '../modules/Alignment/kma'


def checkAligner() {
    if (!(params.aligner in ['kma', 'bwa'])) {
        error "Invalid --aligner '${params.aligner}'. Use --aligner kma (default) or --aligner bwa."
    }
}


/*
 * Use the pre-built index given with --amr_index when it was built for --amr,
 * otherwise build one. --amr_index can point at a folder holding both BWA and
 * KMA index files (e.g. "data/amr/megares_database_v4.00.fasta*"); only the
 * files for the chosen aligner are used.
 */
workflow RESOLVE_AMR_INDEX {

    take:
        amr          // path to the reference fasta (--amr)

    main:
        checkAligner()
        def use_kma  = params.aligner == 'kma'
        def tool     = use_kma ? 'KMA' : 'BWA'
        def idx_ext  = use_kma ? /\.(comp\.b|length\.b|name|seq\.b)$/ : /\.(amb|ann|bwt|pac|sa)$/
        def n_needed = use_kma ? 5 : 6     // index files + the fasta itself
        def amr_name = file(amr).name
        def use_supplied_index = false

        if (params.amr_index) {
            def idx_files = files(params.amr_index).findAll { it.name =~ idx_ext }
            def idx_bases = idx_files.collect { it.name.replaceAll(idx_ext, '') } as Set

            if (idx_bases.isEmpty()) {
                log.info "No ${tool} index files match --amr_index '${params.amr_index}'. " +
                         "Building a ${tool} index from --amr instead."
            } else if (idx_bases.contains(amr_name)) {
                use_supplied_index = true
            } else {
                log.warn """
                ────────────────────────────────────────────────────────────────
                --amr_index does not match --amr, so it is being IGNORED and a new
                ${tool} index will be built from --amr.

                  --amr           : ${amr}
                  --amr_index     : ${params.amr_index}
                  index built for : ${idx_bases.join(', ')}

                If this is not what you intended, check --amr for a typo. To use a
                pre-built index, point --amr_index at the index for ${amr_name}.
                ────────────────────────────────────────────────────────────────
                """.stripIndent()
            }
        }

        if (use_supplied_index) {
            log.info "Using pre-built ${tool} index: ${params.amr_index}"
            amr_index_files = Channel
                .fromPath(params.amr_index, glob: true)
                .filter { it.name == amr_name || (it.name =~ idx_ext && it.name.replaceAll(idx_ext, '') == amr_name) }
                .ifEmpty { error "No files match --amr_index '${params.amr_index}'" }
                .collect()
                .map { fs ->
                    if (fs.size() < n_needed) {
                        error "Expected ${n_needed} ${tool} AMR index files, found ${fs.size()}. " +
                              "Please provide all ${n_needed} files, including the AMR database " +
                              "fasta file. Remember to use * in your path."
                    }
                    fs.sort()
                }
        } else if (use_kma) {
            log.info "Building KMA index from: ${amr}"
            kma_index(amr)
            amr_index_files = kma_index.out.kmaindex
        } else {
            log.info "Building BWA index from: ${amr}"
            index(amr)
            amr_index_files = index.out.bwaindex
        }

    emit:
        amr_index_files
}


workflow AMR_ALIGN_PE {
    take:
        amr_index_files
        read_pairs_ch        // tuple(id, [R1, R2])

    main:
        checkAligner()
        if (params.aligner == 'kma') {
            kma_map(amr_index_files, read_pairs_ch)
            kma_bam(amr_index_files, read_pairs_ch.join(kma_map.out.sam))
            bam       = kma_bam.out.bam
            dedup_bam = kma_bam.out.dedup_bam
        } else {
            bwa_align(amr_index_files, read_pairs_ch)
            bam       = bwa_align.out.bwa_bam
            dedup_bam = bwa_align.out.bwa_dedup_bam
        }

    emit:
        bam
        dedup_bam
}


workflow AMR_ALIGN_MERGED {
    take:
        amr_index_files
        merged_reads_ch      // tuple(id, merged_fq, unmerged_fq)

    main:
        checkAligner()
        if (params.aligner == 'kma') {
            kma_map_merged(amr_index_files, merged_reads_ch)
            kma_bam_merged(amr_index_files, merged_reads_ch.join(kma_map_merged.out.sam))
            aln = kma_bam_merged.out
        } else {
            bwa_merged_align(amr_index_files, merged_reads_ch)
            aln = bwa_merged_align.out
        }
        merged_bam         = aln.merged_bam
        unmerged_bam       = aln.unmerged_bam
        merged_dedup_bam   = aln.merged_dedup_bam
        unmerged_dedup_bam = aln.unmerged_dedup_bam

    emit:
        merged_bam
        unmerged_bam
        merged_dedup_bam
        unmerged_dedup_bam
}


workflow AMR_ALIGN_SE {
    take:
        amr_index_files
        se_reads_ch          // tuple(id, fastq)

    main:
        checkAligner()
        if (params.aligner == 'kma') {
            kma_map_se(amr_index_files, se_reads_ch)
            kma_bam_se(amr_index_files, se_reads_ch.join(kma_map_se.out.sam))
            bam = kma_bam_se.out.bam
        } else {
            bwa_align_se(amr_index_files, se_reads_ch)
            bam = bwa_align_se.out.bwa_bam
        }

    emit:
        bam
}
