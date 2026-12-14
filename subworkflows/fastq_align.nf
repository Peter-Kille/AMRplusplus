// Load modules
include { samtools_dedup_se ; samtools_merge_bams ;  samtools_merge_bams as  samtools_merge_bams_dedup } from '../modules/Alignment/bwa'
include { RESOLVE_AMR_INDEX ; AMR_ALIGN_PE ; AMR_ALIGN_MERGED ; AMR_ALIGN_SE } from './amr_align.nf'
include { build_dependencies } from '../modules/Resistome/resistome'

workflow FASTQ_ALIGN_WF {
    take: 
        read_pairs_ch
        amr

    main:
        /* ------------ (1) AMR INDEX --------------------------------------- */
        RESOLVE_AMR_INDEX(amr)
        amr_index_files = RESOLVE_AMR_INDEX.out.amr_index_files  
        /* ------------ (2) AMR ALIGNMENT ----------------------------------- */
        AMR_ALIGN_PE(amr_index_files, read_pairs_ch )
}


workflow MERGED_FASTQ_ALIGN_WF {

    /* ------------ INPUTS -------------------------------------------------- */
    take:
        merged_reads_ch      // tuple(id, merged_fq, unmerged_fq)
        amr

    main:
        /* ------------ (1) AMR INDEX ------------------------------------- */
        RESOLVE_AMR_INDEX(amr)
        amr_index_files = RESOLVE_AMR_INDEX.out.amr_index_files  

        /* ------------ (2)  ALIGN READS --------------------------------------- */
        AMR_ALIGN_MERGED( amr_index_files, merged_reads_ch )

        /* ------------ (3)  MERGE BAMs ---------------------------------------- */
        def bam_pairs_ch = AMR_ALIGN_MERGED.out.merged_bam \
                            .mix( AMR_ALIGN_MERGED.out.unmerged_bam ) \
                            .groupTuple()          // (id, [bam1,bam2])

        samtools_merge_bams( bam_pairs_ch,"standard" )

        // Add analysis of deduped counts
        if (params.deduped == "Y"){
            def bam_deduped_pairs_ch = AMR_ALIGN_MERGED.out.merged_dedup_bam \
                            .mix( AMR_ALIGN_MERGED.out.unmerged_dedup_bam ) \
                            .groupTuple()          // (id, [bam1,bam2])
            samtools_merge_bams_dedup ( bam_deduped_pairs_ch,"Deduped" )


        }

}

workflow SE_FASTQ_ALIGN_WF {
    take:
        se_nonhost_ch
        amr

    main:
        /* ------------ (1) AMR INDEX --------------------------------------- */
        RESOLVE_AMR_INDEX(amr)
        amr_index_files = RESOLVE_AMR_INDEX.out.amr_index_files  

        /* ------------ (2) ALIGN SE → coordinate-sorted BAM + index --------- */
        AMR_ALIGN_SE( amr_index_files, se_nonhost_ch )

        // Optional de-dup using samtools markdup
        samtools_dedup_se( AMR_ALIGN_SE.out.bam )
        def bam_for_resistome = (params.deduped == 'Y') \
            ? samtools_dedup_se.out.dedup_bam \
            : AMR_ALIGN_SE.out.bam
}