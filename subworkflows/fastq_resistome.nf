// Load modules
include { samtools_dedup_se ; samtools_merge_bams ;  samtools_merge_bams as  samtools_merge_bams_dedup} from '../modules/Alignment/bwa'

// resistome
include { snp_coverage_summary ; plotrarefaction ; runresistome_analyzer ; runsnp ; resistomeresults ; runrarefaction ; build_dependencies ; snpresults} from '../modules/Resistome/resistome'

// Deduped resistome
include { BAM_DEDUP_RESISTOME_WF } from '../subworkflows/bam_deduped_resistome.nf'
include { RESOLVE_AMR_INDEX ; AMR_ALIGN_PE ; AMR_ALIGN_MERGED ; AMR_ALIGN_SE } from './amr_align.nf'


workflow FASTQ_RESISTOME_WF {
    take: 
        read_pairs_ch
        amr
        annotation

    main:
        /* ------------ (1) DEPENDENCIES ---------------------------------- */
        if ( params.snp == 'Y' && !file("${params.snp_tool_dir}/SNP_Verification.py").exists() ) {
            build_dependencies()
            rarefactionanalyzer = build_dependencies.out.rarefactionanalyzer
            amrsnp              = build_dependencies.out.amrsnp
        } else {
            rarefactionanalyzer = file("${baseDir}/bin/rarefaction")
            amrsnp              = files("${params.snp_tool_dir}/*", type: 'any')
        }

        /* ------------ (2) AMR INDEX --------------------------------------- */
        RESOLVE_AMR_INDEX(amr)
        amr_index_files = RESOLVE_AMR_INDEX.out.amr_index_files  

        /* ------------ (3) AMR ALIGNMENT ----------------------------------- */
        AMR_ALIGN_PE(amr_index_files, read_pairs_ch )
        // Split sections below for standard and dedup_ed results
        runresistome_analyzer(AMR_ALIGN_PE.out.bam)
        resistomeresults(runresistome_analyzer.out.resistome_counts.collect(), "AMR")
        if (params.rarefaction == "Y") {
            runrarefaction(AMR_ALIGN_PE.out.bam, annotation, amr, rarefactionanalyzer)
            plotrarefaction(runrarefaction.out.rarefaction.collect(), "AMR")
        }
        // Add SNP confirmation
        if (params.snp == "Y") {
            runsnp(AMR_ALIGN_PE.out.bam, resistomeresults.out.snp_count_matrix,amrsnp)
            snpresults(runsnp.out.snp_counts.collect() ,"AMR" )
            snp_coverage_summary(runsnp.out.coverage_stats.collect(), "AMR") 
        }
        // Add analysis of deduped counts
        if (params.deduped == "Y"){
            BAM_DEDUP_RESISTOME_WF(AMR_ALIGN_PE.out.dedup_bam,amr, annotation)
        }
}


/*─────────────────────────────────────────────────────────────────────────────
 *  MERGED_FASTQ_RESISTOME_WF
 *  – work on FLASH-merged + unmerged reads
 *  – handles optional --deduped Y  and --snp Y flags
 *───────────────────────────────────────────────────────────────────────────*/
workflow MERGED_FASTQ_RESISTOME_WF {

    /* ------------ INPUTS -------------------------------------------------- */
    take:
        merged_reads_ch      // tuple(id, merged_fq, unmerged_fq)
        amr
        annotation

    main:
        /* ------------ (1) DEPENDENCIES ---------------------------------- */
        if ( params.snp == 'Y' && !file("${params.snp_tool_dir}/SNP_Verification.py").exists() ) {
            build_dependencies()
            rarefactionanalyzer = build_dependencies.out.rarefactionanalyzer
            amrsnp              = build_dependencies.out.amrsnp
        } else {
            rarefactionanalyzer = file("${baseDir}/bin/rarefaction")
            amrsnp              = files("${params.snp_tool_dir}/*", type: 'any')
        }  

        /* ------------ (2) AMR INDEX ------------------------------------- */
        RESOLVE_AMR_INDEX(amr)
        amr_index_files = RESOLVE_AMR_INDEX.out.amr_index_files  

        /* ------------ (3)  ALIGN READS --------------------------------------- */
        AMR_ALIGN_MERGED( amr_index_files, merged_reads_ch )

        /* ------------ (4)  MERGE BAMs ---------------------------------------- */
        def bam_pairs_ch = AMR_ALIGN_MERGED.out.merged_bam \
                            .mix( AMR_ALIGN_MERGED.out.unmerged_bam ) \
                            .groupTuple()          // (id, [bam1,bam2])

        samtools_merge_bams( bam_pairs_ch ,"")
        def combo_bam_ch = samtools_merge_bams.out.combo_bam

        /* ------------ (5)  RESISTOME / RAREFACTION --------------------------- */
        runresistome_analyzer   ( combo_bam_ch )
        resistomeresults( runresistome_analyzer.out.resistome_counts.collect() , "AMR")

        runrarefaction ( combo_bam_ch, annotation, amr, rarefactionanalyzer )
        plotrarefaction( runrarefaction.out.rarefaction.collect(), "AMR" )

        /* ------------ (6)  SNP (optional) ------------------------------------ */
        if( params.snp == 'Y' ) {
            runsnp    ( combo_bam_ch, resistomeresults.out.snp_count_matrix , amrsnp)
            snpresults( runsnp.out.snp_counts.collect() ,"AMR")
            snp_coverage_summary(runsnp.out.coverage_stats.collect(), "AMR") 
        }

        /* ------------ (7)  DEDUP (optional) ---------------------------------- */
        if( params.deduped == 'Y' ) {
            def dedup_pairs_ch = AMR_ALIGN_MERGED.out.merged_dedup_bam \
                                    .mix( AMR_ALIGN_MERGED.out.unmerged_dedup_bam ) \
                                    .groupTuple()
            samtools_merge_bams_dedup( dedup_pairs_ch , "Deduped")
            BAM_DEDUP_RESISTOME_WF( samtools_merge_bams_dedup.out.combo_bam,
                                    amr, annotation )
        }
}


workflow FASTQ_RESISTOME_SE_WF {
    take:
        se_nonhost_ch
        amr
        annotation

    main:
        /* ------------ (1) DEPENDENCIES ---------------------------------- */
        if ( params.snp == 'Y' && !file("${params.snp_tool_dir}/SNP_Verification.py").exists() ) {
            build_dependencies()
            rarefactionanalyzer = build_dependencies.out.rarefactionanalyzer
            amrsnp              = build_dependencies.out.amrsnp
        } else {
            rarefactionanalyzer = file("${baseDir}/bin/rarefaction")
            amrsnp              = files("${params.snp_tool_dir}/*")
        }

        /* ------------ (2) AMR INDEX --------------------------------------- */
        RESOLVE_AMR_INDEX(amr)
        amr_index_files = RESOLVE_AMR_INDEX.out.amr_index_files  

        /* ------------ (3) ALIGN SE → coordinate-sorted BAM + index --------- */
        AMR_ALIGN_SE( amr_index_files, se_nonhost_ch )

        // Optional de-dup using samtools markdup
        samtools_dedup_se( AMR_ALIGN_SE.out.bam )
        def bam_for_resistome = (params.deduped == 'Y') \
            ? samtools_dedup_se.out.dedup_bam \
            : AMR_ALIGN_SE.out.bam

        runresistome_analyzer   ( bam_for_resistome )
        resistomeresults( runresistome_analyzer.out.resistome_counts.collect(), "AMR" )
        
        if (params.rarefaction == "Y") {
            runrarefaction ( bam_for_resistome, annotation, amr, rarefactionanalyzer )
            plotrarefaction( runrarefaction.out.rarefaction.collect(), "AMR" )
        }

        if( params.snp == 'Y' ) {
            runsnp    ( bam_for_resistome, resistomeresults.out.snp_count_matrix,amrsnp )
            snpresults( runsnp.out.snp_counts.collect(), "AMR" )
            snp_coverage_summary(runsnp.out.coverage_stats.collect(), "AMR") 
        }
}