// resistome counts and snp verification
include {snp_coverage_summary; plotrarefaction ; runresistome_analyzer ; runsnp ; resistomeresults ; build_dependencies ; snpresults} from '../modules/Resistome/resistome'


workflow BAM_RESISTOME_COUNTS_WF {
    take: 
        bam_ch
        amr
        annotation

    main:
        // download resistome and rarefactionanalyzer
        if ( params.snp == 'Y' && !file("${params.snp_tool_dir}/SNP_Verification.py").exists() ) {
            build_dependencies()
            amrsnp =  build_dependencies.out.amrsnp
        }
        else {
            amrsnp = files("${params.snp_tool_dir}/*", type: 'any')
        }
        // Run resistome analyzer and count matrix creation
        runresistome_analyzer(bam_ch )
        resistomeresults(runresistome_analyzer.out.resistome_counts.collect(), "AMR")
        // Add SNP confirmation
        if (params.snp == "Y") {
            runsnp(bam_ch, resistomeresults.out.snp_count_matrix,amrsnp)
            snpresults(runsnp.out.snp_counts.collect(), "AMR")
            snp_coverage_summary(runsnp.out.coverage_stats.collect(), "AMR") 
        }
}


