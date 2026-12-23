/*
 * KMA alignment of reads to the AMR database (MEGARes).
 *
 * KMA (https://bitbucket.org/genomicepidemiology/kma) aligns each read (pair)
 * to the single best-scoring template with its ConClave scheme, instead of
 * picking one of several equally good hits at random like bwa mem. With a
 * database of near-identical alleles such as MEGARes this gives far fewer
 * spurious gene hits.
 *
 * Every alignment is done in two steps so the published containers can be used
 * as they are:
 *   1. kma_map*   runs KMA (label 'kma', which the container profiles point at
 *                 params.kma_container) and writes KMA's SAM, gzipped.
 *                 -sam 2096 writes only the alignments KMA accepted. Plain -sam also
 *                 writes the ones KMA itself rejected, which would then be counted.
 *   2. kma_bam*   runs in the main AMR++ container. bin/kma_sam_fix.py gives the
 *                 SAM bwa-style read names, the base qualities KMA leaves out and
 *                 a read group; samtools calmd adds the NM/MD tags that
 *                 alignment_analyzer.py's identity filters need. The BAMs that
 *                 come out have the same names and sort order as the BWA ones,
 *                 so everything downstream is unchanged.
 */

def kmaDb(indexfiles) {
    def comp = indexfiles.find { it.name.endsWith('.comp.b') }
    if (!comp) error "No KMA index (*.comp.b) among the AMR index files: ${indexfiles}"
    return comp.name - ~/\.comp\.b$/
}

// KMA writes a consensus sequence (<prefix>.fsa) per sample unless -nc is given.
def kmaOutFlags() {
    return params.kma_consensus == 'N' ? '-nc -na -nf' : '-na -nf'
}

// .res files go to KMA_results, consensus .fsa files to KMA_consensus.
def kmaPublish(fn) {
    if (fn.endsWith('.res')) return "KMA_results/${fn}"
    if (fn.endsWith('.fsa')) return "KMA_consensus/${fn}"
    return null
}

def kmaRef(indexfiles) {
    def ref = indexfiles.find { !(it.name ==~ /.*\.(comp\.b|length\.b|name|seq\.b)$/) && !it.name.endsWith('.fai') }
    if (!ref) error "The AMR database fasta is missing from the KMA index files: ${indexfiles}"
    return ref.name
}


process kma_index {
    tag "Creating KMA index"
    label "micro"
    label "kma"

    publishDir "${params.output}/Alignment/KMA_Index", mode: "copy"

    input:
    path fasta

    output:
    path("${fasta}*"), emit: kmaindex, includeInputs: true

    script:
    """
    \$KMA_INDEX -i ${fasta} -o ${fasta}
    """
}


/* ───────────────────────── paired-end ───────────────────────── */

process kma_map {
    tag "$pair_id"
    label "small"
    label "kma"

    publishDir "${params.output}/Alignment", mode: "copy", saveAs: { fn -> kmaPublish(fn) }

    input:
        path indexfiles
        tuple val(pair_id), path(reads)

    output:
        tuple val(pair_id), path("${pair_id}.kma.sam.gz"), emit: sam
        path("${pair_id}.res"), emit: res
        path("${pair_id}.fsa"), emit: consensus, optional: true

    script:
    """
    set -euo pipefail
    \$KMA -ipe ${reads[0]} ${reads[1]} -t_db ${kmaDb(indexfiles)} -o ${pair_id} \\
        -t ${task.cpus} ${params.kma_options} ${kmaOutFlags()} -sam 2096 \\
        2> ${pair_id}.kma.log | gzip -c > ${pair_id}.kma.sam.gz
    """
}

process kma_bam {
    tag "$pair_id"
    label "small"

    publishDir "${params.output}/Alignment/BAM_files", mode: "copy",
        saveAs: { filename ->
            if(filename.indexOf("_alignment_sorted.bam") > 0) "Standard/$filename"
            else if(filename.indexOf("_alignment_dedup.bam") > 0) "Deduped/$filename"
            else {}
        }

    input:
        path indexfiles
        tuple val(pair_id), path(reads), path(sam)

    output:
        tuple val(pair_id), path("${pair_id}_alignment_sorted.bam"), emit: bam
        tuple val(pair_id), path("${pair_id}_alignment_dedup.bam"), emit: dedup_bam, optional: true

    script:
    if( !(params.deduped in ["N", "Y"]) )
        error "Invalid deduplication flag --deduped: ${params.deduped}. Please use --deduped Y for deduplicated counts, or avoid using this flag altogether to skip this error."
    """
    set -euo pipefail

    \$PYTHON3 $baseDir/bin/kma_sam_fix.py --trim-end-indels --sam ${sam} --mode pe \\
        --fastq ${reads[0]} ${reads[1]} --rg-id ${pair_id} --sample ${pair_id} \\
    | \$SAMTOOLS calmd -Q -u - ${kmaRef(indexfiles)} \\
    | \$SAMTOOLS view -@ ${task.cpus} -b ${params.samtools_flag} - \\
    | \$SAMTOOLS sort -@ ${task.cpus} -n -o ${pair_id}_alignment_sorted.bam -

    if [ "${params.deduped}" == "Y" ]; then
        \$SAMTOOLS fixmate -@ ${task.cpus} -m ${pair_id}_alignment_sorted.bam ${pair_id}_alignment_sorted_fix.bam
        \$SAMTOOLS sort -@ ${task.cpus} ${pair_id}_alignment_sorted_fix.bam -o ${pair_id}_alignment_sorted_fix.sorted.bam
        rm ${pair_id}_alignment_sorted_fix.bam
        \$SAMTOOLS markdup -r ${pair_id}_alignment_sorted_fix.sorted.bam ${pair_id}_alignment_dedup.bam
        rm ${pair_id}_alignment_sorted_fix.sorted.bam
    fi
    """
}


/* ───────────────── FLASH-merged + un-merged reads ───────────────── */

process kma_map_merged {
    tag { sample_id }
    label "small"
    label "kma"

    publishDir "${params.output}/Alignment", mode: "copy", saveAs: { fn -> kmaPublish(fn) }

    input:
        path indexfiles
        tuple val(sample_id), path(merged_fq), path(unmerged_fq)

    output:
        tuple val(sample_id), path("${sample_id}_merged.kma.sam.gz"), path("${sample_id}_unmerged.kma.sam.gz"), emit: sam
        path("*.res"), emit: res, optional: true
        path("*.fsa"), emit: consensus, optional: true

    script:
    """
    set -euo pipefail
    has_reads() { [ "\$(zcat -f "\$1" 2>/dev/null | head -c 1 | wc -c)" -gt 0 ]; }

    # merged reads are single-end
    if has_reads ${merged_fq}; then
        \$KMA -i ${merged_fq} -t_db ${kmaDb(indexfiles)} -o ${sample_id}_merged \\
            -t ${task.cpus} ${params.kma_options} ${kmaOutFlags()} -sam 2096 \\
            2> ${sample_id}_merged.kma.log | gzip -c > ${sample_id}_merged.kma.sam.gz
    else
        echo "[INFO] No merged reads for ${sample_id}"
        : | gzip -c > ${sample_id}_merged.kma.sam.gz
    fi

    # un-merged reads are interleaved pairs
    if has_reads ${unmerged_fq}; then
        \$KMA -int ${unmerged_fq} -t_db ${kmaDb(indexfiles)} -o ${sample_id}_unmerged \\
            -t ${task.cpus} ${params.kma_options} ${kmaOutFlags()} -sam 2096 \\
            2> ${sample_id}_unmerged.kma.log | gzip -c > ${sample_id}_unmerged.kma.sam.gz
    else
        echo "[INFO] No unmerged reads for ${sample_id}"
        : | gzip -c > ${sample_id}_unmerged.kma.sam.gz
    fi
    """
}

process kma_bam_merged {
    tag   { sample_id }
    label "small"

    publishDir "${params.output}/Alignment/BAM_files", mode: 'copy',
        saveAs: { fn ->
            if (fn.endsWith('_merged_alignment_sorted.bam')   ||
                fn.endsWith('_unmerged_alignment_sorted.bam'))
                    "Standard/$fn"
            else if (fn.endsWith('_merged_alignment_dedup.bam') ||
                     fn.endsWith('_unmerged_alignment_dedup.bam'))
                    "Deduped/$fn"
            else
                    null
        }

    input:
        path  indexfiles
        tuple val(sample_id), path(merged_fq), path(unmerged_fq), path(merged_sam), path(unmerged_sam)

    output:
        tuple val(sample_id), path("${sample_id}_merged_alignment_sorted.bam"),   emit: merged_bam
        tuple val(sample_id), path("${sample_id}_unmerged_alignment_sorted.bam"), emit: unmerged_bam

        tuple val(sample_id), path("${sample_id}_merged_alignment_dedup.bam"),    emit: merged_dedup_bam,    optional: true
        tuple val(sample_id), path("${sample_id}_unmerged_alignment_dedup.bam"),  emit: unmerged_dedup_bam,  optional: true

    script:
    if( !(params.deduped in ["N", "Y"]) )
        error "Invalid --deduped flag: ${params.deduped}. Use Y or N."
    """
    set -euo pipefail

    # ── helpers ──────────────────────────────────────────────────
    has_sam()   { [ "\$(zcat -f "\$1" 2>/dev/null | head -c 1 | wc -c)" -gt 0 ]; }
    empty_bam() { printf '@HD\\tVN:1.6\\tSO:unsorted\\n' | \$SAMTOOLS view -bS -o "\$1" -; }

    # to_bam <kma sam> <fastq> <mode> <read group> <out prefix>
    to_bam() {
        if has_sam "\$1"; then
            \$PYTHON3 $baseDir/bin/kma_sam_fix.py --trim-end-indels --sam "\$1" --fastq "\$2" --mode "\$3" \\
                --rg-id "\$4" --sample ${sample_id} \\
            | \$SAMTOOLS calmd -Q -u - ${kmaRef(indexfiles)} \\
            | \$SAMTOOLS view -@ ${task.cpus} -b ${params.samtools_flag} - \\
            | \$SAMTOOLS sort -@ ${task.cpus} -n -o "\$5"_alignment_sorted.bam -
        else
            echo "[INFO] No KMA output for \$5 — creating empty BAM"
            empty_bam "\$5"_alignment_sorted.bam
        fi

        if [ "${params.deduped}" == "Y" ]; then
            if has_sam "\$1"; then
                \$SAMTOOLS fixmate -@ ${task.cpus} -m "\$5"_alignment_sorted.bam tmp_fix.bam
                \$SAMTOOLS sort    -@ ${task.cpus} tmp_fix.bam -o tmp_fix.srt.bam
                \$SAMTOOLS markdup -r -@ ${task.cpus} tmp_fix.srt.bam "\$5"_alignment_dedup.bam
                rm -f tmp_fix.bam tmp_fix.srt.bam
            else
                empty_bam "\$5"_alignment_dedup.bam
            fi
        fi
    }

    to_bam ${merged_sam}   ${merged_fq}   se  ${sample_id}_merged   ${sample_id}_merged
    to_bam ${unmerged_sam} ${unmerged_fq} int ${sample_id}_unmerged ${sample_id}_unmerged
    """
}


/* ───────────────────────── single-end ───────────────────────── */

process kma_map_se {
    tag { sample_id }
    label "small"
    label "kma"

    publishDir "${params.output}/Alignment", mode: "copy", saveAs: { fn -> kmaPublish(fn) }

    input:
        path indexfiles
        tuple val(sample_id), path(read)

    output:
        tuple val(sample_id), path("${sample_id}.kma.sam.gz"), emit: sam
        path("${sample_id}.res"), emit: res
        path("${sample_id}.fsa"), emit: consensus, optional: true

    script:
    """
    set -euo pipefail
    \$KMA -i ${read} -t_db ${kmaDb(indexfiles)} -o ${sample_id} \\
        -t ${task.cpus} ${params.kma_options} ${kmaOutFlags()} -sam 2096 \\
        2> ${sample_id}.kma.log | gzip -c > ${sample_id}.kma.sam.gz
    """
}

process kma_bam_se {
    tag { sample_id }
    label "small"

    publishDir "${params.output}/Alignment/BAM_files", mode: "copy",
        saveAs: { fn -> fn.endsWith("_alignment_sorted.bam") ? "Standard/$fn" : null }

    input:
        path indexfiles
        tuple val(sample_id), path(read), path(sam)

    output:
        tuple val(sample_id), path("${sample_id}_alignment_sorted.bam"), emit: bam

    script:
    """
    set -euo pipefail

    \$PYTHON3 $baseDir/bin/kma_sam_fix.py --trim-end-indels --sam ${sam} --mode se \\
        --fastq ${read} --rg-id ${sample_id} --sample ${sample_id} \\
    | \$SAMTOOLS calmd -Q -u - ${kmaRef(indexfiles)} \\
    | \$SAMTOOLS view -@ ${task.cpus} -b ${params.samtools_flag} - \\
    | \$SAMTOOLS sort -@ ${task.cpus} -o ${sample_id}_alignment_sorted.bam -

    \$SAMTOOLS index ${sample_id}_alignment_sorted.bam
    """
}
