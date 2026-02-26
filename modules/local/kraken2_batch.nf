process KRAKEN2_BATCH {
    tag "${meta.id}"
    label 'process_high'

    conda "bioconda::kraken2=2.17.1 conda-forge::pigz=2.8"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/kraken2_pigz:c88f720548c3d49a' :
        'community.wave.seqera.io/library/kraken2_pigz:be4a80723677f716' }"

    input:
    tuple val(meta), path(reads, name: 'reads/*'), val(prefixes)
    path  db
    val   save_output_fastqs
    val   save_reads_assignment

    output:
    tuple val(meta), path('*.classified{.,_}*.fastq.gz')   , optional:true, emit: classified_reads_fastq
    tuple val(meta), path('*.unclassified{.,_}*.fastq.gz') , optional:true, emit: unclassified_reads_fastq
    tuple val(meta), path('*classifiedreads.txt')          , optional:true, emit: classified_reads_assignment
    tuple val(meta), path('*report.txt')                   , emit: report
    path "versions.yml"                                    , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    reads = reads instanceof List ? reads : [reads]
    def command_inputs_file = '.inputs.txt'
    def compress_reads_command = save_output_fastqs ? "pigz -p ${task.cpus} *.fastq" : ""

    if (meta.single_end) {
        assert reads.size() == prefixes.size()
        def command_inputs = [reads, prefixes].transpose().collect { seq, prefix -> "${seq}\t${prefix}" }

        def classified_option         = save_output_fastqs    ? '--classified-out "\${PREFIX}.classified.fastq"'             : ""
        def unclassified_option       = save_output_fastqs    ? '--unclassified-out "\${PREFIX}.unclassified.fastq"'         : ""
        def readclassification_option = save_reads_assignment ? '--output "\${PREFIX}.kraken2.classifiedreads.txt"'          : '--output /dev/null'

        """
        cat <<-END_INPUTS > ${command_inputs_file}
        ${command_inputs.join('\n        ')}
        END_INPUTS

        trap "k2 clean --stop-daemon 2>/dev/null || true" EXIT

        while IFS='\t' read -r SEQ PREFIX; do
            k2 classify \\
                --use-daemon \\
                --db ${db} \\
                --threads ${task.cpus} \\
                --report "\${PREFIX}.kraken2.report.txt" \\
                ${classified_option} \\
                ${unclassified_option} \\
                ${readclassification_option} \\
                ${args} \\
                "\${SEQ}"
        done < ${command_inputs_file}

        k2 clean --stop-daemon

        ${compress_reads_command}

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            kraken2: \$(echo \$(kraken2 --version 2>&1) | sed 's/^.*Kraken version //; s/ .*\$//')
            pigz: \$( pigz --version 2>&1 | sed 's/pigz //g' )
        END_VERSIONS
        """
    } else {
        assert reads.size() / 2 == prefixes.size()
        def command_inputs = [reads.collate(2), prefixes].transpose().collect { pair, prefix -> "${pair[0]}\t${pair[1]}\t${prefix}" }

        def classified_option         = save_output_fastqs    ? '--classified-out "\${PREFIX}.classified#.fastq"'            : ""
        def unclassified_option       = save_output_fastqs    ? '--unclassified-out "\${PREFIX}.unclassified#.fastq"'        : ""
        def readclassification_option = save_reads_assignment ? '--output "\${PREFIX}.kraken2.classifiedreads.txt"'          : '--output /dev/null'

        """
        cat <<-END_INPUTS > ${command_inputs_file}
        ${command_inputs.join('\n        ')}
        END_INPUTS

        trap "k2 clean --stop-daemon 2>/dev/null || true" EXIT

        while IFS='\t' read -r FIRST_SEQ SECOND_SEQ PREFIX; do
            k2 classify \\
                --use-daemon \\
                --db ${db} \\
                --threads ${task.cpus} \\
                --report "\${PREFIX}.kraken2.report.txt" \\
                ${classified_option} \\
                ${unclassified_option} \\
                ${readclassification_option} \\
                --paired \\
                ${args} \\
                "\${FIRST_SEQ}" "\${SECOND_SEQ}"
        done < ${command_inputs_file}

        k2 clean --stop-daemon

        ${compress_reads_command}

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            kraken2: \$(echo \$(kraken2 --version 2>&1) | sed 's/^.*Kraken version //; s/ .*\$//')
            pigz: \$( pigz --version 2>&1 | sed 's/pigz //g' )
        END_VERSIONS
        """
    }
}
