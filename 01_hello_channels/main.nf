#!/usr/bin/env nextflow

/*
 * 01_hello_channels — Nextflow DSL2 Basics
 *
 * Concepts covered:
 *   - process definition (input / output / script)
 *   - Channel.of(), Channel.fromList()
 *   - operators: map, collect, view
 *   - workflow block
 *   - params validation and --help pattern
 */

nextflow.enable.dsl = 2

// ── Parameters ──────────────────────────────────────────────────────────────
params.greeting = "Hello"
params.names    = "Alice,Bob,Charlie"

// ── Help message ────────────────────────────────────────────────────────────
def helpMessage() {
    log.info """
    =====================================================
     01_hello_channels — Nextflow DSL2 Basics
    =====================================================

    Usage:
      nextflow run 01_hello_channels/main.nf [options]

    Options:
      --greeting   STR   Greeting prefix (default: ${params.greeting})
      --names      STR   Comma-separated names (default: ${params.names})
      --outdir     PATH  Output directory (default: ${params.outdir})
      --help             Show this help message

    Example:
      nextflow run 01_hello_channels/main.nf --names "Alice,Bob,Charlie"
    """.stripIndent()
}

if (params.help) {
    helpMessage()
    exit 0
}

// ── Validate parameters ─────────────────────────────────────────────────────
if (!params.names || params.names.trim().isEmpty()) {
    error "ERROR: --names must not be empty. Provide comma-separated names."
}

// ── Processes ───────────────────────────────────────────────────────────────

process SAY_HELLO {
    tag "$name"
    label 'process_low'

    input:
    val name

    output:
    path "${name}.txt"

    script:
    """
    echo "${params.greeting}, ${name}!" > ${name}.txt
    """
}

process COLLECT_GREETINGS {
    label 'process_low'
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path greeting_files

    output:
    path "all_greetings.txt"

    script:
    """
    cat ${greeting_files} > all_greetings.txt
    echo "---"                                          >> all_greetings.txt
    echo "Total: \$(wc -l < all_greetings.txt) greetings" >> all_greetings.txt
    """
}

// ── Workflow ────────────────────────────────────────────────────────────────

workflow {
    // Create a channel from comma-separated names
    names_ch = Channel.of(params.names.tokenize(','))

    // Fan-out: run SAY_HELLO for each name
    greetings_ch = SAY_HELLO(names_ch)

    // Fan-in: collect all outputs, then merge
    COLLECT_GREETINGS(greetings_ch.collect())

    // View results
    COLLECT_GREETINGS.out.view { file -> "Result: ${file}" }
}
