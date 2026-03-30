#!/usr/bin/env nextflow

/*
 * 01_hello_channels — Nextflow DSL2 Basics
 *
 * Concepts covered:
 *   - process definition (input / output / script)
 *   - Channel.of(), Channel.fromList()
 *   - operators: map, collect, view
 *   - workflow block
 */

nextflow.enable.dsl = 2

// ── Parameters ──────────────────────────────────────────────────────────────
params.greeting = "Hello"
params.names    = "Alice,Bob,Charlie"

// ── Processes ───────────────────────────────────────────────────────────────

process SAY_HELLO {
    /*
     * Takes a name string and produces a greeting file.
     */
    tag "$name"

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
    /*
     * Merges all individual greeting files into one summary.
     */
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path greeting_files

    output:
    path "all_greetings.txt"

    script:
    """
    cat ${greeting_files} > all_greetings.txt
    echo "---"                 >> all_greetings.txt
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
    COLLECT_GREETINGS.out.view { "Result: $it" }
}
