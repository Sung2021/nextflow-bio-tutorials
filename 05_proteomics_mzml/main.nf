#!/usr/bin/env nextflow

/*
 * 05_proteomics_mzml — mzML Processing Pipeline
 *
 * Concepts covered:
 *   - R-based processes (Spectra, limpa, DROmics)
 *   - Channel.fromPath() for non-paired inputs
 *   - Branching logic (group vs dose-response)
 *   - Linking Nextflow with existing R analysis code
 *   - params validation and --help pattern
 */

nextflow.enable.dsl = 2

// ── Parameters ──────────────────────────────────────────────────────────────
params.mzml_dir    = "testdata/proteomics/mzml"
params.mode        = "dose_response"   // "group" or "dose_response"
params.peptide_csv = "testdata/proteomics/peptides.csv"
params.sample_meta = "testdata/proteomics/sample_metadata.csv"
params.outdir      = "results/05_proteomics"

// ── Help message ────────────────────────────────────────────────────────────
def helpMessage() {
    log.info """
    =====================================================
     05_proteomics_mzml — mzML Processing Pipeline
    =====================================================

    Usage:
      nextflow run 05_proteomics_mzml/main.nf [options]

    Options:
      --mzml_dir      PATH   Directory containing .mzML files (default: ${params.mzml_dir})
      --mode          STR    Analysis mode: 'group' or 'dose_response' (default: ${params.mode})
      --peptide_csv   PATH   Peptide quantification CSV (default: ${params.peptide_csv})
      --sample_meta   PATH   Sample metadata CSV (default: ${params.sample_meta})
      --outdir        PATH   Output directory (default: ${params.outdir})
      --help                 Show this help message

    Modes:
      group          Run limpa differential expression analysis (treated vs control)
      dose_response  Run DROmics benchmark dose analysis

    Example:
      nextflow run 05_proteomics_mzml/main.nf --mode group \\
          --mzml_dir data/mzml --peptide_csv data/peptides.csv
    """.stripIndent()
}

if (params.help) {
    helpMessage()
    exit 0
}

// ── Validate parameters ─────────────────────────────────────────────────────
def valid_modes = ['group', 'dose_response']
if (!valid_modes.contains(params.mode)) {
    error "ERROR: --mode must be one of ${valid_modes}. Got: '${params.mode}'"
}

// ── Processes ───────────────────────────────────────────────────────────────

process LOAD_SPECTRA {
    tag "load_mzml"
    label 'process_medium'

    input:
    path mzml_dir

    output:
    path "raw_spectra.rds"

    script:
    """
    #!/usr/bin/env Rscript
    library(Spectra)
    files <- list.files("${mzml_dir}", pattern = "\\\\.mzML\$", full.names = TRUE)
    if (length(files) == 0) stop("No mzML files found in ${mzml_dir}")
    sp <- Spectra(files)
    cat("Loaded", length(sp), "spectra\\n")
    saveRDS(sp, "raw_spectra.rds")
    """
}

process PREPROCESS {
    tag "preprocess"
    label 'process_medium'

    input:
    path raw_rds

    output:
    path "clean_spectra.rds"

    script:
    """
    #!/usr/bin/env Rscript
    library(Spectra)
    sp <- readRDS("${raw_rds}")
    sp <- sp |>
        filterEmptySpectra() |>
        filterIntensity(c(100, Inf)) |>
        filterMzRange(c(300, 2000))
    cat("Retained", length(sp), "spectra\\n")
    saveRDS(sp, "clean_spectra.rds")
    """
}

process QC_PLOTS {
    tag "qc"
    label 'process_low'
    publishDir "${params.outdir}/qc", mode: 'copy'

    input:
    path clean_rds

    output:
    path "tic.png"
    path "ms_levels.png"

    script:
    """
    #!/usr/bin/env Rscript
    library(Spectra)
    sp  <- readRDS("${clean_rds}")
    ms1 <- filterMsLevel(sp, 1)

    png("tic.png", width = 1200, height = 800, res = 120)
    plot(spectraData(ms1)\$rtime, spectraData(ms1)\$totIonCurrent,
         type = "l", main = "TIC", xlab = "RT (s)", ylab = "TIC",
         col = "steelblue", lwd = 2)
    dev.off()

    png("ms_levels.png", width = 800, height = 600, res = 120)
    barplot(table(msLevel(sp)), main = "MS Level Distribution",
            col = c("lightblue", "lightcoral"))
    dev.off()
    """
}

process FEATURE_EXTRACTION {
    tag "features"
    label 'process_medium'
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path clean_rds

    output:
    path "features.csv"

    script:
    """
    #!/usr/bin/env Rscript
    library(Spectra)
    sp  <- readRDS("${clean_rds}")
    ms2 <- filterMsLevel(sp, 2)
    df <- data.frame(
        scan     = acquisitionNum(ms2),
        rtime    = rtime(ms2),
        prec_mz  = precursorMz(ms2),
        bpi      = sapply(intensity(ms2), max),
        tic      = sapply(intensity(ms2), sum),
        npeaks   = sapply(peaksData(ms2), nrow)
    )
    write.csv(df, "features.csv", row.names = FALSE)
    cat("Extracted", nrow(df), "features\\n")
    """
}

process LIMPA_DEA {
    tag "dea"
    label 'process_medium'
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path peptide_csv
    path sample_meta

    output:
    path "dea_results.csv"
    path "volcano.png"

    script:
    """
    #!/usr/bin/env Rscript
    library(limpa); library(limma)
    pep   <- read.csv("${peptide_csv}")
    meta  <- read.csv("${sample_meta}")

    L <- newLimpa(pep, peptide_id = "Peptide", protein_id = "Protein",
                  sample_id = "Sample", intensity = "Intensity")
    L <- addTargets(L, targets = meta, sample_id = "Sample",
                    condition_id = "condition")
    L <- estimateDPC(L)
    L <- DPCquant(L)

    design <- model.matrix(~ 0 + meta\$condition)
    colnames(design) <- levels(factor(meta\$condition))
    fit  <- limmaFit(L, design = design)
    fit  <- eBayes(fit)
    cont <- makeContrasts(treated - control, levels = design)
    fit2 <- contrasts.fit(fit, cont)
    fit2 <- eBayes(fit2)
    res  <- topTable(fit2, number = Inf, adjust.method = "BH")
    write.csv(res, "dea_results.csv")

    sig <- subset(res, adj.P.Val < 0.05 & abs(logFC) > 1)
    png("volcano.png", width = 900, height = 800, res = 120)
    plot(res\$logFC, -log10(res\$adj.P.Val), pch = 20, cex = 0.6,
         col = "grey60", main = "Volcano Plot",
         xlab = "log2FC", ylab = "-log10(adj.P)")
    points(sig\$logFC, -log10(sig\$adj.P.Val), col = "firebrick", pch = 20)
    abline(h = -log10(0.05), v = c(-1, 1), col = "steelblue", lty = 2)
    dev.off()
    """
}

process DROMICS_BMD {
    tag "bmd"
    label 'process_medium'
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path peptide_csv
    path sample_meta

    output:
    path "bmd_results.csv"
    path "bmd_plot.png"

    script:
    """
    #!/usr/bin/env Rscript
    library(limpa); library(limma); library(DRomics)
    pep  <- read.csv("${peptide_csv}")
    meta <- read.csv("${sample_meta}")

    # Quantify proteins
    L <- newLimpa(pep, peptide_id = "Peptide", protein_id = "Protein",
                  sample_id = "Sample", intensity = "Intensity")
    L <- addTargets(L, targets = meta, sample_id = "Sample",
                    condition_id = "condition")
    L <- estimateDPC(L)
    L <- DPCquant(L)
    expr <- proteinExpression(L)

    # Build DROmics input (column names = dose)
    dose_vec <- meta\$dose[match(colnames(expr), meta\$Sample)]
    dr_df    <- cbind(item = rownames(expr), expr)
    colnames(dr_df)[-1] <- dose_vec
    tmp <- tempfile(fileext = ".csv")
    write.csv(dr_df, tmp, row.names = FALSE)

    o <- continuousomicdata(tmp)
    s <- itemselect(o, select.method = "quadratic", FDR = 0.01)
    f <- drcfit(s, progressbar = FALSE)
    b <- bmdcalc(f, z = 1, x = 10)

    write.csv(b\$res, "bmd_results.csv", row.names = FALSE)
    png("bmd_plot.png", width = 1000, height = 800, res = 120)
    bmdplot(b, BMDtype = "zSD")
    dev.off()
    """
}

// ── Workflow ────────────────────────────────────────────────────────────────

workflow {
    mzml_ch    = Channel.fromPath(params.mzml_dir, type: 'dir', checkIfExists: true)
    peptide_ch = Channel.fromPath(params.peptide_csv, checkIfExists: true)
    meta_ch    = Channel.fromPath(params.sample_meta, checkIfExists: true)

    // Common steps: load → preprocess → QC + features
    LOAD_SPECTRA(mzml_ch)
    PREPROCESS(LOAD_SPECTRA.out)
    QC_PLOTS(PREPROCESS.out)
    FEATURE_EXTRACTION(PREPROCESS.out)

    // Branching by study mode
    if (params.mode == "group") {
        LIMPA_DEA(peptide_ch, meta_ch)
    } else {
        DROMICS_BMD(peptide_ch, meta_ch)
    }
}
