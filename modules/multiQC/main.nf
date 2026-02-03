nextflow.enable.dsl=2

// ------------------ params ------------------
params.multiqc_input_dir = (params.multiqc_input_dir ?: '').trim()
params.outdir            = (params.outdir ?: 'xenium_multiqc_results').trim()

// ---------------- sanity checks -------------
if( !params.multiqc_input_dir ) {
    exit 1, "Please provide --multiqc_input_dir"
}
if( !file(params.multiqc_input_dir).exists() ) {
    exit 1, "Input path does not exist: ${params.multiqc_input_dir}"
}

// ---------------- MultiQC process ----------------
process RUN_MULTIQC_FILES {

    tag 'multiqc'
    publishDir "${params.outdir}/multiqc", mode: 'copy'
    cpus 2
    memory '4 GB'
    container 'multiqc/multiqc:v1.32'

    input:
    val INPUT_DIR

    output:
    path "Xenium-QC-summary_multiqc_report.html", emit: report
    path "Xenium-QC-summary_multiqc_report_data", emit: data
    path "versions.yml",                           emit: versions

    script:
    """
    set -euo pipefail
    shopt -s nullglob

    echo "Scanning: ${INPUT_DIR}"

    : > multiqc_files.txt

    # Expand known Xenium analysis paths (quietly skip if missing)
    CANDIDATES=(
        "${INPUT_DIR}/analysis/umap/"*/"projection.csv"
        "${INPUT_DIR}/analysis/clustering/"*/"clusters.csv"
        "${INPUT_DIR}/analysis/diffexp/"*/"differential_expression.csv"
        "${INPUT_DIR}/analysis/pca/"*/*.csv
    )

    for f in "\${CANDIDATES[@]}"; do
        [[ -f "\$f" ]] && printf '%s\n' "\$f" >> multiqc_files.txt
    done

    # ---- Quick metrics to force a valid report via custom_content ----
    proj_file=\$(grep -m1 '/umap/.*/projection\\.csv\$' multiqc_files.txt || true)
    if [[ -n "\$proj_file" && -f "\$proj_file" ]]; then
        n_proj=\$(awk 'NR>1{c++} END{print c+0}' "\$proj_file" || echo 0)
    else
        n_proj=0
    fi
    n_cluster=\$(grep '/clustering/.*/clusters\\.csv\$'             multiqc_files.txt | wc -l | tr -d ' ' || echo 0)
    n_diffexp=\$(grep '/diffexp/.*/differential_expression\\.csv\$' multiqc_files.txt | wc -l | tr -d ' ' || echo 0)
    n_pca=\$(grep '/pca/.*\\.csv\$'                                 multiqc_files.txt | wc -l | tr -d ' ' || echo 0)

    cat > _xenium_mqc.csv <<CSV
    id,num_umap_points,num_cluster_files,num_diffexp_files,num_pca_csvs
    Xenium,\$n_proj,\$n_cluster,\$n_diffexp,\$n_pca
    CSV

    # With --file-list, the ONLY analysis dir must be that list file; include custom CSV explicitly
    printf '%s\n' "\$(pwd)/_xenium_mqc.csv" >> multiqc_files.txt
    awk '!seen[\$0]++' multiqc_files.txt > multiqc_files.dedup.txt
    mv multiqc_files.dedup.txt multiqc_files.txt

    echo "MultiQC will receive \$(wc -l < multiqc_files.txt) paths"

    multiqc --force \\
        --file-list multiqc_files.txt \\
        --title 'Xenium QC summary' \\
        --filename 'Xenium-QC-summary_multiqc_report.html' \\
        -o .

    {
        echo 'MULTIQC:'
        multiqc --version | sed -e 's/^multiqc, version /  multiqc: /'
    } > versions.yml
    """
}

// ---------------- workflow -----------------
workflow {
    RUN_MULTIQC_FILES(params.multiqc_input_dir)
}
