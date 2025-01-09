#!/usr/bin/env nextflow 
nextflow.enable.dsl = 2

// Example:
// nextflow run ligand_test.nf --outdir /home/fzheng/work/one-off/sb-443 --runname testL --input inputs/site_list_241218.csv

process extract_mxmd_score_from_log {
    errorStrategy 'finish'

    input:
    tuple val(domain), path(file)

    output:
    path "*.mxmd_score.tsv"

    publishDir "${params.outdir}/${params.runname}/${domain}", mode: "copy"

    script:
    """
    extract_mxmd_score_from_log.py $file
    """
}

// List of substrings to match
workflow {

    lines = Channel.fromPath(params.input).splitCsv()

    mxmd_log_files = lines.map{ l -> [
        "${l[0]}-D${l[1]}", 
        file("${params.mxmd_path}/${l[0]}-D${l[1]}/${l[0]}-D${l[1]}_multisim.log")
        ] }.unique()
        .filter{ it[1].exists() }
    // mxmd_log_files.view()

    extract_mxmd_score_from_log(mxmd_log_files)
    
}
