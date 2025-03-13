#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

process mxmd {
  container "811989901785.dkr.ecr.us-west-2.amazonaws.com/fzheng/schrodinger"
  publishDir "${params.outdir}/${params.runname}/mxmd_output", mode: 'copy'

  label 'schrodinger'
  errorStrategy 'finish'
  
  input:
    path mae
    val n_sim
    val eq_time
    val pr_time
    val solvent_list
  
  output:
    // path("${label}_3/${label}_mxmd_*_5-out.tgz"), emit: mxmd_files
    // path("*_multisim.log"), emit: mxmd_log_files
    path("*"), emit: mxmd_files
    
    
  script:
  label = mae.baseName
  """
  mxmd.py --inp $mae --n_sim $n_sim \
    --eq_time $eq_time --pr_time $pr_time --solvent_list $solvent_list --max_jobs 4
  cat *_multisim.log
  """
}


if (params.input.endsWith('.csv')) {
  params.input = file(params.input)
  runmode = "standard"
} else if (params.input.endsWith('.mae')) {
  params.input = file(params.input)
  runmode = "mxmd"
} else {
  throw new Exception("Input file must be a .csv or .mae file")
}

workflow {
println "Running in $runmode mode"
println "Input file: $params.input"
println "Output directory: ${params.outdir}/${params.runname}"
println "Number of simulations: $params.n_sim"
println "Equilibration time: $params.eq_time"
println "Production time: $params.pr_time"
println "Solvent list: $params.solvent_list"

if (runmode == "mxmd") {
  mxmd(
    file(params.input), 
    params.n_sim, 
    params.eq_time, 
    params.pr_time, 
    params.solvent_list
  )
}

 
}