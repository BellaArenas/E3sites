#!/usr/bin/env nextflow 
nextflow.enable.dsl = 2
// include { transfer_af2pdb } from './transfer_af2pdb.nf'
// include { runMasif; runPesto } from './ppiscore.nf'
// //static pipeline

// inputs: .mae or .pdb , csv with info to use AF2 (uniroID and residue boundaries), csv with info to use pdb struct (pdb entry and chain ID - maybe even multiple chains)

// workflow: runMasif, runPesto, findStructures, runTMalign, addPotentialToPdb


process runMasif {
    debug true
    container '811989901785.dkr.ecr.us-west-2.amazonaws.com/fzheng/dmasif:nextflow'
    label 'gpu'
    publishDir "${params.outdir}/${params.runname}/masif/" , mode: 'copy'

    input:
        tuple val(id), path(pdb) // single chain pdb file

    output:
        tuple val(tag), path (pdb), path("output/*/pointcloud.pdb"), emit: masif


    script:
        if( pdb.simpleName =~ /AF/ ) {
            // Extract the UniProt ID
            def uniprot_id = pdb.simpleName.tokenize('-')[1]
            println "Extracted Masif UniProt ID: ${uniprot_id}"

            // Keep the rest of the file name for the tag
            tag0 = uniprot_id
            tag = "${tag0}_A"
            """
            python3 /root/masif_scripts/masif_site_single.py $pdb A ${tag0}
            """
        }
        else if (pdb.simpleName =~ /^[A-Za-z0-9]{4}_[A-Z]$/) {
            pid = pdb.simpleName.substring(0, 4)
            cid = pdb.simpleName.substring(5, 6)
            tag = "${pid}_${cid}"
            println "Extracted Masif ID: ${tag}"
            """
            python3 /root/masif_scripts/masif_site_single.py $pdb $cid $pid$cid
            """
        }
        else {
            tag0 = pdb.simpleName.replaceAll('_', '-')
            tag = "${tag0}_A"
            println "Extracted Masif ID: ${tag}"
            """
            python3 /root/masif_scripts/masif_site_single.py $pdb A ${tag0}
            """
        }

}

process runPesto {
    container '811989901785.dkr.ecr.us-west-2.amazonaws.com/fzheng/pesto'
    label 'gpu'
    publishDir "${params.outdir}/${params.runname}/pesto", mode: 'copy'

    input:
        tuple val(id), path(pdb)

    output:
        tuple val(tag), path("${tag}_i0.pdb"), emit: pesto

    script:
    if( pdb.simpleName =~ /AF/ ) {
        tag0 = pdb.simpleName.tokenize('-')[1]
        tag = "${tag0}_A"
        println "Extracted Pesto UniProt ID: ${tag}"
    }
    else if (pdb.simpleName =~ /^[A-Za-z0-9]{4}_[A-Z]$/) {
        pid = pdb.simpleName.substring(0, 4)
        cid = pdb.simpleName.substring(5, 6)
        tag = "${pid}_${cid}"
        println "Extracted Pesto ID: ${tag}"
    }
    else {
        tag0 = pdb.simpleName.replaceAll('_', '-')
        tag = "${tag0}_A"
        println "Extracted Pesto ID: ${tag}"
    }
    """
    # Rename the input PDB file to match the ID
    cp ${pdb} ${tag}_i0.pdb

    # Define the working directory
    wd=\$(realpath .)

    # Change to the PeSTo directory and run the Python script
    cd /home/fzheng/PeSTo
    /home/fzheng/mambaforge/envs/pesto/bin/python3 apply_model.py --data-path \$wd/${id}.pdb

    # Return to the working directory
    cd \$wd
    """
}

process findStructures {
    debug true
    input:
        val uniprot_id
        path structAvailTable
    
    output:
        path "pdb_chain.txt", optional: true

    // publishDir "${params.outdir}/${params.runname}", mode: "copy"

    script:
    """
    findStructures.py --uid $uniprot_id --savail $structAvailTable
    """
}

process runTMalign {
    publishDir "${params.outdir}/${params.runname}/tmalign/${uniprot_id}", mode: 'copy', pattern: "*.txt"
    errorStrategy 'ignore'
    debug true
    input: 
        tuple val(uniprot_id), path(af_file), path(pdb_files)
        
    output:
        tuple val(uniprot_id), path(pdb_files), emit: tmalign
        path("*.txt"), emit: tmalign_output
    
    script:
    """
    runTMalign.py --af $af_file --pdb $pdb_files 

    # Extract TM1 and TM2 values from the TMalign.txt file
    TM1=\$(awk 'NR==2 {print \$3}' *TMalign.txt)
    TM2=\$(awk 'NR==2 {print \$4}' *TMalign.txt)

    # Define a threshold for alignment
    THRESHOLD=0.8

    # Check if either TM1 or TM2 is below the threshold
    if (( \$(awk "BEGIN {print (\$TM1 < \$THRESHOLD)}") )) && (( \$(awk "BEGIN {print (\$TM2 < \$THRESHOLD)}") )); then
        echo "Alignment is too low (TM1: \$TM1, TM2: \$TM2). Killing the process."
        exit 1
    fi
    """
}

process addPotentialToPdb {

    publishDir "${params.outdir}/${params.runname}/addPotentialToPdb/${model}", mode: 'copy'
    
    input:
        tuple val(model), path(original), path(masif), path(pesto)

    output:
        path("${model}.add_masif.pdb")
     
    script:
    """
    addPotentialToPdb.py --model $model --original $original --masif_path $masif --pesto_path $pesto
    """
}

process checkBoundaries {
    publishDir "${params.outdir}/${params.runname}/checkBoundaries/${uniprot_id}", mode: 'copy'
    debug true
    
    input:
        tuple val(uniprot_id), path(AF_file), val(boundaries)

    output:
        tuple val(uniprot_id), path("AF-${uniprot_id}-${boundaries.replace(';', '_')}.pdb"), emit: subset_pdb

    script:
    """
    checkBoundaries.py --uniprot_id $uniprot_id --AF_file $AF_file --boundaries "$boundaries" --output_file AF-${uniprot_id}-${boundaries.replace(';', '_')}.pdb
    """
}

process alignStructures {
    publishDir "${params.outdir}/${params.runname}/alignStructures/${uniprot_id}", mode: 'copy'//, pattern: "${uniprot_id}.pdb"
    debug true
    errorStrategy 'ignore'

    input:
        tuple val(uniprot_id), path(target_pdb), path(mobile_pdb) // Mobile and target PDB files

    output:
        tuple val(uniprot_id), path(target_pdb), path("${mobile_pdb.simpleName}.pdb"), emit: aligned_pdbs

    script:
    """
    structureAlignment.py --mobile $mobile_pdb --target $target_pdb --output ${mobile_pdb.simpleName}.pdb
    """
}

def extractIdFromPath(path) {
    def basename = path.toString().tokenize('/')[-1] // Extract the base name of the file

    // Check for AlphaFold pattern (e.g., AF-Q96SW2.pdb)
    def afMatcher = (basename =~ /^AF-([A-Za-z0-9]+)\.pdb$/)
    if (afMatcher) {
        return ["${afMatcher[0][1]}", true] // Return the UniProt ID and mark as AlphaFold
    }

    // Check for PDB pattern (e.g., 6boy_B.pdb)
    def pdbMatcher = (basename =~ /^([A-Za-z0-9]{4})_([A-Za-z])\.pdb$/)
    if (pdbMatcher) {
        return ["${pdbMatcher[0][1]}_${pdbMatcher[0][2]}", false] // Return PDB ID and chain
    }

    // Fallback: Use the full base name without the extension
    def fallbackId = basename.replaceFirst(/\.pdb$/, '') // Remove the .pdb extension
    return [fallbackId, false] // Return the base name and mark as not AlphaFold
}

def isAF(id) {
    def matcher = (id =~ /([OPQ][0-9][A-Z0-9]{3}[0-9]|A0A[A-Z0-9]{7})/)
    
    if (matcher) {
        return ["${matcher[0][1]}", true]
    } else if (id.startsWith('AF-')) {
        def parts = id.tokenize('-')
        return [parts[1], true] 
    } else {
        return [id, false] // fallback if needed
    }
}

workflow {
    DEBUG = false
    inputFile = file(params.input)
    println("Input file: ${inputFile}")
    structAvailTable = file(params.structAvailTable)
    println("Struct avail table: ${structAvailTable}")

   
    if (inputFile.name.endsWith('.pdb')) {
        def uniprot_id = null
        def AF = false // Initialize AF to avoid "No such variable" error

        (uniprot_id, AF) = extractIdFromPath(inputFile.toString())
        println("Extracted Workflow ID: ${uniprot_id}")
        println("Is AlphaFold: ${AF}")

        if (AF) {
            findStructures(uniprot_id, params.structAvailTable)
                .splitCsv()
                //.view()
                .set{ pdb_id }

            if (DEBUG) {
                pdb_id.view{
                    println("PDB IDs: ${it}")
                }
            }
            
            pdb_id.map{ [
                    it[0], 
                    file("${params.PDBpath}/${it[1].substring(1,3)}/${it[1]}.pdb") // the PDB single chain structure
                    ] 
                }.filter{ it[1].exists() }
            .set{ pdb_file }

            if (DEBUG) {
                pdb_file.view{
                    println("PDB files: ${it}")
                }
            }
            
            pdb_file.map { [
                    it[0], 
                    file("${params.AFpath}/AF-${it[0]}-F1-model_v3.pdb"), // the AF structure
                    it[1] 
                ] 
            }.filter { it[1].exists() && it[2].exists() } // Check if both [1] and [2] exist
            .set { tm_inputs }

                
            if (DEBUG) {
                tm_inputs.view{
                println("TMAlign inputs: ${it}")
                }
            }
                        
            runTMalign(tm_inputs)

            if (DEBUG) {
                runTMalign.out.tmalign.view{
                println("TMAlign results: ${it}")
                }
            }

            def af_uniprot_id = "AF-${uniprot_id}"

            Channel.of([af_uniprot_id, file("${params.AFpath}/AF-${uniprot_id}-F1-model_v3.pdb")])
                .concat(runTMalign.out.tmalign)
                .filter { it[1].exists() }
                .set { tmalign_results }

            if (DEBUG) {
                tmalign_results.view {
                println("Combined TMAlign results: ${it}")
                }
            }
        }
        else {
            tmalign_results = Channel.of([uniprot_id, inputFile])

            if (DEBUG) {
                tmalign_results.view {
                println("PDB Input for Masif and Pesto: ${it}")
                }
            }
        }

        runMasif(tmalign_results)
            .set { masif_results }
        
        if (DEBUG) {
            masif_results.view{
            println("Masif results: ${it}")
            }
        }

        runPesto(tmalign_results)
            .map { result ->
            def pestoFile = result[1]
            def sampleID = pestoFile.name.substring(0, pestoFile.name.indexOf('_i0.pdb')) // Extract the part before '_i0.pdb'
            [
                sampleID, // Extracted sample ID (e.g., 8cvp_B)
                pestoFile // The corresponding file path
            ]
        }
        .filter { it[1].exists() }
        .set { pesto_results }
        
        if (DEBUG) {
            pesto_results.view {
            println("Pesto resilts: ${it}")
            }
        }

        masif_results
            .join(pesto_results)
            .set { add_potential_inputs }

        if (DEBUG) {
            add_potential_inputs.view {
            println("Add Potential inputs: ${it}")
            }
        }
        
        addPotentialToPdb(add_potential_inputs)
        
    
    } else if (inputFile.name.endsWith('.csv')) {

        Channel
            .fromPath(inputFile)
            .splitCsv(skip: 1) 
            .map { row ->
                def (uniprot_id, is_af) = isAF(row[0])
                [uniprot_id, row[1], is_af]
            }
            .set { csv_branches } 
        
        csv_branches
            .branch {
                af: it[2] == true 
                pdb: it[2] != true  
            }
            .set { csv_branches } 

        if (DEBUG) {
            csv_branches.af.view { println "AlphaFold entries 1: ${it}" }
            csv_branches.pdb.view { println "PDB entries 1: ${it}" }
        }


        csv_branches.af
            .map { row ->
                def (uniprot_id, boundaries) = [row[0], row[1]]
                [
                    uniprot_id,
                    file("${params.AFpath}/AF-${uniprot_id}-F1-model_v3.pdb"), 
                    boundaries
                ]
            }
            .filter { it[1].exists() }
            .set { af_channel }


        csv_branches.pdb
            .map { row ->
                def (pdb_id, chain) = [row[0], row[1]]
                [
                    pdb_id,
                    file("${params.PDBpath}/${pdb_id.substring(1, 3)}/${pdb_id}_${chain}.pdb")                ]
            }
            .filter{ it[1].exists() }
            .set { pdb_channel }


        if (DEBUG) {
            af_channel.view { println "AlphaFold entries 2: ${it}" }
            pdb_channel.view { println "Non-AlphaFold entries 2: ${it}" }
        }

        checkBoundaries(af_channel)
            .set { boundaries_output }

        if (DEBUG) {
            boundaries_output.view { println "Boundaries Output: ${it}" }
        }

        boundaries_output
            .map { tuple -> 
                tuple[0] // Extract the UniProt ID
            }
            .set {extracted_uniprot_id }

        findStructures(extracted_uniprot_id, params.structAvailTable)
            .splitCsv()
            .set { af_pdb_id }

        if (DEBUG) {
            af_pdb_id.view { println "PDB IDs from AlphaFold: ${it}" }
        }

        boundaries_output
            .combine(af_pdb_id, by: 0)
            .map { tuple -> 
                [
                    tuple[0], // UniProt ID
                    tuple[1],
                    file("${params.PDBpath}/${tuple[2].substring(1, 3)}/${tuple[2]}.pdb") 
                ]
            }
            .filter { it[2].exists() }
            .set { af_tm_inputs }

        if (DEBUG) {
            af_tm_inputs.view { println "TM Inputs: ${it}" }
        }

        alignStructures(af_tm_inputs)
            // .map { tuple ->
            //     [
            //         tuple[0], // UniProt ID
            //         tuple[1], // Aligned AlphaFold structure
            //         tuple[2]  // PDB structure
            //     ]
            // }
            .set { aligned_tm_inputs }

        if (DEBUG) {
            aligned_tm_inputs.view { println "Aligned TM Inputs: ${it}" }
        }

        runTMalign(aligned_tm_inputs)
        // runTMalign(af_tm_inputs)


        if (DEBUG) {
            runTMalign.out.tmalign.view { println "TMAlign results from AlphaFold: ${it}" }
        }

        pdb_channel
            .concat(runTMalign.out.tmalign)
            .concat(boundaries_output)
            .set { combined_channel }

        if (DEBUG) {
            combined_channel.view { println "Combined entries: ${it}" }
        }

        runMasif(combined_channel)
            .set { masif_results }
        
        if (DEBUG) {
            masif_results.view{
            println("Masif results: ${it}")
            }
        }

        runPesto(combined_channel)
            .map { result ->
            def pestoFile = result[1] // The file path
            def sampleID = pestoFile.name.substring(0, pestoFile.name.indexOf('_i0.pdb')) // Extract the part before '_i0.pdb'
            [
                sampleID, // Extracted sample ID (e.g., 8cvp_B)
                pestoFile // The corresponding file path
            ]
        }
        .filter { it[1].exists() }
        .set { pesto_results }
        
        if (DEBUG) {
            pesto_results.view {
            println("Pesto results: ${it}")
            }
        }

        masif_results
            .join(pesto_results)
            .set { add_potential_inputs }

        if (DEBUG) {
            add_potential_inputs.view {
            println("Add Potential inputs: ${it}")
            }
        }
            
        addPotentialToPdb(add_potential_inputs)
        
    } else {
        println("Unsupported file type: ${inputFile.name}")
        exit 1
    }

    // addPotentialToPdb(AF, uniprot_id, runMasif.out.masif[1], runPesto.out.pesto[1])
    // addPotentialToPdb.out.view()
}
        
