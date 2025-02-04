#!/usr/bin/env nextflow 
nextflow.enable.dsl = 2

process findStructures {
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
    // this only needs to be done once
        
    input: 
        tuple val(uniprot_id), path(af_file), path(pdb_files)
        
        
    output:
        path "*.txt", optional: true

    publishDir "${params.outdir}/${params.runname}/tmalign/${uniprot_id}", mode: 'copy'
    
    script:
    """
    runTMalign.py --af $af_file --pdb $pdb_files
    """
}


process transferPointsAf2Pdb {
    input: 
        path sitemapTable
        tuple val(uniprot_id), path(pdb_files), path(tm_results), path(ligand_info)
        // what will happen if ligand_info is null 
    
    output:
        path "transformed_points_${uniprot_id}.tsv", optional: true

    script:
    """
    transferPointsAf2Pdb.py --sitemap $sitemapTable --uniprot $uniprot_id --tmfiles $tm_results
    """
}


process concat_transferred_points {
    input:
        path allfiles
    
    output:
        path "transformed_points_aggregated.tsv"
    
    publishDir "${params.outdir}/${params.runname}", mode: 'copy'
    
    script:
    """
    lsTables=($allfiles)
    header=`head -n 1 \$lsTables`
    sed -i '1d' $allfiles
    cat $allfiles | sort -k4,4 -k3,3 > tmp.tsv
    echo -e \"\$header\" | cat - tmp.tsv > transformed_points_aggregated.tsv
    """
    
}



workflow transfer_af2pdb {
    
    
    // list uniprot IDs
    Channel.fromPath(params.E3uniprotTable)
        .splitCsv(header: true, sep: '\t')
        .map{ "${it.Uniprot}" }
        .set{ uniprot_id }
    
    // uniprot_id.view()
    // System.exit(1)

    findStructures(uniprot_id, params.structAvailTable)
        .splitCsv()
        .set{ pdb_id }
    
    pdb_id.map{ [
            it[0], 
            file("${params.PDBpath}/${it[1].substring(1,3)}/${it[1]}.pdb") // the PDB single chain structure
            ] 
        }.filter{ it[1].exists() }
        .groupTuple()
        .set{ pdb_file }
    
    pdb_file.map{ [
            it[0], 
            file("${params.AFpath}/AF-${it[0]}-F1-model_v3.pdb"), // the AF structure
            it[1] 
            ] 
        }.filter{ it[1].exists() }
        .set{ tm_inputs }

    runTMalign(tm_inputs)
        .map{ [it[0].simpleName.split("_")[0], it] }
        .set{ tm_results }
    
    pdb_id.map{ [
            it[0],
            file("${params.ligandInfoPath}/${it[1].substring(1,3)}/${it[1].substring(0,4)}.ligand.json")
            ]
        }.unique()
        .filter{ it[1].exists() }
        .groupTuple()
        .set{ ligand_info }
    
    pdb_file.join( tm_results ).join( ligand_info, remainder: true ).set{ transfer_inputs }
    
    // transfer_inputs.view()
    // System.exit(1)

    transferPointsAf2Pdb(
      params.sitemapTable, 
      transfer_inputs
      ) 
    
    concat_transferred_points(
      transferPointsAf2Pdb.out.collect()
      )

    emit: concat_transferred_points.out
    // TODO: for new ligases structures in PDB, calculate MASIF and PeSTo if they do not exist
}
