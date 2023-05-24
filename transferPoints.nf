#!/usr/bin/env nextflow 
nextflow.enable.dsl = 2

params.uniprotTable = "$baseDir/inputs/E3_geneinfo.tsv"
params.structAvailTable = "$baseDir/inputs/UPS_structure_avail_20230331.tsv"
params.sitemapTable = "$baseDir/inputs/sitemap_hotspots.tsv"

params.AFpath = "/home/fzheng/work/public_data/Alphafold/homo_sapiens_v3/pdb_cif"
params.PDBpath = "/home/fzheng/work/PDB/processed/pdb_single_chain"


process prepareTMalign {
    // this only needs to be done once
        
    input: 
        val uniprotID
        val AFpath
        val PDBpath
        path structAvailTable
        
        
    output:
        path "*.txt", optional: true
    //why this isn't cached?
    publishDir "$launchDir/TMalign/$uniprotID", mode: 'copy'
    
    script:
    pubDir = "$launchDir/TMalign/$uniprotID"
    mydir = file(pubDir)
    if ( mydir.exists() == false ) { mydir.mkdirs() }
    """
    python3 /home/fzheng/bin/e3sites/prepareTMalign.py --uid $uniprotID --savail $structAvailTable --af_path $AFpath --pdb_path $PDBpath
    """
}


process transferPointsAf2Pdb {
    cache false
    input: 
        val PDBpath
        path sitemapTable
        tuple val(model), path(TMresults)
    
    output:
        path "transformed_points_${model}.tsv", optional: true
    script:
    """
    python3 /home/fzheng/bin/e3sites/transferPointsAf2Pdb.py --sitemap $sitemapTable --model $model --tmfiles $TMresults --pdb_path $PDBpath
    """
}


process concat_transferred_points {
    input:
        path allfiles
    
    output:
        path "transformed_points_aggregated.tsv"
    
    publishDir "$launchDir", mode: 'copy'
    
    script:
    """
    lsTables=($allfiles)
    header=`head -n 1 \$lsTables`
    sed -i '1d' $allfiles
    cat $allfiles | sort -k 3 > tmp.tsv
    echo -e \"\$header\" | cat - tmp.tsv > transformed_points_aggregated.tsv
    """
    
}



workflow {
    
    PDBpath = Channel.of(params.PDBpath)
    
    // list uniprot IDs
    uniprotIDs = Channel.fromPath(params.uniprotTable).splitCsv(header: true, sep: '\t').map{ "${it.Uniprot}" }
    
    prepareTMalign(uniprotIDs, 
                   params.AFpath,
                   PDBpath,
                   params.structAvailTable)
    TMresults = prepareTMalign.out.flatten().map{ [it.simpleName, it] }
    
    transferPointsAf2Pdb(PDBpath, params.sitemapTable, TMresults.groupTuple()) // why this doesn't start
    
    concat_transferred_points(transferPointsAf2Pdb.out.collect())
}