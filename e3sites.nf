#!/usr/bin/env nextflow 
nextflow.enable.dsl = 2

// change input parameters when needed
// require to run locally

params.E3uniprotTable = "$baseDir/inputs/E3_geneinfo.tsv"
params.domainTable = "$baseDir/inputs/UPS_struct_annot_20230420.tsv"
params.domainDefTable = "$baseDir/inputs/domain_types_definition.csv"
params.structAvailTable = "$baseDir/inputs/UPS_structure_avail_20230331.tsv"
params.sitemapTable = "$baseDir/inputs/sitemap_hotspots.tsv"
params.structDir = "$baseDir/inputs/structs/"
params.PDBtransferTable = "$baseDir/inputs/transformed_points_aggregated.tsv" // catalog of PDB files profiled in this analysis
params.mxmdAttempted = "$baseDir/inputs/MXMD_attempted.txt"
params.mxmdFailed = "$baseDir/inputs/MXMD_failed.txt"
params.conservation = "$baseDir/inputs/ligase_conservation.tsv"

// outside resource
params.siftTable = "/home/fzheng/work/PDB/external/SIFTS/uniprot_segments_observed.csv"
params.humanUniprotTable = "/home/fzheng/work/PDB/external/UniProt/uniprot-human-reviewed-sequence.tsv"

params.AFpath = "/home/fzheng/work/public_data/Alphafold/homo_sapiens_v3/pdb_cif"
params.AFdompath = "/home/fzheng/work/projects/degron_search/AF_domains_v2_cleaned/pdb"
params.PDBpath = "/home/fzheng/work/PDB/processed/pdb_single_chain"

params.masifPath = "/home/fzheng/work/projects/masif"

params.dsspPDB = "/home/fzheng/work/PDB/processed/pdb_single_chain_derived"
params.dsspAFfull = "/home/fzheng/work/public_data/Alphafold/homo_sapiens_v3/dssp"
params.dsspAFdom = "/home/fzheng/work/projects/degron_search/AF_domains_v2_cleaned/dssp"


// outside tools
params.pymolPath = "/home/fzheng/work/tools/pymol/bin/pymol"
params.confind = "/home/fzheng/work/tools/confind"
params.rotLib = "/home/fzheng/work/tools/rotlibs" // used by confind



process arocageFindTriangles {
    input:
        val model
        val structAFfull
        val structPDB
        val confindPath
        val rotLib
        
    output:
        path "${model}_triangles.tsv"
            
    script:
    """
    python3 /home/fzheng/bin/e3sites/arocageFindTriangles.py --model $model --path_struct $structAFfull $structPDB --path_confind $confindPath $rotLib
    """
}


process concat_aro_triangles {
    input:
        path allTables
    output:
        path "arocageTriangles.tsv"
    
    publishDir "$launchDir/arocage_processing", mode: 'copy'
    
    script:
    """
    lsTables=($allTables)
    header=`head -n 1 \$lsTables`
    sed -i '1d' $allTables
    cat $allTables | sort -t\$'\t' -k1,3 > tmp.tsv
    echo -e \"\$header\" | cat - tmp.tsv > arocageTriangles.tsv
    """
}


process arocageMapResidue {
    input: 
        path rawArocageTable
        val siftTable
        val humanUniprotTable
    output:
        path "arocageProcessed_map.tsv"
    
    publishDir "$launchDir/arocage_processing", mode: 'copy'
    
    script:
    """
    python3 /home/fzheng/bin/e3sites/arocageMapResidue.py --df $rawArocageTable --sift_table $siftTable --uniprot_table $humanUniprotTable
    """
}


process arocageFilterBuried {
    input: 
        tuple path(table), val(uniprot)
        val dsspPDB
        val dsspAFfull
        val dsspAFdom
    output:
        path "${uniprot}.arocageProcessed_fb.tsv"
    
    // publishDir "$launchDir/arocage_processing", mode: 'copy'
    
    script:
    """
    python3 /home/fzheng/bin/e3sites/arocageFilterBuried.py --df $table --dssp $dsspPDB $dsspAFfull $dsspAFdom --uniprot $uniprot
    mv arocageProcessed_fb.tsv ${uniprot}.arocageProcessed_fb.tsv
    """
}


process arocageFilterOccupied {
    input: 
        path table
        val structPDB
        val structAFfull
        val structAFdom
    output:
        path "${uniprot}.arocageProcessed_fo.tsv"
    // publishDir "$launchDir/arocage_processing", mode: 'copy'
    script:
    uniprot = table.simpleName
    """
    python3 /home/fzheng/bin/e3sites/arocageFilterOccupied.py --df $table --path_struct $structPDB $structAFfull $structAFdom
    mv arocageProcessed_fo.tsv ${uniprot}.arocageProcessed_fo.tsv
    """
}


process arocageConcatOverlapping {
    input: 
        path table
        val siftTable
    output:
        path "${uniprot}.arocageProcessedFinal.tsv", optional: true
    // publishDir "$launchDir/arocage_processing", mode: 'copy'
    
    script:
    uniprot = table.simpleName
    """
    python3 /home/fzheng/bin/e3sites/arocageConcatOverlapping.py --df $table --sift_table $siftTable
    [[ -f arocageProcessedFinal.tsv ]] && mv arocageProcessedFinal.tsv ${uniprot}.arocageProcessedFinal.tsv || exit 0
    """
}


process concat_arocage_table {
    input:
        path allTables
    output:
        path "arocageProcessedFinal.tsv"
    
    publishDir "$launchDir/arocage_processing", mode: 'copy'
    script:
    """
    lsTables=($allTables)
    header=`head -n 1 \$lsTables`
    sed -i '1d' $allTables
    cat $allTables | sort -k 1 > tmp.tsv
    echo -e \"\$header\" | cat - tmp.tsv > arocageProcessedFinal.tsv
    """
}


process addMasifToPdb {
    // cache false
    input:
        val model
        val structAFfull
        val structPDB
        val masifPath
    output:
        path("${model}.add_masif.pdb")
     
    script:
    """
    python3 /home/fzheng/bin/e3sites/addMasifToPdb.py --model $model --original $structAFfull $structPDB --masif_path $masifPath
    """
}


process addVolptsToPdb {
    
    input:
        tuple val(model), path(allstruct)
        path sitemapTable
    // allstruct contains the original structure and all volpts for this model
    
    output:
        tuple path("${model}.src_volpts_masif.pdb"), path("${model}.site_reindexed.tsv")
    
    publishDir "$launchDir/structs/$model", mode: 'copy' // I think subdirectory can be auto created
    
    script:
    // adding the below will stop caching - I think it makes pubDir an input (changing after every run), thus not good
        
    // pubDir = "$launchDir/structs/$model"
    // mydir = file(pubDir)
    // if ( mydir.exists() == false ) { mydir.mkdirs() }

    """
    python3 /home/fzheng/bin/e3sites/addVolptsToPdb.py --model $model --struct $allstruct --table $sitemapTable
    """
}


process generateGeometricFeatures {
        
    input:
        path structFile // add_masif_volpts.pdb
        path processedArocageTable
        path domainTable
        val masifPath
    
    output:
        path "*SiteGeometricFeatures_*.tsv"
    
    script:
    model = structFile.simpleName
    """
    python3 /home/fzheng/bin/e3sites/generateGeometricFeatures.py --model $model --annot $domainTable --arocage $processedArocageTable --masif_path $masifPath
    """
    
}


process concat_sitemap_table {
    input:
        path allTables
    output:
        path "sitemap_aggregated.tsv"
    
    publishDir "$launchDir", mode: 'copy'
    script:
    """
    header=`cat $allTables | grep Model | head -n 1`
    sed -i '1d' $allTables
    echo -e \"\$header\" | cat - $allTables > sitemap_aggregated.tsv
    """
    
}


process concat_geo_features {
    
    input:
        path allGeoFiles
    
    output:
        path "siteGeoFeatures_aggregated.tsv"
    
    publishDir "$launchDir", mode: 'copy'
    script:
    """
    lsTables=($allGeoFiles)
    header=`head -n 1 \$lsTables`
    sed -i '1d' $allGeoFiles
    cat $allGeoFiles | sort -t\$'\t' -k1,2 -k12,12n > tmp.tsv
    echo -e \"\$header\" | cat - tmp.tsv > siteGeoFeatures_aggregated.tsv
    """
}


process makeDisplayTables {
    
    input:
        path sitemapTable
        path geometricTable
        path E3uniprotTable
        path structAvailTable
        path processedArocageTable
        path domainTable
        path domainDefTable
        path mxmdFailed
        path mxmdAttempt
        path PDBtransferTable
        
    output:
        path('*.tsv')

    publishDir "$launchDir", mode: 'copy'
    script:
    
    """
    python3 /home/fzheng/bin/e3sites/makeDisplayTables.py --uniprot $E3uniprotTable --savail $structAvailTable --aro $processedArocageTable --dom $domainTable --domdef $domainDefTable --sm $sitemapTable --geo $geometricTable --md_failed $mxmdFailed --md_attempt $mxmdAttempt --pdb_attempt $PDBtransferTable
    """
    
}


process conservationPerStructure {
    
    input:
        path tsvFiles
        val siftTable
        val conservationFile
    
    output:
        path "e3site_conservation.tsv"
    
    publishDir "$launchDir", mode: 'copy'
    
    """
    python3 /home/fzheng/bin/e3sites/conservationPerStructure.py --df e3site_structures.tsv --conservation $conservationFile --sift $siftTable
    """

}

process makePymolSession {
    
    input:
        path structFile
        path tsvFiles
        val pymolPath
        
    output:
        path "${model}.pse"
        
        
    publishDir "$launchDir/structs/$model", mode: 'copy'
    
    script:
    model = structFile.simpleName
    """
    python3 /home/fzheng/bin/e3sites/makePymolSession_1.py --pdb $structFile --df e3site_features.tsv
    ${pymolPath} -cq /home/fzheng/bin/e3sites/makePymolSession_2.py -- params.json
    """
    
}

workflow {
    
    
    // list uniprot IDs
    // uniprotIDs = Channel.fromPath(params.E3uniprotTable).splitCsv(header: true, sep: '\t').map{ "${it.Uniprot}" }
    
    // site map
    
    afIDs = Channel.fromPath(params.mxmdAttempted).splitCsv().map{ "${it[0]}" }
    pdbIDs = Channel.fromPath(params.PDBtransferTable).splitCsv(header: true, sep: '\t').map{ "${it.PDB_CHAIN}" }.unique()
    modelIDs = afIDs.concat(pdbIDs)
    
    addMasifToPdb(modelIDs, params.AFpath, params.PDBpath, params.masifPath) // also need a list of PDB
    
    masifStruct = addMasifToPdb.out.toSortedList().flatten() 
    volptsStructs = Channel.fromPath( "${params.structDir}/volpts/*.pdb" )
    
    allStructs = masifStruct.concat(volptsStructs).toSortedList().flatten().map{ [it.simpleName, it] }
     
    addVolptsToPdb(allStructs.groupTuple(sort: true), params.sitemapTable) //can't be cached, don't know why
    
    addVolptsToPdb.out.toSortedList().flatten().branch {
        struct: it.toString() =~ 'src_volpts_masif'
        table: it.extension == 'tsv'
            
    }
    .set { processedSitemap }
    
    concat_sitemap_table(processedSitemap.table.toSortedList())
    
    
    // aromatic cage
    
    arocageFindTriangles(modelIDs, params.AFpath, params.PDBpath, params.confind, params.rotLib)
    concat_aro_triangles(arocageFindTriangles.out.toSortedList())
    
    arocageMapResidue( concat_aro_triangles.out, params.siftTable, params.humanUniprotTable )
    uniprotIDs =  arocageMapResidue.out.splitCsv(header: true, sep: '\t').map{ "${it.Uniprot}" }.unique()
    arocageFilterBuried( arocageMapResidue.out.combine(uniprotIDs), params.dsspPDB, params.dsspAFfull, params.dsspAFdom ) 
    arocageFilterOccupied( arocageFilterBuried.out, params.PDBpath, params.AFpath, params.AFdompath )
    arocageConcatOverlapping( arocageFilterOccupied.out, params.siftTable )
    processedArocageTable = concat_arocage_table(arocageConcatOverlapping.out.collect())
    
    // put everything together
    
    generateGeometricFeatures(processedSitemap.struct, processedArocageTable, params.domainTable, params.masifPath) // require local
    concat_geo_features(generateGeometricFeatures.out.toSortedList())
    
    makeDisplayTables(concat_sitemap_table.out, concat_geo_features.out, params.E3uniprotTable, params.structAvailTable, processedArocageTable, params.domainTable, params.domainDefTable, params.mxmdFailed, params.mxmdAttempted, params.PDBtransferTable)
    conservationPerStructure(makeDisplayTables.out, params.siftTable, params.conservation)
    makePymolSession(processedSitemap.struct, makeDisplayTables.out, params.pymolPath)
}
