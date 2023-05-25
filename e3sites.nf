#!/usr/bin/env nextflow 
nextflow.enable.dsl = 2

// change input parameters when needed
// recommend to run locally

params.E3uniprotTable = "$baseDir/inputs/E3_geneinfo.tsv"
params.arocageTable = "$baseDir/inputs/bb_2_hits_cat.tsv"
params.domainTable = "$baseDir/inputs/UPS_struct_annot_20230420.tsv"
params.domainDefTable = "$baseDir/inputs/domain_types_definition.csv"
params.structAvailTable = "$baseDir/inputs/UPS_structure_avail_20230331.tsv"
params.sitemapTable = "$baseDir/inputs/sitemap_hotspots.tsv"

params.siftTable = "/home/fzheng/work/PDB/external/SIFTS/uniprot_segments_observed.csv"
params.humanUniprotTable = "/home/fzheng/work/PDB/external/UniProt/uniprot-human-reviewed-sequence.tsv"
params.AFpath = "/home/fzheng/work/public_data/Alphafold/homo_sapiens_v3/pdb_cif"
params.AFdompath = "/home/fzheng/work/projects/degron_search/AF_domains_v2_cleaned/pdb"
params.PDBpath = "/home/fzheng/work/PDB/processed/pdb_single_chain"

params.dsspPDB = "/home/fzheng/work/PDB/processed/pdb_single_chain_derived"
params.dsspAFfull = "/home/fzheng/work/public_data/Alphafold/homo_sapiens_v3/dssp"
params.dsspAFdom = "/home/fzheng/work/projects/degron_search/AF_domains_v2_cleaned/dssp"

params.structDir = "$baseDir/inputs/structs"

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
    cache false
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
    cache false
    // publishDir "$launchDir/arocage_processing", mode: 'copy'
    
    script:
    uniprot = table.simpleName
    """
    python3 /home/fzheng/bin/e3sites/arocageConcatOverlapping.py --df $table --sift_table $siftTable
    mv arocageProcessedFinal.tsv ${uniprot}.arocageProcessedFinal.tsv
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

process addVolptsToPdb {
    
    input:
        tuple val(model), path(allstruct)
        path sitemapTable
        val structPDB
        val structAFfull
    // allstruct contains the original structure and all volpts for this model
    
    output:
        tuple path("${model}.src_volpts_only.pdb"), path("${model}.src_volpts_masif.pdb"), path("${model}.site_reindexed.tsv")
    
    publishDir "$launchDir/structs/$model", mode: 'copy'
    
    script:
    pubDir = "$launchDir/structs/$model"
    mydir = file(pubDir)
    if ( mydir.exists() == false ) { mydir.mkdirs() }

    """
    python3 /home/fzheng/bin/e3sites/addVolptsToPdb.py --model $model --struct $allstruct --table $sitemapTable --original $structAFfull $structPDB
    """
}


process generateGeometricFeatures {
        
    input:
        path structFile // src_volpts.pdb
        path processedArocageTable
        path domainTable
    
    output:
        path "*SiteGeometricFeatures_*.tsv"
    
    script:
    model = structFile.simpleName
    """
    python3 /home/fzheng/bin/e3sites/generateGeometricFeatures.py --model $model --annot $domTable --arocage $arocageTable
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
    lsTables=($allTables)
    header=`head -n 1 \$lsTables`
    sed -i '1d' $allTables
    cat $allTables | sort -k 1 > tmp.tsv
    echo -e \"\$header\" | cat - tmp.tsv > sitemap_aggregated.tsv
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
    cat $allGeoFiles | sort -k 1 > tmp.tsv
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
    output:
        path('*.tsv')

    publishDir "$launchDir", mode: 'copy'
    script:
    
    """
    python3 /home/fzheng/bin/e3sites/makeDisplayTables.py --uniprot $uniprotTable --savail $structAvailTable --aro $arocageTable --dom $domainTable --domdef $domainDefTable --sm $sitemapTable --geo $geometricTable
    """
    
}


workflow {
    
    
    // list uniprot IDs
    // uniprotIDs = Channel.fromPath(params.uniprotTable).splitCsv(header: true, sep: '\t').map{ "${it.Uniprot}" }
    
    // aromatic cage
    
    // arocageMapResidue( params.arocageTable, params.siftTable, params.humanUniprotTable )
    // arocageFilterBuried( arocageMapResidue.out, params.dsspPDB, params.dsspAFfull, params.dsspAFdom )
    // arocageFilterOccupied( arocageFilterBuried.out, params.PDBpath, params.AFpath, params.AFdompath )
    // processedArocageTable = arocageConcatOverlapping( arocageFilterOccupied.out, params.siftTable )
    
    arocageMapResidue( params.arocageTable, params.siftTable, params.humanUniprotTable )
    uniprotIDs =  arocageMapResidue.out.splitCsv(header: true, sep: '\t').map{ "${it.Uniprot}" }.unique()
    arocageFilterBuried( arocageMapResidue.out.combine(uniprotIDs), params.dsspPDB, params.dsspAFfull, params.dsspAFdom ) 
    arocageFilterOccupied( arocageFilterBuried.out, params.PDBpath, params.AFpath, params.AFdompath )
    arocageConcatOverlapping( arocageFilterOccupied.out, params.siftTable )
    processedArocageTable = concat_arocage_table(arocageConcatOverlapping.out.collect())
    
    // site map
    
    // originalStructs = Channel.fromPath( "${params.structDir}/original/*.pdb" ) // need to link to the original folder where the files are saved
//     volptsStructs = Channel.fromPath( "${params.structDir}/volpts/*.pdb" ).map{ [ it.simpleName, it ] } //simpleName is the string before the first dot in filename, should name input files carefully
    
    
//     addVolptsToPdb(volptsStructs.groupTuple(), params.sitemapTable, params.AFpath, params.PDBpath)
//     addVolptsToPdb.out.flatten().branch {
//         struct: it.toString() =~ 'src_volpts_only'
//         table: it.extension == 'tsv'
            
//     }
//     .set { processedSitemap }
    
//     concat_sitemap_table(processedSitemap.table.collect())
    
// //     // put everything together
    
//     allGeoFiles = generateGeometricFeatures(processedSitemap.struct, processedArocageTable, params.domainTable).flatten() // require local
//     concat_geo_features(allGeoFiles.collect())
    
//     makeDisplayTables(concat_sitemap_table.out, concat_geo_features.out, params.E3uniprotTable, params.structAvailTable, processedArocageTable, params.domainTable, params.domainDefTable)
    
    
}