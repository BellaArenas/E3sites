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
        path table
        val dsspPDB
        val dsspAFfull
        val dsspAFdom
    output:
        path "arocageProcessed_fb.tsv"
    
    publishDir "$launchDir/arocage_processing", mode: 'copy'
    
    script:
    """
    python3 /home/fzheng/bin/e3sites/arocageFilterBuried.py --df $table --dssp $dsspPDB $dsspAFfull $dsspAFdom
    """
}



process arocageFilterOccupied {
    input: 
        path table
        val structPDB
        val structAFfull
        val structAFdom
    output:
        path "arocageProcessed_fo.tsv"
    
    publishDir "$launchDir/arocage_processing", mode: 'copy'
    
    script:
    """
    python3 /home/fzheng/bin/e3sites/arocageFilterOccupied.py --df $table --path_struct $structPDB $structAFfull $structAFdom
    """
}


process arocageConcatOverlapping {
    input: 
        path table
        val siftTable
    output:
        path "arocageProcessedFinal.tsv"
    
    publishDir "$launchDir/arocage_processing", mode: 'copy'
    
    script:
    """
    python3 /home/fzheng/bin/e3sites/arocageConcatOverlapping.py --df $table --sift_table $siftTable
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
    
    publishDir "$launchDir/structs", mode: 'copy'
    script:
    """
    python3 /home/fzheng/bin/e3sites/addVolptsToPdb.py --model $model --struct $allstruct --table $sitemapTable --original $structPDB $structAFfull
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
    
    script:
    """
    lsTables=($allTables)
    header=`head -n 1 \$lsTables`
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
    echo -e \"\$header\" | cat - $allGeoFiles > siteGeoFeatures_aggregated.tsv
    """
}


process makeDisplayTables {
    
    input:
        path sitemapTable
        path geometricTable
        path uniprotTable
        path structAvailTable
        path processedArocageTable
        path domainTable
        path domainDefTable
    output:
        path('*.tsv')
    cache false

    publishDir "$launchDir", mode: 'copy'
    script:
    
    """
    python3 /home/fzheng/bin/e3sites/makeDisplayTables.py --uniprot $uniprotTable --savail $structAvailTable --aro $arocageTable --dom $domainTable --domdef $domainDefTable --sm $sitemapTable --geo $geometricTable
    """
    
}


workflow {
    
    siftTable = Channel.of(params.siftTable)
    PDBpath = Channel.of(params.PDBpath)
    AFpath = Channel.of(params.AFpath)
    domainTable = Channel.of(params.domainTable)
    
    // list uniprot IDs
    // uniprotIDs = Channel.fromPath(params.uniprotTable).splitCsv(header: true, sep: '\t').map{ "${it.Uniprot}" }
    
    // aromatic cage
    
    arocageMapResidue( params.arocageTable, siftTable, params.humanUniprotTable )
    arocageFilterBuried( arocageMapResidue.out, params.dsspPDB, params.dsspAFfull, params.dsspAFdom )
    arocageFilterOccupied( arocageFilterBuried.out, PDBpath, AFpath, params.AFdompath )
    processedArocageTable = arocageConcatOverlapping( arocageFilterOccupied.out, siftTable )
    
    // site map
    
    // originalStructs = Channel.fromPath( "${params.structDir}/original/*.pdb" ) // need to link to the original folder where the files are saved
    volptsStructs = Channel.fromPath( "${params.structDir}/volpts/*.pdb" )
    structs = volptsStructs.map{ [it.simpleName, it] } //simpleName is the string before the first dot in filename, should name input files carefully
    
    
    addVolptsToPdb(structs.groupTuple(), params.sitemapTable, AFpath, PDBpath)
    addVolptsToPdb.out.flatten().branch {
        struct: it.toString() =~ 'src_volpts_only'
        table: it.extension == 'tsv'
            
    }
    .set { processedSitemap }
    
    concat_sitemap_table(processedSitemap.table.collect())
    
//     // put everything together
    
    allGeoFiles = generateGeometricFeatures(processedSitemap.struct, processedArocageTable, domainTable).flatten() // require local
    concat_geo_features(allGeoFiles.collect())
    
    makeDisplayTables(concat_sitemap_table.out, concat_geo_features.out, params.E3uniprotTable, params.structAvailTable, processedArocageTable, domainTable, params.domainDefTable)
    
    
}