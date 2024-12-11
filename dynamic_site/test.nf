#!/usr/bin/env nextflow 
nextflow.enable.dsl = 2

process test{
    input:
    val dom

    output:
    stdout

    script:
    """
    ls ${}
    """
}

// List of substrings to match
workflow {
    // substrings = Channel.fromPath(['s3://neomorph-structbioinformatics/ligase_mxmd/A0AVI4-D1/*/*_5-out.tgz', 's3://neomorph-structbioinformatics/ligase_mxmd/A1L020-D1/*/*_5-out.tgz'])
    // substrings.view()
    // Directory to search
    directory = 's3://neomorph-structbioinformatics/ligase_mxmd'
    // def myList = []
    // substrings.collect().subscribe{ collectedList -> myList.addAll(collectedList)} 

    // println myList
    // // Generate glob patterns for each substring
    // patterns = substrings.map { substring -> Channel.fromPath("${directory}/${substring}/${substring}_3/*_5-out.tgz") }
    // patterns.view()

    // def myList
    substrings = new File("example.txt").readLines().collect{ line -> "${directory}/${line}/*/*_5-out.tgz" }
    Channel.fromPath(substrings).map{ [it.toString().split("/")[-3], it] }.groupTuple().view()


 
}
