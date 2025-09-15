 #!/usr/bin/env nextflow

/*
 * Use echo to print 'Hello World!' to a file
 */
 process  gziptrim {

    publishDir 'results', mode: 'copy'

    input:
     val filename

    output:
    path "${filename}_1_val_1.fq.gz"
    path "${filename}_2_val_2.fq.gz"

    script:
    """
    trim_galore -j 5 --gzip --paired   ${filename}_1.fq.gz ${filename}_2.fq.gz
    """
 }

  process  nogziptrim {

    publishDir 'results', mode: 'copy'

    input:
     val filename

    output:
    path "${filename}_1_val_1.fq.gz"
    path "${filename}_2_val_2.fq.gz"

    script:
    """
    trim_galore -j 5 --gzip --paired   ${filename}_1.fq ${filename}_2.fq
    """
 }

 process fastq2past {

    publishDir 'results', mode: 'copy'


    input:
        val filename
        val genome
        val chrom_sizes
        val regionsbed
        path wuascht

    output:
        path "${filename}.paste", emit: pastefile
        path "${filename}.bam", emit: bamfile
        path "${filename}.bedGraph",emit: bedgraphfile

    script:
    """
    bwameth.py --reference ${genome} ${filename}_1_val_1.fq.gz ${filename}_2_val_2.fq.gz > ${filename}.sam
    samtools sort -m 3G -@ 5 ${filename}.sam > ${filename}.bam
    MethylDackel extract -@ 5 ${genome} ${filename}.bam
    perl getatleast10_bgfrombedgraph.pl  <(fgrep chr ${filename}_CpG.bedGraph)  | sort -k1,1 -k2,2n  > ${filename}_list
    bedGraphToBigWig ${filename}_list ${chrom_sizes}  ${filename}.bigwig
    bigWigAverageOverBed ${filename}.bigwig ${regionsbed} ${filename}.tab
    echo ${filename}.tab > ${filename}_past; cat ${filename}.tab | perl -wlane '\$x="NA"; if(\$F[2]>=3){\$x=\$F[-1];}print "\$x";' >> ${filename}_past;
    """
 }

 process generateinputcsv{

    publishDir 'results', mode: 'copy'


    input:
        path inputfiles
        path tissues
        path firstcol


    output:
        path "Examples.csv"
        path "Examples_deconv_output.csv"
        path "Examples_deconv.png"
    
    script:
    """
    paste -d, $firstcol $inputfiles > Examples.csv
    python deconvolve.py  --atlas_path ${tissues} Examples.csv
    """

 }

 
 params.zscore="1"
 params.regions="Collected_uniq.bed"
 params.firstcol="0.paste"
 params.chromsizes = null 
 params.samples = null
 params.genome = null
 params.atlas = null

workflow {
    
 if( !params.samples ) {
    exit 1, "ERROR: please provide a sample list via --samples <file>"
}
if( !params.genome ) {
    exit 1, "ERROR: please provide a genome via --genome <file>"
}
if( !params.chromsizes ) {
    exit 1, "ERROR: please provide a chromsizes file via --chromsizes <file>"
}
if( !params.atlas ) {
    exit 1, "ERROR: please provide a methatlas  file via --atlas <file>"
}



    // create a channel for inputs from a CSV file
    samples_ch = Channel.fromPath(params.samples)
                        .splitCsv()
                        .map { line -> line[0] }

    // trimming
    gziptrim(samples_ch)

    fastq2past(samples_ch,params.genome,params.chromsizes,params.regions,gziptrim.out)    

    generateinputcsv(fastq2past.out.pastefile.collect(),params.atlas,params.firstcol)

    // convert the greeting to uppercase
 //   convertToUpper(sayHello.out)

    // collect all the greetings into one file
   // collectGreetings(convertToUpper.out.collect(), params.batch)

    // emit a message about the size of the batch
    //collectGreetings.out.count.view { "There were $it greetings in this batch" }
}