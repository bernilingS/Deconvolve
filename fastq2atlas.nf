 #!/usr/bin/env nextflow

/*
 * Use echo to print 'Hello World!' to a file
 */
 process  trim {

    cpus 5
    memory '10GB'

    publishDir 'results', mode: 'copy'

    input:
     val filename

    output:
    tuple path ("${filename}_1_val_1.fq.gz"), path ("${filename}_2_val_2.fq.gz")

    script:
    workdir=params.workdir
    if (params.gz ==1)
        """
        trim_galore -j 5 --gzip --paired   $workdir/${filename}_1.fq.gz $workdir/${filename}_2.fq.gz
        """
    else if (params.gz == 0)
        """
        trim_galore -j 5 --gzip --paired   $workdir/${filename}_1.fq $workdir/${filename}_2.fq
        """
 }

 process fastq2past {

    cpus 7
    memory '15GB'

    publishDir 'results', mode: 'copy'


    input:
        val filename
        val genome
        val chrom_sizes
        val regionsbed
        tuple path(trim1),path(trim2)
        
    output:
        path "${filename}.paste", emit: pastefile
        path "${filename}.bam", emit: bamfile
        path "${filename}_CpG.bedGraph",emit: bedgraphfile

    script:
    workdir = params.workdir
    """
    bwameth.py --reference ${genome} ${trim1} ${trim2} > ${filename}.sam
    samtools sort -m 3G -@ 5 ${filename}.sam > ${filename}.bam
    MethylDackel extract -@ 5 ${genome} ${filename}.bam
    perl ${workdir}/getatleast10_bgfrombedgraph.pl  <(fgrep chr ${filename}_CpG.bedGraph)  | sort -k1,1 -k2,2n  > ${filename}_list
    bedGraphToBigWig ${filename}_list ${chrom_sizes}  ${filename}.bigwig
    bigWigAverageOverBed ${filename}.bigwig ${regionsbed} ${filename}.tab
    echo ${filename}.tab > ${filename}.paste; cat ${filename}.tab | perl -wlane '\$x="NA"; if(\$F[2]>=3){\$x=\$F[-1];}print "\$x";' >> ${filename}.paste;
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
    deconvolve = params.deconvolveexecutable
    
    """
    paste -d, $firstcol $inputfiles > Examples.csv
    python $deconvolve  --atlas_path ${tissues} Examples.csv
    """

 }

 
params.gz="1"
params.regions="$projectDir/Collected_uniq.bed"
params.firstcol="$projectDir/0.paste"
params.chromsizes = null 
params.samples = null
params.genome = null
params.atlas = null
params.workdir = projectDir
params.deconvolveexecutable="$projectDir/deconvolve.py"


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
    exit 1, "ERROR: please provide location of methatlas deconvolve.py  file via --atlas <file>"
}



    // create a channel for inputs from a CSV file
    samples_ch = Channel.fromPath(params.samples)
                        .splitCsv()
                        .map { line -> line[0] }

    // trimming
    trim(samples_ch)

    fastq2past(samples_ch,params.genome,params.chromsizes,params.regions,trim.out)    

    generateinputcsv(fastq2past.out.pastefile.collect(),params.atlas,params.firstcol)

    // convert the greeting to uppercase
 //   convertToUpper(sayHello.out)

    // collect all the greetings into one file
   // collectGreetings(convertToUpper.out.collect(), params.batch)

    // emit a message about the size of the batch
    //collectGreetings.out.count.view { "There were $it greetings in this batch" }
}