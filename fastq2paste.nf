process trim {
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

process map{

    input:
        val filename
        val genome

    output:
        path "${filename}.sam"

    script:
    """
    bwameth.py --reference ${genome} ${filename}_1_val_1.fq.gz ${filename}_2_val_2.fq.gz > ${filename}.sam
    """
}

process sort{

    input:
        val filename

    output:
        path "${filename}.bam"

    script:
    """
    samtools sort -m 3G -@ 5 ${filename}.sam > ${filename}.bam
    """
}

process call{

    input:
        val filename
        val genome

    output:
        path "${filename}_CpG.bedgraph"
    
    script:
    """
    MethylDackel extract -@ 5 ${genome} ${filename}.bam
    """
}

process filtercalls{

    input:
        val filename
    
    output:
        path "${filename}_list"

    script:
    """
    perl getatleast10_bgfrombedgraph.pl  <(fgrep chr ${filename}_CpG.bedGraph)  | sort -k1,1 -k2,2n  > ${filename}_list
    """
}

process makebigwig{ 

    input:
        val filename
        val chrom_sizes

    output:
        path "${filename}.bigwig"

    script:
    """
    bedGraphToBigWig ${filename}_list ${chrom.sizes}  ${filename}.bigwig
    """
}

process bwaverageoverbed{

    input:
        val filename
        val regionsbed

    output:
        path "${filename}.tab"

    script:
    """
    bigWigAverageOverBed ${filename}.bigwig ${regionsbed} ${filename}.tab
    """
}

process filterregions{

    input:
        val filename

    output:
        path "${filename}_past"

    script:
    """
    echo ${filename}.tab > ${filename}_past; cat ${filename}.tab | perl -wlane '$x="NA"; if($F[2]>=3){$x=$F[-1];}print "$x";' >> ${filename}_past;
    """
}