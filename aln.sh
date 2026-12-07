set -eu
DIR=`pwd`
REFa="/data/chenhy/chenhy_home/human/hg19Index/Bowtie2_Index/hg19"
rawdir=${DIR}

cd $rawdir
for NAME in `ls *.fq.gz | cut -d_ -f1 | sort | uniq ` ; do
        OUT=$NAME
        echo $OUT
        FQ1=`echo $rawdir/$NAME\_R1.fastp.fq.gz`
        FQ2=`echo $rawdir/$NAME\_R2.fastp.fq.gz`
        echo ${FQ1}
        echo ${FQ2}
        cd $DIR/matching/
        if [ ! -d $OUT ] ; then
                mkdir $OUT
        fi  
        cd $DIR/matching/$OUT/

        echo "start bowtie2 aligning"

        bowtie2 -p 10 -x ${REFa} -1 ${FQ1} -2 ${FQ2} 2> ${NAME}.bowtie2.log  | samtools view -@ 10 -bS > ${NAME}.bam

        echo "samtools filtering and sort"

        samtools view -@ 10 -bf 2 -F 12 -q 20 ${NAME}.bam | samtools sort -m 4G -@ 10 - > ${NAME}.sorted.bam

        echo "samtools rmdup"

        samtools rmdup ${NAME}.sorted.bam ${NAME}.rmdup.bam

        echo "sambamba sort dedup bam and creating index"

        sambamba sort -t 10 -o ${NAME}.rmdupsorted.bam ${NAME}.rmdup.bam

        echo "macs2 call peak"
        macs2 callpeak -t ${NAME}.rmdupsorted.bam -f BAMPE -g hs -s 38 --bw=100 -m 10 30 -p 1e-3 -n $NAME.macs2

        echo "making bw by BPM"
        if [ ! -f *bw ] ; then 
        bamCoverage -b ${NAME}.rmdupsorted.bam -o ${NAME}.bw --numberOfProcessors 10 --normalizeUsing BPM -p 6 2> ${NAME}.bw.log
        fi  

        echo "changing conda env to py37 and start macs2 call peak"
       #conda activate py27
        #/data/chenhy/biosoft/MACS-1.4.2/bin/macs14 -t ${NAME}.rmdupsorted.bam -p 1e-3 -f BAM -g hs -n $NAME.macs14 &
done

