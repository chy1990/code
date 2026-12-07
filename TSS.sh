#!/bin/bash
SEND_THREAD_NUM=3
tmp_fifofile="/tmp/$$.fifo"
mkfifo "$tmp_fifofile"
exec 6<>"$tmp_fifofile"

for ((i=0;i<$SEND_THREAD_NUM;i++));do
        echo                                        
done >&6

dir=`pwd`;
cd $dir/matching
samples=`ls -d * `
for NAME in $samples ; do
	read -u6
	{
	    echo $NAME;
	    cd $dir/matching/$NAME
	    bedtools bamtobed -i $NAME.rmdupsorted.bam > $NAME.bed
	    bedtools coverage -counts -a $dir/hg19.2k_body_2k.bed -b $NAME.bed >$NAME.gene_body_2kb.cover 
	    sleep 3
	    echo >&6
	}&
	pid=$!
	echo $pid
done
wait
exec 6>&-

wait

for NAME in $samples ;do
	cd $dir/matching/$NAME
	if [ ! -s $NAME.gene_body_2kb.cover.res ] ; then
#	    reads=`grep -Po "(?<=Uniquely mapped reads number \|\t).+" *Log.final.out`
        reads=`grep "aligned concordantly exactly 1 time" *.bowtie2.log |awk '{print $1}'`
	    awk 'OFS="\t"{lst[$5]+=$7*1000/($3-$2);gene[$4]=0}END{for(i in lst){print i,lst[i]*1000000/length(gene)/'$reads'}}' $NAME.gene_body_2kb.cover |sort -k1,1V > $NAME.gene_body_2kb.cover.res &
        fi
done;

wait
cd $dir
Rscript /home/chenhy/scripts/plot_distribution.R 

