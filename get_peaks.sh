name=$1
blackpath="/home/chenhy/scripts/hg19-blacklist.v2.bed "
if [ -n "$name" ] ; then
cat matching/*/*.macs2_peaks.narrowPeak |cut -f 1-3 |sort -k1,1V -k2,2n > $name.macs2.raw.bed
bedtools merge -i $name.macs2.raw.bed  > $name.macs2.bed
windowBed -w 0 -a $name.macs2.bed -b $name.macs2.raw.bed |awk '{lst[$1"\t"$2"\t"$3]=lst[$1"\t"$2"\t"$3]+1}END{for(i in lst){print i"\t"lst[i]}}' |sort -k1,1V -k2,2n |awk '$4>32 && $3-$2<1000' > $name.macs2.filter.bed
bedtools intersect -v -a $name.macs2.filter.bed -b hg19-blacklist.v2.bed  > $name.all.bed
cat $name.all.bed | awk '$1 !~ /[XY_]/' > $name.final.bed

else
    echo "Please input output name!"
fi
