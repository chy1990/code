set -e
set -u

peaks=$1
name=$2

#if [ -n "$peaks" ]&&[ -n "$name" ] ; then
DIR=`pwd`

for NAME in matching/* ; do 
	NA=${NAME/matching\//};
	echo ${NA}
	cd $DIR/matching/$NA
	bedtools multicov -bams ${NA}.rmdupsorted.bam  -bed ${DIR}/${peaks} > $NA.$name.counts
done
