set -eu
IN=$1
OUT=$2

cd ${IN}
for NAME in `ls *.fq.gz | sed -r 's/_R[12].fq.gz//g' | sort -u |less` ;  do
    FQ1=`echo $NAME\_R1.fq.gz`
    FQ2=`echo $NAME\_R2.fq.gz`
    echo ${FQ1}
    echo ${FQ2}
    time fastp -q 15 -u 40 -n 0 -c -g -l 20 -w 10 \
    --in1 ${FQ1} --in2 ${FQ2} \
    --out1 ${OUT}/${NAME}_R1.fastp.fq.gz \
    --out2 ${OUT}/${NAME}_R2.fastp.fq.gz \
    -h ${OUT}/report/${NAME}.html 2> ${OUT}/report/${NAME}.fastp.log 
done
