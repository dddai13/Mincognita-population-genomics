ID=$1

makeblastdb -in Mh_t2t.pep -dbtype prot -out Mh_db
makeblastdb -in MiB.pep -dbtype prot -out MiB_db

blastp \
    -query ${ID}.pep \
    -db MiB_db \
    -out ${ID}_MiB.raw.blast \
    -evalue 1e-5 \
    -outfmt 6 \
    -max_target_seqs 5 \
    -max_hsps 1 \
    -num_threads 50

LC_ALL=C sort -k1,1 -k12,12gr -k11,11g -k2,2 \
    ${ID}_MiB.raw.blast \
    | awk '!seen[$1]++' > ${ID}_MiB.blast

cat ${ID}.bed MiB.bed > ${ID}_MiB.gff

MCSanX ${ID}_MiB
