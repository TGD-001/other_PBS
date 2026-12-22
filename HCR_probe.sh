#gffread提取序列
grep -A 60 "LG15067.1" locust.cds.fa
grep "LG02636" LM.v3_longest.gtf > LG02636.gtf
gffread LG02636.gtf -g LM.v3.chromosome_changFormat_plus_MT.fa -x LG02636.fa
#
seq=$(tail -n +2 /histor/wangxh/tangguodong/singlecell/data/originfile/LMV3/LG02636.fa | tr -d '\n' | tr '[:lower:]' '[:upper:]')
echo "${seq}"

python probedesign.py

perl table2fa.pl LG02636_designresult LG02636_designresult.fa LG02636

blastn -db /histor/wangxh/tangguodong/singlecell/blast/locust_cds.db/locust_cds -query LG02636_designresult.fa -out LG02636_blast -evalue 0.05 -task blastn-short -word_size=25

grep "LG" LG16426_blast > LG16426_blast_number
#剩余手动选择探针
#输出结果第2列
awk '!/^#/ {print $2}' your_file.txt

perl ~/software/insitu_probe_generator/table2fa.pl lnc10_designresult lnc10_designresult.fa lnc10
######### output ###############################################
# lnc10_designresult.fa        # for blast                  #
# lnc10_designresult.fa.tsv    # for geneious primer import #
# lnc10_designresult.order.tsv # for order                  #
################################################################
blastn -db ~/database/Mp_cds -query lnc10_designresult.fa -out lnc10_blast -evalue 0.05 -task blastn-short -word_size=25 #也有genome，lncRNA等数据库可以比对
cat lnc10_blast
