[TOC]

#!/bin/bash
    #  Authors: Jia Liu
    #  Update: 2025-12-18

    # 设置软件/数据库(database,db)和工作目录(work directory,wd)并进入wd
    # **每次打开Rstudio必须运行下面3行**
    pwd
    db=/c/public
    wd=/f/00_doctor/03_data/19_Cell-PC/16S_Con_DSS_TRXA_PC/analysis
    cd ${wd}


## 1. 了解工作目录和起始文件

    #1. 原始测序数据保存于seq目录，通常以`.fq.gz`结尾，每个样品一对文件
    mkdir -p seq
    ls -lsh seq
    #2. 样本信息，即实验设计 metadata.tsv，保存在最终结果result目录
    mkdir -p result
    #3. 分析流程pipeline.sh，每个项目复制一份，再进行个性化修改
    #4. 创建临时文件存储目录，分析结束可删除
    mkdir -p temp

### 1.1. metadata.tsv 实验设计文件

    #cat查看前3行，-A显示符号
    cat -A result/metadata.tsv | head -n3
    #windows用户如果结尾有^M，运行sed命令去除，并cat -A检查结果
    sed -i 's/\r/\n/' result/metadata.tsv
    cat -A result/metadata.tsv | head -n3

### 1.2. seq/*.fq.gz 原始测序数据
time gunzip seq/*fastq.gz

## 2. 合并双端序列并按样品重命名 Merge paired reads and label samples

 
    time for i in `tail -n+2 result/metadata.tsv | cut -f 1`;do
      ${db}/win/vsearch --fastq_mergepairs seq/${i}_1.fastq --reverse seq/${i}_2.fastq \
      --fastqout temp/${i}.merged.fastq --relabel ${i}.
    done &
    
    #合并所有样品至同一文件
    cat temp/*.merged.fastq > temp/all.fq
    
    #查看文件大小
    ls -lsh temp/all.fq
    
    #查看序列名.之前是否为样本名，样本名绝不允许有.
    head -n 6 temp/all.fq|cut -c1-60


## 3. 切除引物与质控 Cut primers and quality filter

    time ${db}/win/vsearch --fastx_filter temp/all.fq \
      --fastq_stripleft 0 --fastq_stripright 0 \
      --fastq_maxee_rate 0.01 \
      --fastaout temp/filtered.fa \
      --fastq_qmax 42

    # 查看文件前2行，了解fa文件格式
    head -n 2 temp/filtered.fa


## 4. 去冗余挑选OTU/ASV Dereplicate and cluster/denoise

### 4.1 序列去冗余 Dereplication

    # 并添加miniuniqusize最小为10或1/1M，去除低丰度噪音并增加计算速度
    # -sizeout输出丰度, --relabel必须加序列前缀，否则文件头不正常
    time ${db}/win/vsearch --derep_fulllength temp/filtered.fa \
      --output temp/uniques.fa --relabel Uni --minuniquesize 10 --sizeout
    #高丰度非冗余序列非常小(<2Mb),名称后有size和频率
    ls -lsh temp/uniques.fa
    head -n 2 temp/uniques.fa

### 4.2  denoise ASV


    #ASV去噪 Denoise: predict biological sequences and filter chimeras
   
    time ${db}/win/usearch -unoise3 temp/uniques.fa \
      -zotus temp/zotus.fa
      
    #修改序列名：Zotu为改为ASV方便识别
    sed 's/Zotu/ASV_/g' temp/zotus.fa > temp/otus.fa
    head -n 2 temp/otus.fa


### 4.3 基于参考去嵌合 Reference-based chimera detect


    mkdir -p result/raw

    # vsearch+rdp去嵌合(快但容易假阴性)，或
    #silva去嵌合(silva_16s_v123.fa)，推荐(慢，耗时15m ~ 3h，但更好)
    time ${db}/win/vsearch --uchime_ref temp/otus.fa \
      -db ${db}/usearch/silva_16s_v123.fa \
      --nonchimeras result/raw/otus.fa
    # RDP: 51s, 250 (8.6%) chimeras; SILVA：10m, 255 (8.7%) chimeras
    # Win vsearch结果添加了windows换行符^M需删除，mac不要执行此命令
    sed -i 's/\r//g' result/raw/otus.fa

 


## 5. 特征表和筛选 Feature table

   

### 5.1 生成特征表 Creat Feature table

    #  vsearch生成特征表
    time ${db}/win/vsearch --usearch_global temp/filtered.fa --db result/raw/otus.fa \
    	--otutabout result/raw/otutab.txt --id 0.97 --threads 8
    	

    # windows用户删除换行符^M
    sed -i 's/\r//' result/raw/otutab.txt
    head -n3 result/raw/otutab.txt |cat -A


### 5.2 物种注释-去除质体和非细菌/古菌并统计比例 Remove plastid and non-Bacteria

 
    # SILVA数据库(silva_16s_v123.fa)更好注释真核、

    time ${db}/win/vsearch --sintax result/raw/otus.fa --db ${db}/usearch/silva_16s_v123.fa \
      --tabbedout result/raw/otus.sintax --sintax_cutoff 0.8

    # 原始特征表行数
    wc -l result/raw/otutab.txt
    # #R脚本选择细菌古菌(真核)、去除叶绿体、线粒体并统计比例；输出筛选并排序的OTU表
    # #输入为OTU表result/raw/otutab.txt和物种注释result/raw/otus.sintax
    # #输出筛选并排序的特征表result/otutab.txt和
    # #统计污染比例文件result/raw/otutab_nonBac.txt和过滤细节otus.sintax.discard
    # #真菌ITS数据，请改用otutab_filter_nonFungi.R脚本，只筛选真菌
    # #将来更新为按taxonomy自由过滤的参数，适合细菌、真菌
    Rscript ${db}/script/otutab_filter_nonBac.R -h
    Rscript ${db}/script/otutab_filter_nonBac.R \
      --input result/raw/otutab.txt \
      --taxonomy result/raw/otus.sintax \
      --output result/otutab.txt\
      --stat result/raw/otutab_nonFungi.stat \
      --discard result/raw/otus.sintax.discard
    # # 筛选后特征表行数
    wc -l result/otutab.txt
    #
    #过滤特征表对应序列
    cut -f 1 result/otutab.txt | tail -n+2 > result/otutab.id
    ${db}/win/usearch -fastx_getseqs result/raw/otus.fa \
        -labels result/otutab.id -fastaout result/otus.fa
    #过滤特征表对应序列注释
    awk 'NR==FNR{a[$1]=$0}NR>FNR{print a[$1]}'\
        result/raw/otus.sintax result/otutab.id \
        > result/otus.sintax
    #补齐末尾列
    sed -i 's/\t$/\td:Unassigned/' result/otus.sintax
    head -n2 result/otus.sintax

 

### 5.3 等量抽样标准化 normlize by subsample

    
    mkdir -p result/alpha
    Rscript ${db}/script/otutab_rare.R --input result/otutab.txt \
      --depth 32000 --seed 1 \
      --normalize result/otutab_rare.txt \
      --output result/alpha/vegan.txt
    ${db}/win/usearch -otutab_stats result/otutab_rare.txt \
      -output result/otutab_rare.stat
    cat result/otutab_rare.stat


## 6. Alpha多样性 Alpha diversity

### 6.1. 计算多样性指数 Calculate alpha diversity index
  
    ${db}/win/usearch -alpha_div result/otutab.txt \
      -output result/alpha/alpha.txt

### 6.2. 计算稀释过程的丰富度变化 Rarefaction
   
    time ${db}/win/usearch -alpha_div_rare result/otutab.txt \
      -output result/alpha/alpha_rare.txt -method without_replacement

### 6.3. 筛选各组高丰度菌用于比较

    #计算各特征的均值，有组再求分组均值，需根据实验设计metadata.txt修改组列名
    #输入文件为feautre表result/otutab.txt，实验设计metadata.txt
    #输出为特征表按组的均值-一个实验可能有多种分组方式
    Rscript ${db}/script/otu_mean.R --input result/otutab.txt \
      --design result/metadata.tsv \
      --group Group --thre 0 \
      --output result/otutab_mean.txt
    head -n3 result/otutab_mean.txt

    #如以平均丰度频率高于千分之一(0.1%)为筛选标准，得到每个组的OTU组合
    awk 'BEGIN{OFS=FS="\t"}{if(FNR==1) {for(i=2;i<=NF;i++) a[i]=$i;} \
        else {for(i=2;i<=NF;i++) if($i>0.1) print $1, a[i];}}' \
        result/otutab_mean.txt > result/alpha/otu_group_exist.txt
    head result/alpha/otu_group_exist.txt
    # 结果可以直接在http://www.ehbio.com/ImageGP绘制Venn、upSetView和Sanky


## 7. Beta多样性 Beta diversity

    #结果有多个文件，需要目录
    mkdir -p result/beta/
    #基于OTU构建进化树 Make OTU tree
    time ${db}/win/usearch -cluster_agg result/otus.fa -treeout result/otus.tree
    #生成5种距离矩阵：bray_curtis, euclidean, jaccard, manhatten, unifrac
    time ${db}/win/usearch -beta_div result/otutab_rare.txt -tree result/otus.tree \
      -filename_prefix result/beta/ # 1s


## 8. 物种注释结果分类汇总 Taxonomy summary

    #OTU对应物种注释2列格式：去除sintax中置信值，只保留物种注释，替换:为_，删除引号
    cut -f 1,4 result/otus.sintax \
      |sed 's/\td/\tk/;s/:/__/g;s/,/;/g;s/"//g;s/\/Chloroplast//' \
      > result/taxonomy2.txt
    head -n3 result/taxonomy2.txt

    #OTU对应物种8列格式：注意注释是非整齐
    #生成物种表格OTU/ASV中空白补齐为Unassigned
    awk 'BEGIN{OFS=FS="\t"}{delete a; a["k"]="Unassigned";a["p"]="Unassigned";a["c"]="Unassigned";a["o"]="Unassigned";a["f"]="Unassigned";a["g"]="Unassigned";a["s"]="Unassigned";\
      split($2,x,";");for(i in x){split(x[i],b,"__");a[b[1]]=b[2];} \
      print $1,a["k"],a["p"],a["c"],a["o"],a["f"],a["g"],a["s"];}' \
      result/taxonomy2.txt > temp/otus.tax
    sed 's/;/\t/g;s/.__//g;' temp/otus.tax|cut -f 1-8 | \
      sed '1 s/^/OTUID\tKingdom\tPhylum\tClass\tOrder\tFamily\tGenus\tSpecies\n/' \
      > result/taxonomy.txt
    head -n3 result/taxonomy.txt

    #统计门纲目科属，使用 rank参数 p c o f g,s，为phylum, class, order, family, genus,species缩写
    mkdir -p result/tax
    for i in p c o f g s;do
      ${db}/win/usearch -sintax_summary result/otus.sintax \
      -otutabin result/otutab_rare.txt -rank ${i} \
      -output result/tax/sum_${i}.txt
    done
    sed -i 's/(//g;s/)//g;s/\"//g;s/\#//g;s/\/Chloroplast//g' result/tax/sum_*.txt
    # 列出所有文件
    ls -sh result/tax/sum_*.txt
    head -n3 result/tax/sum_g.txt
