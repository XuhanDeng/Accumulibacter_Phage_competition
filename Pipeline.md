# Final sbr phage protoco\_remove unnecessary

# Set working dir 

Working dir containning all processed file

```Python
workdir=/data/dxh/new_sbr_phage
```

# Identify phage

## Genomad

```Python
conda activate genomad
cd $workdir
nohup bash -c ' 
conda activate genomad
mkdir 1_genomad
for file in 0_assemly_contig/*; 
do base_name=$(basename "$file" _scaffolds_reformatted_3000.fasta)
echo $base_name
echo $file
genomad end-to-end --cleanup -t 32 $file 1_genomad/$base_name /data/database/genomad/genomad_db
done'> logfile/1_genomad.txt 2>&1&
```

### Extract genomad result

```Bash
mkdir 2_genomad_result
mkdir -p 2_genomad_result/fasta 2_genomad_result/csv 2_genomad_result/faa 2_genomad_result/gene
for file in 1_genomad/*
do bsnm=$(basename $file)
echo $file
 cp $file/*_summary/*virus.fna 2_genomad_result/fasta
 cp $file/*_summary/*_virus_genes.tsv 2_genomad_result/gene
 cp $file/*_summary/*_virus_proteins.faa 2_genomad_result/faa
 cp $file/*_summary/*_virus_summary.tsv 2_genomad_result/csv
 done
```

### Rename contig

```Bash

conda activate seqkit
for file in 12_new_drep_process/1_drepbin99/*; 
do 
bsnm=$(basename $file .fasta)
cat ${file}|seqkit replace -p .+ -r "${bsnm}_{nr}" --nr-width 10 -o 12_new_drep_process/2_renamed_derepbin99/${bsnm}.fasta
done
```

## checkV

```Bash
#!/bin/bash
conda activate checkv
mkdir 3_checkV
for file in 2_genomad_result/fasta/*
do
bsnm=$(basename $file _scaffolds_reformatted_3000_virus.fna)
checkv end_to_end $file 3_checkV/$bsnm -d /data/yyh/DNA/app/checkv-db/checkv-db-v1.5/ -t 32
done
conda deactivate
```

#### Move checkv Result

```Bash
mkdir -p 3_checkV/checkv_merge
for file in 3_checkV/NTU*;
do
bsnm=$(basename $file)
cp 3_checkV/$bsnm/quality_summary.tsv 3_checkV/checkv_merge/${bsnm}_checkv.tsv
done

```

## CRISPROne

Target: to remove the viral genome containing spacer to avoid false positive result 

```Bash
conda activate crisprone

rm -r 4_CRISPRidentify_virus
mkdir -p 4_CRISPRidentify_virus

for file in 2_genomad_result/fasta/*;
do
bsnm=$(basename $file _scaffolds_reformatted_3000_virus.fna)
mkdir -p 4_CRISPRidentify_virus/$bsnm
pwd
python /data/software/CRISPRone-main/script-crisprone-local.py 4_CRISPRidentify_virus/$bsnm $bsnm $file 
done
conda deactivate
```

Copy result file in each sample to a dir

```Bash
for file in 4_CRISPRidentify_virus/NTU*;
do
bsnm=$(basename $file) 
cp 4_CRISPRidentify_virus/$bsnm/$bsnm/spacer/all-spacer.fa 4_CRISPRidentify_virus/spacer_allfile/${bsnm}.fasta
done
```

Seqkit extract infomation

```Bash
conda activate seqkit 
mkdir 4_CRISPRidentify_virus/seqkit_process
for file in 4_CRISPRidentify_virus/spacer_allfile/*.fasta
do
bsnm=$(basename $file)
seqkit fx2tab -j 30 -l  -n -i -H file > 4_CRISPRidentify_virus/seqkit_process/$bsnm.txt
done
```

## Remove viralcontig

Remove viral contig according python and viral contig 

```Python
import os
import pandas as pd


base_name = [os.path.basename(file).replace(".fasta.txt","") for file in os.listdir("4_CRISPRidentify_virus/seqkit_process")]

crisprone_input = [os.path.join("4_CRISPRidentify_virus/seqkit_process" , file + ".fasta.txt") for file in base_name]
checkv_input = [os.path.join("3_checkV/checkv_merge" , file + "_checkv.tsv") for file in base_name]

#process crispr one result, remove viral contig contain spacers, return a table
def crispr_one(*crisprone_path*):
    temp_cripsr = pd.read_csv(*crisprone_path*,sep="\t")
    temp_cripsr["Contig"] = temp_cripsr["#id"].apply(lambda *x*: "_".join(x.split("_")[0:2]))
    crispr_remove_list = temp_cripsr.drop_duplicates(subset="Contig",keep="first")[["Contig"]]
    crispr_remove_list["soruce"] = 1
    return crispr_remove_list



def checkv(*checkv_path*):
    temp_checkv = pd.read_csv(*checkv_path*,sep="\t")
    #remove: no viral genes and over 1 host gene
    condition_1 = (temp_checkv["viral_genes"]==0) & (temp_checkv["host_genes"]>1)
    #remove contig length over 50000 but not contain any viral gennes
    condition_2 = (temp_checkv["contig_length"]>50000) & (temp_checkv["viral_genes"]==0)
    #remove viral gene over 3 times host gene in contig
    condition_3 = temp_checkv["viral_genes"] < 3 * temp_checkv["host_genes"]
    #remove provirus contig
    condition_4 =  temp_checkv["contig_id"].str.contains("provirus")
    condition_total = ~ (condition_1 | condition_2 | condition_3| condition_4)
    return temp_checkv[condition_total]


for i in range(len(base_name)):
    removed_crisprone=crispr_one(crisprone_input[i])
    removed_checkv=checkv(checkv_input[i])
    removed_crisprone_list = removed_crisprone["Contig"].to_list()
    checkv_remove_crispr = removed_checkv[~removed_checkv["contig_id"].isin(removed_crisprone_list)]
    checkv_remove_crispr.to_csv(os.path.join("5_filtered_virus/checkvfile",base_name[i]+"checkv_filter.csv"),index=False)
    checkv_remove_crispr["contig_id"].to_csv(os.path.join("5_filtered_virus/list",base_name[i]+"filterlist.txt"),index=False,header=None)
```

Process

```Python
mkdir -p 5_filtered_virus/list 5_filtered_virus/checkvfile
conda activate base 
python python_script/viral_contig_filter.py
```

Seqkit extract sequence

```Bash
mkdir -p 5_filtered_virus/seqkit_filter
for file in 3_checkV/NTU*;
do
bsnm=$(basename $file)
seqkit grep -f 5_filtered_virus/list/${bsnm}filterlist.txt 2_genomad_result/fasta/${bsnm}_scaffolds_reformatted_3000_virus.fna >5_filtered_virus/seqkit_filter/$bsnm.fasta
done
```

Calculate the viral contig number before and after filter

```Bash
mkdir statistic
for file in 3_checkV/NTU*;
do
bsnm=$(basename $file)
seqkit stat 2_genomad_result/fasta/${bsnm}_scaffolds_reformatted_3000_virus.fna >> statistic/vircotignumber_before_after.txt
seqkit stat 5_filtered_virus/seqkit_filter/$bsnm.fasta >> statistic/vircotignumber_before_after.txt
done
```

## Viral contig cluster

Merge all fasta file 

```Bash
mkdir 6_viralcontig_cluster
cat 5_filtered_virus/seqkit_filter/* > 6_viralcontig_cluster/all_filtered_vircontig_merge.fasta
```

```Bash
cd 6_viralcontig_cluster
conda activate stampede-clustergenomes
Cluster_genomes.pl -f all_filtered_vircontig_merge.fasta -c 85 -i 95
cd ..

```

Acquire table 

```Bash
conda activate seqkit 
seqkit fx2tab -n 6_viralcontig_cluster/all_filtered_vircontig_merge_95-85.fna >6_viralcontig_cluster/viral_cluster_95-85_name.txt
```

### Annotation

```Bash
cp  -r /data/software/PhaGCN_newICTV-main /data/dxh/new_sbr_phage/8_phaGCN
cp -r 6_viralcontig_cluster/all_filtered_vircontig_merge_95-85.fna 8_phaGCN/PhaGCN_newICTV-main/
cd 8_phaGCN/PhaGCN_newICTV-main/
python /data/software/PhaGCN_newICTV-main/run_Speed_up.py --contigs all_filtered_vircontig_merge_95-85.fna --len 3000 --thread 60
```

# Metagenomic analysis

## binning\-metabat2

### metabat2\-preparation

```Bash
#!/bin/bash
conda activate bowtie2
bowtie2-build --threads 64 final.contigs.fa NTU35
conda deactivate
conda activate bowtie2
bowtie2 --local  -t -p 64 -x 30_co-assembly/1_bowtie_builds/NTU35 -1 ${location}/2_quality_control/*.R1.fastq.gz -2 ${location}/2_quality_control/*.R2.fastq.gz -S 30_co-assembly/2_sam/${location}.sam
conda deactivate

conda activate samtools
samtools view -@ 64 -hbS -f 2 30_co-assembly/2_sam/${location}.sam | samtools sort -@ 64 -o 30_co-assembly/3_bam_f2.sorted/${location}.f2.sorted.bam -
    samtools index -@ 16 30_co-assembly/3_bam_f2.sorted/${location}.f2.sorted.bam

cd work_dir/new/30_co-assembly/3_bam_f2.sorted
conda activate metabat2
    jgi_summarize_bam_contig_depths --outputDepth ../4_depthfile/NTU35merge_depth.txt G4SPAdes.f2.sorted.bam G12SPAdes.f2.sorted.bam G20SPAdes.f2.sorted.bam  RS40208SPAdes.f2.sorted.bam RS41505SPAdes.f2.sorted.bam RS42308SPAdes.f2.sorted.bam
cd work_dir/new/30_co-assembly
time metabat2 -m 1500 -t 24 -i 1_megahit/NTU35/final.contigs.fa -a 4_depthfile/NTU35merge_depth.txt -o 5_metabat2/NTU35bin/NTU35 -v
```

### metabat2 mean program

```Bash
#!/bin/bash
time metabat2 -m 1500 -t 24 -i contigs.fa -a 2_bowtie2_result/4_depthfile/RSmerge_depth.txt -o 2_bowtie2_result/5_metabat2/co-RSbins -v
```

## checkM2

### checkm2 mean progrom

```Bash
#!/bin/bash
source conda/pwd/bin/activate
conda activate checkm2
cd work_dir/new/23_drep
for file in 1_allbins/*;
do
    name=$(basename $file .FASTA_SET)
    mkdir -p 2_checkm2/${name}
    time checkm2 predict --threads 40 -x .fasta --force --input ${file} --output-directory 2_checkm2/${name}
done
conda deactivate
```

### Extract high quality genome from database \-R script（completeness \&gt;90 ,contaminatin \&lt; 5）

```R
library(data.table)
library(fs)
setwd("/share/home/qiugl/work_dir/new/23_drep")
contents <- list.files("./1_allbins")
if(!dir.exists("./4_HQbins")){dir.create("./4_HQbins")}

for(binsall in contents){
  #create a directory to story high quality bin
  file <-  sub("\\..*", "", binsall)
  dir <- file.path( "4_HQbins",file)
  if(!dir.exists(dir)){dir.create(dir)}
  #read checkm table to R
  tmp_checkm <- fread(paste0("2_checkm2","/",file,"/quality_report.tsv"))
  setnames(tmp_checkm,old = "Name", new = "Bin_name")
  #remove conpleteness <90 and containmination over 5
  tmp_checkm[,Completeness:=as.numeric(Completeness)]
  tmp_checkm[,Contamination:=as.numeric(Contamination)]
  # merge_table$Completeness <- as.numeric(merge_table$Completeness)
  # merge_table$Contamination <- as.numeric(merge_table$Contamination)
  filter_table<-tmp_checkm[Completeness>90 & Contamination<5]
  filter_table[,file_name:=paste("bin",tstrsplit(Bin_name,".",fixed=TRUE)[[2]],"fasta",sep = ".")]
  #extract file in column "file_name"
  file_need_extracted <- filter_table$file_name
  for (cpfile in file_need_extracted){
    source_path <- file.path(paste0("./1_allbins/",binsall),cpfile)
    target_path <- file.path(dir,cpfile)
    if (file.exists(source_path)){
      file.copy(source_path,target_path,overwrite = T)
    }else{
      print(paste0("file not found:", source_path))
    }
  }
}
```

### Rename each filtered bin\-bash

```Bash
#!/bin/bash
cd work_dir/new/23_drep/4_HQbins
for file in *; do cd ${file}; for bin in *; do mv ${bin} ${file}_${bin}; done; cd ..; done
cd work_dir/new/23_drep
mkdir 5_drep_input
for file in 4_HQbins/*; do cp $file/* 5_drep_input/ ; done
```

## Drep\-bash

```Bash
#!/bin/bash
pwd
cd
source conda/pwd/bin/activate
cd work_dir/new/23_drep
mkdir 6_drep_output
conda activate drep
dRep dereplicate 6_drep_output -g 5_drep_input/*.fasta --ignoreGenomeQuality -pa 0.99  -sa 0.99 -p 64
conda deactivate
```

### Change each drep bin name and combine all bins in one sample together

```Bash
#!/bin/bash
cp -r 6_drep_99_output/dereplicated_genomes 8_dereplicated_bins_rename
conda activate seqkit
for file in *; do name=$(basename $file .fasta); cat ${file}|seqkit replace -p .+ -r "${name}_{nr}" --nr-width 10 -o ./rename/${file}; done
```

## Taxonomy classification

```Bash
#!/bin/bash
conda activate gtdbtk
    mkdir -p 7_gtdbtk_99
    gtdbtk classify_wf --genome_dir 6_drep_99_output/dereplicated_genomes --out_dir 7_gtdbtk_99 --skip_ani_screen --extension fasta --cpus 64
conda deactivate
```

## Calculate the relative abundance and depth of coverage \(mean\) for each bin in each sequencing sample

### coverM alignment

```Bash
#!/bin/bash
source conda/pwd/bin/activate
cd work_dir/new
conda activate coverm
for location in G*des;
do
rm -r 23_drep/10_coverm/${location}
mkdir -p 23_drep/10_coverm/${location}
coverm genome -1 ${location}/2_quality_control/*.R1.fastq.gz -2 ${location}/2_quality_control/*.R2.fastq.gz --genome-fasta-directory 23_drep/8_dereplicated_bins_rename/rename/ -o 23_drep/10_coverm/${location}/${location}_rel_abundance.tsv --bam-file-cache-directory 23_drep/10_coverm/${location} -t 48 -x fasta
echo ${location}
done
conda deactivate
```

Merge

```Bash
#!/bin/bash
for file in *des; do cp $file/*.tsv allTSV_result; done
```



## Viral and bin abundance calculation

Prepare file to new dir

```Bash
mkdir -p 13_bowtie_viral_and_drepbin/0_ref/viral_contig 13_bowtie_viral_and_drepbin/0_ref/bins 

cp 12_new_drep_process/2_renamed_derepbin99/* 13_bowtie_viral_and_drepbin/0_ref/bins
cp /6_viralcontig_cluster/all_filtered_vircontig_merge_95-85.fna 13_bowtie_viral_and_drepbin/0_ref/viral_contig/


conda activate seqkit 
mkdir -p 13_bowtie_viral_and_drepbin/0_ref/vircontig_split
cp 13_bowtie_viral_and_drepbin/0_ref/viral_contig/all_filtered_vircontig_merge_95-85.fna 13_bowtie_viral_and_drepbin/0_ref/vircontig_split
seqkit split -s 1 13_bowtie_viral_and_drepbin/0_ref/vircontig_split/all_filtered_vircontig_merge_95-85.fna

for file in 13_bowtie_viral_and_drepbin/0_ref/vircontig_split/all_filtered_vircontig_merge_95-85.fna.split/*
do
name=$(seqkit seq -n $file) 
mv $file 13_bowtie_viral_and_drepbin/0_ref/vircontig_split/all_filtered_vircontig_merge_95-85.fna.split/"${name}".fasta
done
```

Merge bin and vircontig

```Bash
mkdir -p 13_bowtie_viral_and_drepbin/1_merge_vir_bin
cat 13_bowtie_viral_and_drepbin/0_ref/bins/* > 13_bowtie_viral_and_drepbin/1_merge_vir_bin/merged_viral_bins.fasta
cat 13_bowtie_viral_and_drepbin/0_ref/viral_contig/all_filtered_vircontig_merge_95-85.fna >> 13_bowtie_viral_and_drepbin/1_merge_vir_bin/merged_viral_bins.fasta
```

Length info 

```Bash
seqkit fx2tab -j 30 -l -n -i -H 13_bowtie_viral_and_drepbin/1_merge_vir_bin/merged_viral_bins.fasta >  13_bowtie_viral_and_drepbin/1_merge_vir_bin/length_info.txt
```

### bowtie2 index produce 

```Bash
conda activate bowtie2
mkdir -p 13_bowtie_viral_and_drepbin/2_bowtie2_build
bowtie2-build --threads 16 13_bowtie_viral_and_drepbin/1_merge_vir_bin/merged_viral_bins.fasta 13_bowtie_viral_and_drepbin/2_bowtie2_build/vircontig_bins
```

### bowtie2 alignment

```Bash
mkdir -p 13_bowtie_viral_and_drepbin/3_bowtie2_alignment_sam
mkdir -p 13_bowtie_viral_and_drepbin/4_samtool_bam

nohup bash -c '
conda init
for file in 10_qualitycontrol_read/*.R1.fastq.gz;
do
bsnm=$(basename $file .R1.fastq.gz)
echo $bsnm

conda activate bowtie2
bowtie2 --sensitive-local -t -p 24 -x 13_bowtie_viral_and_drepbin/2_bowtie2_build/vircontig_bins -1 10_qualitycontrol_read/${bsnm}.R1.fastq.gz -2 10_qualitycontrol_read/${bsnm}.R2.fastq.gz -S 13_bowtie_viral_and_drepbin/3_bowtie2_alignment_sam/${bsnm}.sam 

conda activate samtools
samtools view -@ 16 -hbS -f 2 13_bowtie_viral_and_drepbin/3_bowtie2_alignment_sam/${bsnm}.sam | samtools sort -@ 16 -o 13_bowtie_viral_and_drepbin/4_samtool_bam/${bsnm}.f2.sorted.bam -
samtools index -@ 16 13_bowtie_viral_and_drepbin/4_sorted_bam/${bsnm}.f2.sorted.bam
done'>> logfile/bowtie_samtool.txt 2>&1&


```

### CoverM mapped to genome and viral contig and calculate TPM

```Bash
mkdir -p 13_bowtie_viral_and_drepbin/5_TPM_genome
mkdir -p 13_bowtie_viral_and_drepbin/6_TPM_vircontig

conda activate coverm

for file in 1_genomad/*
do
bsnm=$(basename $file)
echo $bsnm

coverm genome --genome-fasta-directory 13_bowtie_viral_and_drepbin/0_ref/bins --genome-fasta-extension fasta -m tpm --bam-files 13_bowtie_viral_and_drepbin/4_samtool_bam/"$bsnm".f2.sorted.bam --min-**read**-percent-identity 95 --min-**read**-aligned-percent 90 --output-file 13_bowtie_viral_and_drepbin/5_TPM_genome/"$bsnm"_genome_TPM.tsv --contig-end-exclusion 0 --no-zeros -t 32

coverm genome --genome-fasta-directory 13_bowtie_viral_and_drepbin/0_ref/vircontig_split/all_filtered_vircontig_merge_95-85.fna.split --genome-fasta-extension fasta -m tpm --bam-files 13_bowtie_viral_and_drepbin/4_samtool_bam/"$bsnm".f2.sorted.bam --min-**read**-percent-identity 95 --min-**read**-aligned-percent 90 --output-file 13_bowtie_viral_and_drepbin/6_TPM_vircontig/"$bsnm"_vircontig_TPM.tsv --contig-end-exclusion 0 --no-zeros -t 32

done
```

### CoverM mapped to genome and viral contig and calculate coverage

```Bash
mkdir -p 13_bowtie_viral_and_drepbin/7_coverage_genome
mkdir -p 13_bowtie_viral_and_drepbin/8_coverage_vircontig

conda activate coverm

for file in 1_genomad/*
do
bsnm=$(basename $file)
echo $bsnm

coverm genome --genome-fasta-directory 13_bowtie_viral_and_drepbin/0_ref/bins --genome-fasta-extension fasta -m mean --bam-files 13_bowtie_viral_and_drepbin/4_samtool_bam/"$bsnm".f2.sorted.bam --min-**read**-percent-identity 95 --min-**read**-aligned-percent 90 --output-file 13_bowtie_viral_and_drepbin/7_coverage_genome/"$bsnm"_genome_coverage.tsv --contig-end-exclusion 0 --no-zeros -t 32

coverm genome --genome-fasta-directory 13_bowtie_viral_and_drepbin/0_ref/vircontig_split/all_filtered_vircontig_merge_95-85.fna.split --genome-fasta-extension fasta -m mean --bam-files 13_bowtie_viral_and_drepbin/4_samtool_bam/"$bsnm".f2.sorted.bam --min-**read**-percent-identity 95 --min-**read**-aligned-percent 90 --output-file 13_bowtie_viral_and_drepbin/8_coverage_vircontig/"$bsnm"_vircontig_coverage.tsv --contig-end-exclusion 0 --no-zeros -t 32

done
```

### Python merge file

TPM

```Bash
conda activate base 
mkdir -p output_result/TPM_bin_abundance

python python_script/merge_abundance_checkm2_taxonomy.py -c 11_dreped_genome/11_checkm2_drep/quality_report.tsv -g 11_dreped_genome/7_gtdbtk_99/gtdbtk.bac120.summary.tsv -i 13_bowtie_viral_and_drepbin/5_TPM_genome -o output_result/TPM_bin_abundance
```

Coverage

```Bash
conda activate base 
mkdir -p output_result/Coverage_bin_abundance

python python_script/merge_abundance_checkm2_taxonomy.py -c 11_dreped_genome/11_checkm2_drep/quality_report.tsv -g 11_dreped_genome/7_gtdbtk_99/gtdbtk.bac120.summary.tsv -i 13_bowtie_viral_and_drepbin/7_coverage_genome -o output_result/Coverage_bin_abundance
```





## CoverM \- calculate viral abundance 

Coverage

```Bash
python python_script/viral_name_coverage.py -c 6_viralcontig_cluster/viral_cluster_95-85_name.txt -g 2_genomad_result/csv -t 13_bowtie_viral_and_drepbin/8_coverage_vircontig -o output_result/coverage_base_viral_abundance
```

TPM

```Bash
python python_script/viral_name_TPM.py -c 6_viralcontig_cluster/viral_cluster_95-85_name.txt -g 2_genomad_result/csv -t 13_bowtie_viral_and_drepbin/6_TPM_vircontig -o output_result/tpm_base_viral_abundance
```



# 

## Change each drep bin name and combine all bins in one sample together

```Bash
#!/bin/bash
cd 11_dreped_genome
mkdir -p 8_dereplicated_bins_rename/oringin_drep_bin
cp -r 6_drep_99_output/dereplicated_genomes 8_dereplicated_bins_rename/oringin_drep_bin

cd 8_dereplicated_bins_rename/oringin_drep_bin
conda activate seqkit
mkdir ../rename
for file in *; do name=$(basename $file .fasta); cat ${file}|seqkit replace -p .+ -r "${name}_{nr}" --nr-width 10 -o ../rename/${file}; done
cd ..
cat rename/* merged_all_drep_bin.fasta
cd ../..
```

### Blast comparison

```Bash
mkdir 7_remove_vir_by_bin/database
conda activate blast

makeblastdb -dbtype nucl -in 11_dreped_genome/8_dereplicated_bins_rename/merged_all_drep_bin.fasta -out 7_remove_vir_by_bin/database/mergebindb -title mergebindb -parse_seqids

blastn -db 7_remove_vir_by_bin/database/mergebindb -query 6_viralcontig_cluster/all_filtered_vircontig_merge_95-85.fna -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qcovs qcovhsp" -num_threads 64 -out 7_remove_vir_by_bin/virus_to_bin.txt
```



## Host prediction



### Based on IMGVR database

```Bash
mkdir -p 14_host_prediction/IMGVR
mkdir -p 14_host_prediction/vircontig_db
conda activate blast
makeblastdb -dbtype nucl -in 6_viralcontig_cluster/all_filtered_vircontig_merge_95-85.fna -out 14_host_prediction/vircontig_db/vircontig_db -title vircontig_db -parse_seqids  

blastn -db 14_host_prediction/vircontig_db/vircontig_db -task blastn-short -query db/IMG/imgvrdb.fasta -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qcovs qcovhsp" -num_threads 128 -max_target_seqs 100 -out 14_host_prediction/IMGVR/imgspacer_to_vircontig_result.txt

awk '{if(($5<=1)&&($3>=97)&&($14>=90)) {print $0}}' 14_host_prediction/IMGVR/imgspacer_to_vircontig_result.txt > 14_host_prediction/IMGVR/90_1_97filtered_imgspacer_to_vircontig_result.txt
```



### Extract spacers from high quality bins 

```Bash
#!/bin/bash
pwd
cd
source conda/pwd/bin/activate
cd work_dir/new/23_drep
rm -r 13_crisprone_drep_non_redundant
mkdir -p 13_crisprone_drep_non_redundant/rename

conda activate seqkit
for binname in 11_dreped_genome/6_drep_99_output/dereplicated_genomes/*;
        do
        name=$(basename $binname .fasta)
        cat ${binname}|seqkit replace -p .+ -r "${name}_{nr}" --nr-width 10 -o 11_dreped_genome/13_crisprone_drep_non_redundant/rename/renamed_${name}.fasta
done
cat 11_dreped_genome/13_crisprone_drep_non_redundant/rename/*.fasta > 11_dreped_genome/13_crisprone_drep_non_redundant/non_redundant_bin_merge.fasta
pwd
conda activate crisprone
python  ../../../software/crisprone/CRISPRone/crisprone-local_test.py 11_dreped_genome/13_crisprone_drep_non_redundant CRISPRidentify_bin 11_dreped_genome/13_crisprone_drep_non_redundant/non_redundant_bin_merge.fasta

conda deactivate
```

```Bash
cp 
```



#### Blast bins spacers to viral contig

```Bash
mkdir 14_host_prediction/bins_spacers

conda activate blast

blastn -db 14_host_prediction/vircontig_db/vircontig_db -task blastn-short -query 11_dreped_genome/13_crisprone_drep_non_redundant/CRISPRidentify_bin/spacer/all-spacer.fa -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qcovs qcovhsp" -num_threads 128 -max_target_seqs 100 -out 14_host_prediction/bins_spacers/bins_spacer_to_vircontig_result.txt

awk '{if(($5<=1)&&($3>=97)&&($14>=90)) {print $0}}' 14_host_prediction/bins_spacers/bins_spacer_to_vircontig_result.txt > 14_host_prediction/bins_spacers/90_1_97filtered_binsspacer_to_vircontig_result.txt
```

Host prediction \(binspacer to host bacteria\)

bin\_abundance\_viral\_abundance\(TPM\)

```Bash
mkdir -p output_result/vir_host_binabundan_virabundan
python python_script/host_prediction.py -s 14_host_prediction/bins_spacers/90_1_97filtered_binsspacer_to_vircontig_result.txt -b output_result/TPM_bin_abundance/tax_checkm_abundance.csv -a output_result/tpm_base_viral_abundance/vOTU_tax_TPM.csv -o output_result/vir_host_binabundan_virabundan/tpm -r ref/crispr_spacers_filtered_clustered.tsv -s2 14_host_prediction/IMGVR/90_1_97filtered_imgspacer_to_vircontig_result.txt
```

bin\_abundance\_viral\_abundance\(coverage\)

```Bash
mkdir -p output_result/vir_host_binabundan_virabundan/coverage
python python_script/host_prediction.py -s 14_host_prediction/bins_spacers/90_1_97filtered_binsspacer_to_vircontig_result.txt -b output_result/Coverage_bin_abundance/tax_checkm_abundance.csv -a output_result/coverage_base_viral_abundance/vOTU_tax_coverage_by_coverage.csv -o output_result/vir_host_binabundan_virabundan/coverage -r ref/crispr_spacers_filtered_clustered.tsv -s2 14_host_prediction/IMGVR/90_1_97filtered_imgspacer_to_vircontig_result.txt
```

## Vircintig function prediction

### AMG gene prediction \-DRAM

```Bash

conda activate dram
nohup bash -c 'conda activate dram; DRAM.py annotate -i 6_viralcontig_cluster/all_filtered_vircontig_merge_95-85.fna -o 16_dramv_merge --threads 50 '> logfile/dram_merge.log 2>&1 &


13_bowtie_viral_and_drepbin/0_ref/vircontig_split/all_filtered_vircontig_merge_95-85.fna.split
```



Phylogenetic tree

```Bash
mkdir 17_tree
cd 17_tree/upload_renameacc
ls *.fna > acc_fasta_list.txt
conda activate gtotree
GToTree -f acc_fasta_list.txt -j 60 -o Accumulibacter -H Bacteria
```

```Bash
mkdir 17_tree
cd 17_tree/upload_contrn+cope
ls *.fna > com_fasta_list.txt
conda activate gtotree
GToTree -f com_fasta_list.txt -j 60 -o Com+conten -H Bacteria
```

16s tree

```Bash
conda activate iqtree
mafft --auto merge_16s_copy.fasta>mafft.fasta
time iqtree -s mafft.fasta  -m GTR+I+G -B 1000 -T 16
```

# Figure

## pcoa\+procrustes

```R
setwd("/Users/dengxuhan/Desktop/new_sbr_phage/figure_print/3.4pcoa_alpha/procustes")
library(vegan)
##读取 OTU 丰度表，排序
otu_bac <- read.delim("votu_abundance_on_viral.csv", row.names = 1, sep = ',', stringsAsFactors = FALSE, check.names = FALSE)
otu_vir <- read.delim("votu_abundance_on_bacteria.csv", row.names = 1, sep = ',', stringsAsFactors = FALSE, check.names = FALSE)

otu_bac <- data.frame(t(otu_bac))
otu_bac[is.na(otu_bac)]<- 0
otu_vir <- data.frame(t(otu_vir))
otu_vir[is.na(otu_vir)]<- 0

#根据物种组成计算样方距离，如 Bray-curtis 距离，详情 ?vegdist
bray_dis_bac <- vegdist(otu_bac, method = 'bray')        #结果以 dist 数据类型存储
bray_dis_vir <- vegdist(otu_vir, method = 'bray')        #结果以 dist 数据类型存储
#PCoA 排序，详情 ?cmdscale
pcoa_bac <- cmdscale(bray_dis_bac, k = (nrow(otu_bac) - 1), eig = TRUE)
pcoa_vir <- cmdscale(bray_dis_vir, k = (nrow(otu_vir) - 1), eig = TRUE)
##查看结果
#各 PCoA 轴的特征值
pcoa_eig_bac <- pcoa_bac$eig
pcoa_eig_vir <- pcoa_vir$eig
#先评估下负特征值（末尾几个轴）
barplot(pcoa_eig_bac)
barplot(pcoa_eig_vir)
#各 PCoA 轴的解释量
pcoa_exp_bac <- pcoa_bac$eig/sum(pcoa_bac$eig)
pcoa_exp_vir <- pcoa_vir$eig/sum(pcoa_vir$eig)
#样方排序坐标
site_bac <- pcoa_bac$point
site_vir <- pcoa_vir$point

##ordiplot() 作图，可视化调整
#断棍模型认为前 4 轴特征值具有代表性，这里就展示前 4 轴
#前 4 轴解释量
pcoa1_bac <- paste('PCoA axis1 :', round(100*pcoa_exp_bac[1], 2), '%')
pcoa2_bac <- paste('PCoA axis2 :', round(100*pcoa_exp_bac[2], 2), '%')

pcoa1_vir <- paste('PCoA axis1 :', round(100*pcoa_exp_vir[1], 2), '%')
pcoa2_vir <- paste('PCoA axis2 :', round(100*pcoa_exp_vir[2], 2), '%')

#所有物种太多了，挑主要的展示，如 top10 丰度物种
#计算 top10 丰度物种
#abundance <- apply(otu, 2, sum)
#abundance_top10 <- names(abundance[order(abundance, decreasing = TRUE)][1:20])

#作图，前 4 轴两两组合展示下
#par(mfrow = c(2, 2))

#ordiplot(site[ ,1:2], type = 'none', main = 'PCoA仅样方', xlab = pcoa1, ylab = pcoa2)
#points(site[ ,1:2], pch = 19, col = c(rep('red', 12), rep('orange', 12), rep('green3', 12)), cex = 1)
#text(site[ ,1:2], rownames(site), cex = 0.7)

#ordiplot(site[ ,c(3,4)], type = 'none', main = 'PCoA仅样方', xlab = pcoa3, ylab = pcoa4)
#points(site[ ,c(3,4)], pch = 19, col = c(rep('red', 12), rep('orange', 12), rep('green3', 12)), cex = 1)
#text(site[ ,c(3,4)], rownames(site), cex = 0.7)

#ordiplot(site[ ,1:2], type = 'none', main = 'PCoA（带top10丰度物种投影）', xlab = pcoa1, ylab = pcoa2)
#points(site[ ,1:2], pch = 19, col = c(rep('red', 12), rep('orange', 12), rep('green3', 12)), cex = 1)
#text(site[ ,1:2], rownames(site), cex = 0.7)
#text(species[abundance_top10,1:2], abundance_top10, cex = 0.7, col = 'blue')

##ggplot2 作图，已知第3、4 轴无法区分样方差异，就只观测前 2 轴
#添加分组信息
site_bac <- data.frame(pcoa_bac$point)[1:2]
site_bac$name <- rownames(site_bac)
#site$group <- c(rep('G', 6), rep('RS', 6))
site_bac$group <- c("NTU-30_initial_period","NTU-30_initial_period","NTU-30_initial_period","NTU-30_later_period","NTU-30_later_period","NTU-30_later_period","NTU-35_initial_period","NTU-35_initial_period","NTU-35_initial_period","NTU-35_later_period","NTU-35_later_period","NTU-35_later_period")

site_vir <- data.frame(pcoa_vir$point)[1:2]
site_vir$name <- rownames(site_vir)
#site$group <- c(rep('G', 6), rep('RS', 6))
site_vir$group <- c("NTU-30_initial_period","NTU-30_initial_period","NTU-30_initial_period","NTU-30_later_period","NTU-30_later_period","NTU-30_later_period","NTU-35_initial_period","NTU-35_initial_period","NTU-35_initial_period","NTU-35_later_period","NTU-35_later_period","NTU-35_later_period")

#species_top10 <- data.frame(species[abundance_top10,1:2])
#species_top10$name <- rownames(species_top10)

#ggplot2 作图
library(ggplot2)
library(ggrepel)
p_bac <- ggplot(data = site_bac, aes(X1, X2)) +
  geom_point(aes(color = group),shape=16) +
  #stat_ellipse(aes(fill = group), geom = 'polygon', level = 0.95, alpha = 0.1, show.legend = FALSE) +        #添加置信椭圆，注意不是聚类
  scale_color_manual(values = c('red3', 'green3',"blue","cyan")) +
  #scale_fill_manual(values = c('red3', 'green3',"blue","cyan")) +
  theme(panel.grid.major = element_line(color = 'gray', linewidth = 0.2), panel.background = element_rect(color = 'black', fill = 'transparent'), 
        plot.title = element_text(hjust = 0.5),
        legend.background = element_rect(fill = "white", colour = "grey50", linewidth = 1
        )) +
  geom_vline(xintercept = 0, color = 'gray', linewidth = 0.5) +
  geom_hline(yintercept = 0, color = 'gray', linewidth = 0.5) +
  geom_text_repel(aes(label = name), color = 'blue', size = 3) +
  labs(  
    x = paste0("PCoA1 (",as.character(round(pcoa_bac$eig[1] / sum(pcoa_bac$eig) * 100,2)),"%)"),
    y = paste0("PCoA2 (",as.character(round(pcoa_bac$eig[2] / sum(pcoa_bac$eig) * 100,2)),"%)")
  ) 
p_bac

p_vir <- ggplot(data = site_vir, aes(X1, X2)) +
  geom_point(aes(color = group),shape=17) +
  #stat_ellipse(aes(fill = group), geom = 'polygon', level = 0.95, alpha = 0.1, show.legend = FALSE) +        #添加置信椭圆，注意不是聚类
  scale_color_manual(values = c('red3', 'green3',"blue","cyan")) +
  #scale_fill_manual(values = c('red3', 'green3',"blue","cyan")) +
  theme(panel.grid.major = element_line(color = 'gray', linewidth = 0.2), panel.background = element_rect(color = 'black', fill = 'transparent'), 
        plot.title = element_text(hjust = 0.5),
        legend.background = element_rect(fill = "white", colour = "grey50", linewidth = 1
        )) +
  geom_vline(xintercept = 0, color = 'gray', linewidth = 0.5) +
  geom_hline(yintercept = 0, color = 'gray', linewidth = 0.5) +
  geom_text_repel(aes(label = name), color = 'blue', size = 3) +
  labs(  
    x = paste0("PCoA1 (",as.character(round(pcoa_vir$eig[1] / sum(pcoa_vir$eig) * 100,2)),"%)"),
    y = paste0("PCoA2 (",as.character(round(pcoa_vir$eig[2] / sum(pcoa_vir$eig) * 100,2)),"%)")
  ) 
p_vir


  #theme(legend.position = "")

#  geom_text(data = species_top10, aes(label = name), color = 'blue', size = 3) +        #添 top10 丰度物种标签
# #  labs(x = pcoa1, y = pcoa2, title = 'PCoA（带top10丰度物种投影）') +
#   annotate('text', label = 'A', x = -0.25, y = 0.04, size = 5, colour = 'red3') +
#   annotate('text', label = 'B', x = -0.05, y = -0.15, size = 5, colour = 'orange3') +
#   annotate('text', label = 'C', x = 0.25, y = 0.17, size = 5, colour = 'green3')
# 
# 

#ggsave('pcoa.pdf', p, width = 5.5, height = 5.5)
#ggsave('pcoa.png', p, width = 5.5, height = 5.5)

#############################
pro_bac_vir <- procrustes(pcoa_bac,pcoa_vir,symmetric = TRUE)
protest(pcoa_bac,pcoa_vir)
#普氏分析绘图
library(ggplot2)
library(ggrepel)

#test
pcoa_bac_subset <- pcoa_bac$points[, 1:2]
pcoa_vir_subset <- pcoa_vir$points[, 1:2]

# Perform Procrustes analysis on the subset
pro_bac_vir_subset <- procrustes(pcoa_bac_subset, pcoa_vir_subset, symmetric = TRUE)
protest(pcoa_bac_subset,pcoa_vir_subset)


Pro_Y <- cbind(data.frame(pro_bac_vir_subset$Yrot), data.frame(pro_bac_vir_subset$X))
Pro_X <- data.frame(pro_bac_vir_subset$rotation)
Pro_Y$group <- c("NTU-30_initial_period","NTU-30_initial_period","NTU-30_initial_period","NTU-30_later_period","NTU-30_later_period","NTU-30_later_period","NTU-35_initial_period","NTU-35_initial_period","NTU-35_initial_period","NTU-35_later_period","NTU-35_later_period","NTU-35_later_period")
# 绘图

p_protest<-ggplot(data = Pro_Y) +

  geom_point(aes(X1, X2, color = group), size = 2, shape = 16) + 
  geom_point(aes(Dim1, Dim2,color = group), size = 2, shape = 17) +
  scale_color_manual(values = c('red3', 'green3',"blue","cyan")) +
  geom_segment(aes(x = X1, y = X2, 
                   xend = (X1 + Dim1) / 2, yend = (X2 + Dim2) / 2), 
               arrow = arrow(length = unit(0, 'cm')), 
               color = "black", size = 0.5) +
  geom_segment(aes(x = (X1 + Dim1) / 2, y = (X2 + Dim2) / 2, 
                   xend = Dim1, yend = Dim2), 
               arrow = arrow(length = unit(0, 'cm')),
               color = "black", size = 0.5) +
  geom_text_repel(aes(label = row.names(Pro_Y), x = X1, y = X2), color = 'blue', size = 2) + 
  theme(panel.grid = element_blank(),
        panel.background = element_rect(color = 'black', fill = 'transparent'),
        legend.key = element_rect(fill = 'transparent'),
        axis.ticks.length = unit(0.4,"lines"), 
        axis.ticks = element_line(color = 'black'),
        axis.line = element_line(colour = "black"), 
        axis.title.x = element_text(colour = 'black', size = 14),
        axis.title.y = element_text(colour = 'black', size = 14),
        axis.text = element_text(colour = 'black', size = 12)) +
  labs(x = 'Dimension 1', y = 'Dimension 2', color = '') +
  labs(title = "Correlation between community and environment") + 
  geom_vline(xintercept = 0, color = 'gray', linetype = 2, size = 0.3) +
  geom_hline(yintercept = 0, color = 'gray', linetype = 2, size = 0.3) +
  geom_abline(intercept = 0, slope = Pro_X[1, 2] / Pro_X[1, 1], size = 0.3) +
  geom_abline(intercept = 0, slope = Pro_X[2, 2] / Pro_X[2, 1], size = 0.3) +
  annotate('text', label = 'Procrustes analysis:\n M2 = 0.02975 , p-value = 0.001',
           x = -0.3, y = 0.3, size = 4, hjust = 0) +
  theme(plot.title = element_text(size = 14, colour = "black", 
                                  hjust = 0.5, face = "bold"))


ggsave('bacteria_pcoa.pdf', p_bac, width = 7.5, height = 5.5)
ggsave('virus_pcoa.pdf', p_vir, width = 7.5, height = 5.5)
ggsave('protest_pcoa.pdf', p_protest, width = 7.5, height = 5.5)
```

### Spacers statistic

```R
mkdir -p  output_result/spacer_statistic/
 cp /Users/dengxuhan/Desktop/new_sbr_phage/11_dreped_genome/13_crisprone_drep_non_redundant/CRISPRidentify_bin/spacer/all-spacer.fa output_result/spacer_statistic/bins_spacers.fa

```

Name replace\(Not necessary, just for me\)

```Bash
python python_script/name_substitution_txt.py -i output_result/spacer_statistic/bins_spacers.fa -o output_result/spacer_statistic/modified_bins_spacers.fa

```

Others should run the following line 

```Bash
mv output_result/spacer_statistic/bins_spacers.fa output_result/spacer_statistic/modified_bins_spacers.fa
```

Seqkit extract info of spacers

```Bash
conda activate smallkit
seqkit fx2tab -j 30 -l -n -H output_result/spacer_statistic/modified_bins_spacers.fa > output_result/spacer_statistic/bins_spacers_statistic.txt
```

prokka\_16s

```Bash
for file in genome/*.fna; do b_name=$(basename $file .fna);echo $b_name; prokka --cpu 60 --prefix ${b_name} --outdir prokka_result/${b_name} $file; done
```

