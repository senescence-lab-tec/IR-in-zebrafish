#!/bin/bash

#code to run ame

#define directories

#main directory
main_dir=/home/jesusgm1711/Documents/my_data/zebrafish/motif_enrichment/ame/ame_myData_zebrafish_RNA_alphabet/full_intron_length/

#directory containing input bed files
input_dir=$main_dir/input/

#directory for storing fasta files (DNA alphabet)
fastaDNA_dir=$main_dir/fasta_DNA/

#directory for storing fasta files (RNA alphabet)
fastaRNA_dir=$main_dir/fasta_RNA/

#file containing Danio rerio rbms from cisbp-rna (RNA alphabet)
rbms=$main_dir/rbms/Danio_rerio.meme

#directory for storing the output
output_dir=$main_dir/output/

#download the zebrafish genome (GRCz11)
wget https://ftp.ensembl.org/pub/release-102/fasta/danio_rerio/dna/Danio_rerio.GRCz11.dna.primary_assembly.fa.gz -P $main_dir/genome/
gzip -d $main_dir/genome/Danio_rerio.GRCz11.dna.primary_assembly.fa.gz

#path to the zebrafish reference genome
genome_dir=$main_dir/genome/Danio_rerio.GRCz11.dna.primary_assembly.fa


#(1) retrieve intron sequences

echo "retrieving intron sequences"

for file in $input_dir/*.bed; do
	
	#run bedtools
	bedtools getfasta -fi $genome_dir -bed $file -s -fo $fastaDNA_dir/$(basename $file .bed).fa.out
	
done


#(2) replace T's for U's (RNA alphabet)

echo "converting to RNA alphabet"

for file in $fastaDNA_dir/*.fa.out; do
	
	#using sed
	sed '/^>/! s/T/U/g' $file > $fastaRNA_dir/$(basename $file .fa.out)_RNA.fa.out
	
done


#(3) run ame

echo "running ame"

#identify enriched rbms
for file in $fastaRNA_dir/*_RNA.fa.out; do

	#create folder for ame output
	file_name=$(basename $file _RNA.fa.out)
	output_folder=$output_dir/$file_name
	mkdir $output_folder

	#run ame
	ame --method fisher --scoring avg --o $output_folder --control --shuffle-- $file $rbms

done


