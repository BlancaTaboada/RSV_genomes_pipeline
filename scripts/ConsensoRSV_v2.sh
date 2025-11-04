#!/bin/bash
# Autor: Blanca Taboada

# Programa que genera geomas consenso de RSV
#Antes de correr el script debe estar los genomas de referencia indexados para bowtie  

# Argumentos del script
##Parameters:
## 1) Path del archivo txt con los nombres de las muestras analizar. /path/
## 2) Nombre del archivo txt con los nombres de las muestras analizar. ej. FileName.txt
## 3) Path donde estan los genomas fasta de referencia con la extension fasta. ej. Geneoma.fasta
##		Deben tener los fasta el mismo nombre que los indexados por bowtie. Va a comparar 
##		con todos los genoma que esten en la carpeta. En este caso 4.
## qsub -R y -l h_rt=23:59:59 -t 1-10:2 ConsensoRSV_v2.sh /scratch/btaboada/2022_CursoMeta/Result FilesName.txt /scratch/btaboada/DBs/Influenza
## FileName.txt: Nombre de archivos analizar.

source $HOME/.bashrc
module load programs/bowtie2-2.5.0
module load programs/samtools-1.22
module load programs/bamtools-2.5.1
module load programs/bcftools-1.22
module load programs/ivar-1.3.1
# Salida estandar y de errror juntas en la salida estandar y las coloca en la carpeta de Programas
#$ -N RSVConse
#$ -j y
#$ -o /scratch/btaboada/Programs
#$ -pe thread 2
#$ -l h_vmem=2G

if [ $# -ge 3 ]; then
	cd $1
	FILE1=$(cat $2 | head -n $SGE_TASK_ID| tail -1)
	echo $FILE1
	num=$(($SGE_TASK_ID + 1))
	FILE2=$(cat $2 | head -n $num| tail -1)
	echo $FILE2

	# Obtener extensión del archivo
	nSe=${FILE1%.*}
	tipo=${FILE1#$nSe.}
	nSe=${FILE1%%.*}	
	# Nombre de archivos salida
	TEMP=''
	R1='R1_'
	FLT=${nSe/$R1/$TEMP}

	echo "1. INITIAL READS: " 
	#Revisar extensión y contar lecturas
	if [ $tipo == 'fastq' ]; then
		echo "Numero de lecturas iniciales en $FILE1 $FILE2 :"
		numLin=$(cat $FILE1 $FILE2 | wc -l)
		expr $numLin / 4
	elif [ $tipo == 'gz' ]; then
		echo "Numero de lecturas iniciales en $FILE1 $FILE2 :"
		numLin=$(zcat $FILE1 $FILE2 | wc -l)
		expr $numLin / 4
	else
		echo "El archivo dado NO es fastq o fastq.gz"
	fi
	cd $3
	Refs=$(ls *.fasta)
	cd $1
	for i in $Refs
	do
		nameRef=${i%.*} #Nombre base del genoma de refencia
		nSe=$FLT"_"$nameRef #echo "Nombre base de referencia $nameRef"
		bwRef=${3}${nameRef} #echo "Nombre base de resultado $nSe"
		
		echo "2. MAPPING READS TO REFERENCE WITH BOWTIE...." #G,30 cuando son de 75
		bowtie2 --very-sensitive-local --soft-clipped-unmapped-tlen -t --sam-no-qname-trunc -X 5000 -x $bwRef -1 $FILE1 -2 $FILE2 -S $nSe".sam" --threads $NSLOTS &&
		echo "bowtie2 --very-sensitive-local --soft-clipped-unmapped-tlen -t --sam-no-qname-trunc -X 5000 -x $bwRef -1 $FILE1 -2 $FILE2 -S $nSe".sam" --threads $NSLOTS " ||
		( echo "bowtie2 --very-sensitive-local --soft-clipped-unmapped-tlen -t --sam-no-qname-trunc -X 5000 -x $bwRef -1 $FILE1 -2 $FILE2 -S $nSe".sam" --threads $NSLOTS " ; exit 1 )
		awk 'BEGIN {FS = OFS = "\t"}!/^@/{if ($2 == "77"){print $1,$10,$11}}' $nSe".sam" | awk '{ print "@"$1" "$2"\n"$3"\n""+\n"$4}' >$nSe"_R1_noM.fastq"
		awk 'BEGIN {FS = OFS = "\t"}!/^@/{if ($2 == "141"){print $1,$10,$11}}' $nSe".sam" |awk '{ print "@"$1" "$2"\n"$3"\n""+\n"$4}' >$nSe"_R2_noM.fastq"
		awk 'BEGIN {FS = OFS = "\t"}!/^@/{if (($2 != "141" && $2 != "77") && $1~ /1:N:0/ ){print $1,$10,$11}}' $nSe".sam" | awk '{ print "@"$1" "$2"\n"$3"\n""+\n"$4}' >$nSe"_R1_M.fastq"
		awk 'BEGIN {FS = OFS = "\t"}!/^@/{if (($2 != "141" && $2 != "77") && $1~ /2:N:0/ ){print $1,$10,$11}}' $nSe".sam" | awk '{ print "@"$1" "$2"\n"$3"\n""+\n"$4}' >$nSe"_R2_M.fastq"
	echo ""
	done
	Sams=$(ls "$FLT"*R1_M.fastq"")
	MapsMax=0
	for j in $Sams 
	do 
		echo $j 
		Maps=$(grep -c @NS $j)
		echo $Maps
		if [ ${Maps} -gt ${MapsMax} ]; then
			 MapsMax=$(($Maps))
			 nameSeq=${j%_R1*}
			 BowRef=${nameSeq#*Dp_}
		fi
	done
	nameBase=${nameSeq%_Dp*}
	echo "El mapeo Maximo es $nameSeq $MapsMax $BowRef"
	find -type f -name "*$nameBase*" -not -name "*Dp.fastq.gz" -not -name "*$BowRef*" -exec rm {} \;
	echo ""
	
	echo "3. CONVERTIR SAM -> BAM "
	samtools view -bT $3"/"$BowRef".fasta" $nameSeq".sam" -o $nameSeq".bam" --threads 2 && echo "samtools view -bT $3"/"$BowRef".fasta" $nameSeq".sam" -o $nameSeq".bam" --threads 2 ... OK" || 
		( echo "samtools view -bT $3"/"$BowRef".fasta" $nameSeq".sam" -o $nameSeq".bam" --threads 2 ... ERROR" ; exit 1 ) 
	echo""
	
	if [ $? -eq 0 ] 
	then
		echo "4. ORDENAR BAM ..."
		samtools sort $nameSeq".bam" -o $nameSeq".srt.bam" --threads 2 && echo "samtools sort $nameSeq".bam" -o $nameSeq".srt.bam" --threads 2 ... OK" ||
			( echo "samtools sort $nameSeq".bam" -o $nameSeq".srt.bam" --threads 2 ... ERROR"; exit 1 )
		rm $nameSeq".bam"
		samtools index $nameSeq".srt.bam" && echo "samtools index $nameSeq".srt.bam" ... OK " ||
			( echo "samtools index $nameSeq".srt.bam" ... ERROR " ; exit 1 )
		echo""
		
		if [ $? -eq 0 ] 
		then		
			echo "7. LLAMAR VARIANTES Y LIMPIAR" 
			samtools mpileup -A -B -d 1000000 -Q 0 -f $3"/"$BowRef".fasta" $nameSeq".srt.bam" | ivar variants  -p $nameSeq".ivar" -q 10 -t 0.03 && 
			echo "samtools mpileup -A -d 1000000 -Q 0 -f $3"/"$BowRef".fasta" $nameSeq".srt.bam" | ivar variants  -p $nameSeq".ivar" -q 10 -t 0.03 ... OK" ||
			(echo "samtools mpileup -A -d 1000000 -Q 0 -f $3"/"$BowRef".fasta" $nameSeq".srt.bam" | ivar variants  -p $nameSeq".ivar" -q 10 -t 0.03 ... ERROR"; exit 1)
			samtools mpileup -aa -B -A -d 1000000 -Q 0 $nameSeq".srt.bam" | ivar consensus  -q 10 -t 0 -m 5 -n N -p $nameSeq".ivar" &&
			echo "samtools mpileup -B -aa -A -d 1000000 -Q 0 $nameSeq".srt.bam" | ivar consensus  -q 10 -t 0 -m 5 -n N -p $nameSeq".ivar" ... OK" ||
			(echo "samtools mpileup -B -aa -A -d 1000000 -Q 0 $nameSeq".srt.bam" | ivar consensus  -q 10 -t 0 -m 5 -n N -p $nameSeq".ivar" ... OK")
			mv $nameSeq".ivar.fa" $nameSeq".ivar.fasta"
			perl /scratch/btaboada/Programs/cleanConsensus_v4.pl $nameSeq".ivar.fasta" $nameSeq".ivar.tsv" $nameSeq".ivar2.fasta"  $3"/"$BowRef".fasta"
			rm $nameSeq".ivar.fasta"
						
			if [ $? -eq 0 ] 
			then
				zipF=$(ls "$nameSeq"*.fastq"" "$nameSeq"*.sam"" "$nameSeq"*qual.txt"" "$nameSeq"*.ivar2.fasta"" "$nameSeq"*.ivar.tsv"")
				for z in $zipF
				do
					gzip -q $z
				done
				if [ ! -d FASTA ]; then
					mkdir FASTA
				fi
				if [ ! -d SAM ]; then
					mkdir SAM
				fi
				if [ ! -d BAM ]; then
					mkdir BAM
				fi
				if [ ! -d VIRUS ]; then
					mkdir VIRUS
				fi
				zcat $(ls $nameSeq*ivar2.fasta.gz) >$nameSeq"_All_ivar2.fasta"
				mv $(ls $nameSeq*.sam.gz) SAM
				mv $(ls $nameSeq*.bam*) BAM
				mv $(ls $nameSeq*.ivar2.fasta.gz) FASTA
				mv $(ls $nameSeq*.ivar.tsv.gz) FASTA
				mv $(ls $nameSeq*.vcf.gz) FASTA
				mv $(ls $nameSeq*.ivar.qual.txt.gz) FASTA
				mv $(ls $nameSeq*_M.fastq.gz) VIRUS
			else
				echo "ERROR EN.. 7) LLAMAR VARIANTES Y LIMPIAR!!"
			fi
			
		else
			echo "ERROR EN.. 4) ORDENAR BAM!!"
		fi
	else
		echo "ERROR EN.. 3) CONVERTIR SAM!!"
	fi
else
	echo "ERROR. SON 3 PARAMETROS DE ENTRADA!!"
fi
