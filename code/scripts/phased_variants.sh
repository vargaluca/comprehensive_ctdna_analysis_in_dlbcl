#!/usr/bin/env bash

export LC_ALL=C

# parameters and process specifications
if [ $# -eq 0 ]; then
        echo "No parameters specified."
        echo " "
        echo "phased variant capture tool"
        echo "github: https://github.com/vargaluca/comprehensive_ctdna_analysis_in_dlbcl"
        echo " "
        echo "usage:"
        echo "bash phased_variants.sh -o output_dir -i input_file.csv -b bam_file.bam -p call"
        echo " "
        echo "options:"
        echo "-h, --help                show brief help"
        echo "-p, --process             'call', 'only-call', 'only-filter', 'extract', 'recall'"
        echo "-i, --input               specify input variants csv file"
	      echo "-b, --bam			            specify corresponding input bam file"
        echo "-o, --outdir              specify output directory"
        echo "-t, --ct-variants         specify ctdna variants file"
        echo "-m, --mode                0, 1, 2 variant requirements for recall function"
exit 1
else
while test $# -gt 0; do
  case "$1" in
    -h|--help)
        echo " "
        echo "phased variant capture tool"
        echo "github: https://github.com/vargaluca/comprehensive_ctdna_analysis_in_dlbcl"
        echo " "
        echo "usage:"
        echo "bash phased_variants.sh -o output_dir -i input_file.csv -b bam_file.bam -p call"
        echo " "
        echo "options:"
        echo "-h, --help                show brief help"
        echo "-p, --process             'call', 'only-call', 'only-filter', 'extract', 'recall'"
        echo "-i, --input               specify input variants csv file"
        echo "-b, --bam                 specify corresponding input bam file"
        echo "-o, --outdir              specify output directory"
        echo "-t, --ct-variants         specify ctdna variants file"
        echo "-m, --mode                0, 1, 2 variant requirements for recall function"
      exit 0
      ;;
    -i|--input)
      shift
      if test $# -gt 0; then
        export INPUT=$1
      else
        echo "no input tsv specified"
        exit 1
      fi
      shift
      ;;
    -o|--outdir)
      shift
      if test $# -gt 0; then
        export OUTDIR=$1
      else
        echo "no output directory specified"
        exit 1
      fi
      shift
      ;;
    -b|--bam)
      shift
      if test $# -gt 0; then
        export BAM=$1
      else
        echo "no bam file specified"
        exit 1
      fi
      shift
      ;;
    -t|--ct-variants)
      shift
      if test $# -gt 0; then
        export CTDNA=$1
      else
        echo "no ctDNA variant list specified"
        exit 1
      fi
      shift
      ;;
    -m|--mode)
      shift
      if test $# -gt 0; then
        export MODE=$1
      else
        echo "no mode specified"
        exit 1
      fi
      shift
      ;;
    -p|--process)
      shift
      if test $# -gt 0; then
        export PROCESS=$1
        else
        echo "no process specified"
        exit 1
      fi
      shift
      ;;
    *)
      break
      ;;
  esac
done
fi

#configuration
set -euo pipefail

#loading variables from config.sh
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$script_dir/config.sh"

# set variable for samtools and Rscript
pick() {
    local candidate
    for candidate in "$1" "$2"; do
        if [[ -n "$candidate" ]] && command -v "$candidate" >/dev/null 2>&1; then
            echo "$candidate"
            return 0
        fi
    done
    echo "Error: neither '$1' nor '$2' is executable" >&2
    return 1
}

# choose set path from config if working, if not, then use env (for docker)
samtools="$(pick $samtools "${SAMTOOLS:-}")"
Rscript="$(pick $Rscript "${RSCRIPT:-}")"

scripts=$script_dir/R

# functions
call() {
mkdir -p $OUTDIR

#setting variables
table=$(basename "$INPUT")
sample_id=$(echo $table | cut -f 1 -d ".")
outfile=$OUTDIR/$sample_id.unfiltered_pv.csv

#removing outfile if it exists
if [ -f $outfile ]; then
rm $outfile
fi

#running call function
if [ -f $INPUT ]; then

  echo "processing $sample_id"
  $Rscript $scripts/phased.R $INPUT $outfile $sample_id #running phased.R script

      if [ -f $outfile ]; then #check whether unfiltered file exists and isn't empty, return appropriate message

          if [ -s $outfile ]; then
            unfiltered=$(tail -n +2 $outfile | wc -l)
            echo "$(basename $outfile) successfully created with $unfiltered variant pairs."
          fi

      else
        echo "$sample_id unfiltered variants file does not exist."
      fi

else
  echo "variant table not found"
fi
}

filter() {
#setting variables
table=$(basename "$INPUT")
sample_id=$(echo $table | cut -f 1 -d ".")
outfile=$OUTDIR/$sample_id.filtered_pv.csv
unfiltered=$OUTDIR/$sample_id.unfiltered_pv.csv
bamfile=$BAM

#removing outfile if it exists
if [ -f $outfile ]; then
rm $outfile
fi

#if process is only-filter, then rewrite variables
if [[ $PROCESS == "only-filter" ]]; then
    unfiltered=$INPUT
    table=$(basename "$INPUT")
    sample_id=$(echo $table | cut -f 1 -d ".")
    outfile=$OUTDIR/$sample_id.filtered_pv.csv
fi

#running filter function
if [ -f $INPUT ]; then
    if [ -f $BAM ]; then
      echo "filtering cis variants from $table"
      echo "$(head -n 1 $unfiltered),reads_from_bam" >> $outfile

          cat $unfiltered | tail -n +2 | while read -r line #for every line in unfiltered phased file perform this whole thing
          do
            pattern=$(echo $line | cut -f 24 -d ",") #mutation pattern
            md_tag=$(echo $line | cut -f 25 -d ",") #md-tag
            chrom=$(echo $line | cut -f 2 -d ",") #chromosome
            start=$(($(echo $line | cut -f 5 -d ",") - 100)) #genomic coordinate of first variant, minus 100
            end=$(($(echo $line | cut -f 6 -d ",") + 100)) #genomic coordinate of second variant, plus 100
            region="$chrom:$start-$end" #region to search in bam file for cis variants

                if [ $($samtools view -f 1 $bamfile $region | grep $pattern | cut -f 1-25 | grep $md_tag | grep -v "$pattern.*$pattern" | wc -l) -gt 0 ]; then #if grep pattern returns at
                  reads=$($samtools view -f 1 $bamfile $region | grep $pattern | cut -f 1-25 | grep $md_tag | grep -v "$pattern.*$pattern" | wc -l)
                  echo "$line,$reads" >> $outfile
                fi
          done
              if [ -f $outfile ]; then #check whether filtered file exists and isn't empty, return appropriate message
                  if [ -s $outfile ]; then
                    unfilt=$(tail -n +2 $unfiltered | wc -l)
                    filt=$(tail -n +2 $outfile | wc -l)
                    out=$(($unfilt - $filt)) #number of variants thrown out
                    echo "$sample_id filtered variants successfully created with $((filt - 1)) variant pairs."
                    echo "$out variant pairs thrown out."
                  else
                    echo "$sample_id filtered variants file does not exist."
                  fi
              fi
    else
      echo "bam file not found"
    fi
else
  echo "unfiltered pv file not found"
fi
}

extract() {
#setting variables
sample=$(basename "$INPUT" | cut -f 1 -d ".")
outsam=$OUTDIR/$sample.ctdna.sam
outbam=$OUTDIR/$sample.ctdna.bam
sorted=$OUTDIR/$sample.sorted_ctdna.bam

#running extract function
if [ -f $BAM ]; then
    if [ -f $INPUT ]; then
      echo "extracting fragments from $sample"
      $samtools view -H $BAM > $outsam
          cat $INPUT | tail -n +2 | while read -r line
          do
            pattern=$(echo $line | cut -f 24 -d ",")
            md_tag=$(echo $line | cut -f 25 -d ",")
            chrom=$(echo $line | cut -f 2 -d ",")
            start=$(($(echo $line | cut -f 5 -d ",") - 100))
            end=$(($(echo $line | cut -f 6 -d ",") + 100))
            region="$chrom:$start-$end"
            depth1=$(echo $line | cut -f 11 -d ",")
            depth2=$(echo $line | cut -f 12 -d ",")

            $samtools view -f 1 -F 0x400 $BAM $region | grep $pattern | grep $md_tag >> $outsam
          done

      $samtools view -h $outsam | awk '!seen[$0]++' | samtools view -b - > $outbam
      $samtools sort -o $sorted $outbam
      $samtools index $sorted
      rm $outsam $outbam
    else
      echo "input pv file not found"
    fi
else
  echo "input bam file not found"
fi
}

recall() {
#setting variables
sample=$(basename "$INPUT" | cut -f 1 -d ".")
liq_sample=$(basename $BAM | cut -f 1 -d ".")
outfile="$OUTDIR/$liq_sample.recalled_pv.csv"

#removing outfile if it exists
if [ -f $outfile ]; then
rm $outfile
fi

#running recall function
if [ -f $BAM ]; then
    if [ -f $INPUT ]; then
        if [ -f $CTDNA ]; then
		      echo "getting recurring phased variants from $liq_sample"
		      headers=$(head -n 1 $INPUT | cut -f 1-25 -d ",")

		      touch $outfile
		      echo "$headers,called_variants,reads_from_bam" >> $outfile

		      cat $INPUT | tail -n +2 | while read -r line #looping through lines of the input PV file
		          do
			          pattern=$(echo $line | cut -f 24 -d ",")
			          md_tag=$(echo $line | cut -f 25 -d ",")
			          chrom=$(echo $line | cut -f 2 -d ",")
			          start=$(($(echo $line | cut -f 5 -d ",") - 100))
			          end=$(($(echo $line | cut -f 6 -d ",") + 100))
			          region="$chrom:$start-$end"
				            if [ $(samtools view -f 1 -F 0x400 $BAM $region | grep $pattern | cut -f 1-25 | grep $md_tag | grep -v $pattern.*$pattern | wc -l) -gt 0 ]; then
                      
                      #setting variables from the PV file line
                      line_start=$(echo $line | cut -f 2-10 -d ",")
					            gene=$(echo $line | cut -f 3 -d ",")
                      start1=$(echo $line | cut -f 5 -d ",")
                      start2=$(echo $line | cut -f 6 -d ",")
					            ref1=$(echo $line | cut -f 7 -d ",")
                      ref2=$(echo $line | cut -f 8 -d ",")
                      alt1=$(echo $line | cut -f 9 -d ",")
                      alt2=$(echo $line | cut -f 10 -d ",")
                      line_end=$(echo $line | cut -f 19-25 -d ",")
                      
                      #finding variants in the corresponding ctDNA file
					            variant_line1=$(awk -v gene="$gene" -v start1="$start1" -v ref1="$ref1" -v alt1="$alt1" \
                      -F ',' '{if ($2 == gene && $4 == start1 && $5 == ref1 && $6 == alt1) print $0}' $CTDNA)

					            t_depth1=$(awk -v gene="$gene" -v start1="$start1" -v ref1="$ref1" -v alt1="$alt1" -F \
                      ',' '{if ($2 == gene && $4 == start1 && $5 == ref1 && $6 == alt1) print $8}' $CTDNA)

					            t_ref1=$(awk -v gene="$gene" -v start1="$start1" -v ref1="$ref1" -v alt1="$alt1" -F \
                      ',' '{if ($2 == gene && $4 == start1 && $5 == ref1 && $6 == alt1) print $9}' $CTDNA)

					            t_alt1=$(awk -v gene="$gene" -v start1="$start1" -v ref1="$ref1" -v alt1="$alt1" -F \
                      ',' '{if ($2 == gene && $4 == start1 && $5 == ref1 && $6 == alt1) print $10}' $CTDNA)

					            vaf1=$(awk -v gene="$gene" -v start1="$start1" -v ref1="$ref1" -v alt1="$alt1" -F \
                      ',' '{if ($2 == gene && $4 == start1 && $5 == ref1 && $6 == alt1) print ($10/$8)*100}' $CTDNA)

					            variant_line2=$(awk -v gene="$gene" -v start2="$start2" -v ref2="$ref2" -v alt2="$alt2" -F \
                      ',' '{if ($2 == gene && $4 == start2 && $5 == ref2 && $6 == alt2) print $0}' $CTDNA)

                      t_depth2=$(awk -v gene="$gene" -v start2="$start2" -v ref2="$ref2" -v alt2="$alt2" -F \
                      ',' '{if ($2 == gene && $4 == start2 && $5 == ref2 && $6 == alt2) print $8}' $CTDNA)

                      t_ref2=$(awk -v gene="$gene" -v start2="$start2" -v ref2="$ref2" -v alt2="$alt2" -F \
                      ',' '{if ($2 == gene && $4 == start2 && $5 == ref2 && $6 == alt2) print $9}' $CTDNA)

                      t_alt2=$(awk -v gene="$gene" -v start2="$start2" -v ref2="$ref2" -v alt2="$alt2" -F \
                      ',' '{if ($2 == gene && $4 == start2 && $5 == ref2 && $6 == alt2) print $10}' $CTDNA)

                      vaf2=$(awk -v gene="$gene" -v start2="$start2" -v ref2="$ref2" -v alt2="$alt2" -F \
                      ',' '{if ($2 == gene && $4 == start2 && $5 == ref2 && $6 == alt2) print ($10/$8)*100}' $CTDNA)
                          
                          #replacing empty variables with "NA"
					                if [[ -z $t_depth1 ]]; then
						                  if [[ -z $t_depth2 ]]; then
						                    t_depth1="NA" t_depth2="NA" t_ref1="NA" t_ref2="NA" t_alt1="NA" t_alt2="NA" filter1="NA" filter2="NA" vaf1=0 vaf2=0
						                  elif [[ ! -z $t_depth2 ]]; then
                                t_depth1="NA" t_ref1="NA" t_alt1="NA" filter1="NA" vaf1=0
                              fi
					                elif [[ ! -z $t_depth1 ]]; then
 					                   if [[ -z $t_depth2 ]]; then
						                   t_depth2="NA" t_ref2="NA" t_alt2="NA" filter2="NA" vaf2=0
						                 fi
					                fi
                      
                          #counting called variants
                          if [[ $t_depth1 == "NA" ]]; then
                              if [[ $t_depth2 == "NA" ]]; then
                                variants=0
                              else
                                variants=1
                              fi
                          elif [[ $t_depth1 != "NA" ]]; then
                              if [[ $t_depth2 == "NA" ]]; then
                                variants=1
                              else
                                variants=2
                              fi
                          fi

                      reads=$($samtools view -f 1 -F 0x400 $BAM $region | grep $pattern | cut -f 1-25 | grep $md_tag | grep -v $pattern.*$pattern | wc -l)
					            full_line="$liq_sample","$line_start","$t_depth1","$t_depth2","$t_ref1","$t_ref2","$t_alt1","$t_alt2","$vaf1","$vaf2","$line_end","$variants","$reads"
             
                        # getting mode instructions and writing to output
                        if [ -n "${MODE+x}" ]; then
                            if [[ $MODE == "0" ]]; then
                              echo $full_line >> $outfile
                            elif [[ $MODE == "1" ]]; then
                                if [ $variants -ne 0 ]; then
                                  echo $full_line >> $outfile
                                fi
                            elif [[ $MODE == "2" ]]; then
                                if [ $variants -eq 2 ]; then
                                  echo $full_line >> $outfile
                                fi
                            fi
                        else
                            if [ $variants -ne 0 ]; then
                              echo $full_line >> $outfile
                            fi
                        fi

                     fi
               done
        else
          echo "input ctdna variants file not found"
        fi
    else
      echo "input filtered pv file not found"
    fi
else
  echo "input bam file not found"
fi
}

# starting defined process function
if [[ $PROCESS == "call" ]]; then
  call
  filter
  exit 0
elif [[ $PROCESS == "only-call" ]]; then
  call
  exit 0
elif [[ $PROCESS == "only-filter" ]]; then
  filter
  exit 0
elif [[ $PROCESS == "extract" ]]; then
  extract
  exit 0
elif [[ $PROCESS == "recall" ]]; then
  recall
  exit 0
else
  echo "'$PROCESS' process not recognised"
  exit 1
fi
