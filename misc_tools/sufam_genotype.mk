include weigelt-lab/Makefile.inc

LOGDIR ?= log/sufam_genotype.$(NOW)

SUFAM_OPTS = --mpileup-parameters='-A -q 15 -Q 15 -d 15000'

sufam : $(foreach sample,$(TUMOR_SAMPLES),sufam/$(sample)/$(sample).vcf) \
		$(foreach sample,$(TUMOR_SAMPLES),sufam/$(sample)/$(sample).maf) \
		$(foreach sample,$(TUMOR_SAMPLES),sufam/$(sample)/$(sample).txt) \
		$(foreach sample,$(NORMAL_SAMPLES),sufam/$(sample)/$(sample).vcf) \
		$(foreach sample,$(NORMAL_SAMPLES),sufam/$(sample)/$(sample).txt) \
		$(foreach pair,$(SAMPLE_PAIRS),sufam/$(pair)/$(pair).ann.maf) \
		sufam/mutation_summary.maf \
		sufam/mutation_summary_ft.maf
		   
PROJECT_DIR := $(notdir $(CURDIR))

define sufam-gt-tumor
sufam/$1/$1.vcf : summary/mutation_summary_ft.txt
	$$(call RUN,-c -n 1 -s 4G -m 8G -p $(PROJECT_DIR)/sufam -N vcf/$1,"set -o pipefail && \
																	   $(RSCRIPT) $(SCRIPTS_DIR)/misc_tools/sufam_genotype.R \
																	   --option 1 \
																	   --sample_set '$(set.$1)' \
																	   --tumor_sample $1 \
																	   --normal_sample '$(normal.$1)' \
																	   --input_file $$(<) \
																	   --output_file $$(@)")
																	   
sufam/$1/$1.maf : sufam/$1/$1.vcf
					 
sufam/$1/$1.txt : sufam/$1/$1.vcf bam/$1.bam
	$$(call RUN,-c -n 1 -s 2G -m 4G -p $(PROJECT_DIR)/sufam -N genotype/$1 -v $(SUFAM_ENV),"set -o pipefail && \
																							sufam \
																							--sample_name $1 \
																							$$(SUFAM_OPTS) \
																							$$(REF_FASTA) \
																							$$(<) \
																							$$(<<) \
																							> $$(@)")

endef
$(foreach sample,$(TUMOR_SAMPLES),\
		$(eval $(call sufam-gt-tumor,$(sample))))
		
define sufam-gt-normal
sufam/$1/$1.vcf : summary/mutation_summary_ft.txt
	$$(call RUN,-c -n 1 -s 4G -m 8G -p $(PROJECT_DIR)/sufam -N vcf/$1,"set -o pipefail && \
																	   $(RSCRIPT) $(SCRIPTS_DIR)/misc_tools/sufam_genotype.R \
																	   --option 2 \
																	   --sample_set '$(set.$1)' \
																	   --normal_sample $1 \
																	   --input_file $$(<) \
																	   --output_file $$(@)")
					 
sufam/$1/$1.txt : sufam/$1/$1.vcf bam/$1.bam
	$$(call RUN,-c -n 1 -s 2G -m 4G -p $(PROJECT_DIR)/sufam -N genotype/$1 -v $(SUFAM_ENV),"set -o pipefail && \
																							sufam \
																							--sample_name $1 \
																							$$(SUFAM_OPTS) \
																							$$(REF_FASTA) \
																							$$(<) \
																							$$(<<) \
																							> $$(@)")

endef
$(foreach sample,$(NORMAL_SAMPLES),\
		$(eval $(call sufam-gt-normal,$(sample))))
		
define sufam-gt-pair
sufam/$1_$2/$1_$2.ann.maf : sufam/$1/$1.maf sufam/$1/$1.txt sufam/$2/$2.txt facets_suite/$1_$2/$1_$2_hisens.cncf.txt
	$$(call RUN,-c -n 1 -s 2G -m 3G -p $(PROJECT_DIR)/annotate -N facets/$1/$2,"set -o pipefail && \
																				$(RSCRIPT) $(SCRIPTS_DIR)/misc_tools/sufam_genotype.R \
																				--option 3 \
																				--tumor_sample $1 \
																				--normal_sample $2 \
																				--output_file $$(@)")
													      
endef
$(foreach pair,$(SAMPLE_PAIRS),\
	$(eval $(call sufam-gt-pair,$(tumor.$(pair)),$(normal.$(pair)))))

	
sufam/mutation_summary.maf : $(foreach pair,$(SAMPLE_PAIRS),sufam/$(pair)/$(pair).ann.maf)
	$(call RUN, -c -n 1 -s 8G -m 12G -p $(PROJECT_DIR) -N aggregate,"set -o pipefail && \
																	 $(RSCRIPT) $(SCRIPTS_DIR)/misc_tools/sufam_genotype.R \
																	 --option 4 \
																	 --sample_set '$(SAMPLE_PAIRS)' \
																	 --output_file $(@)")
																	 
sufam/mutation_summary_ft.maf : sufam/mutation_summary.maf
	$(call RUN, -c -n 1 -s 8G -m 12G -p $(PROJECT_DIR) -N filter,"set -o pipefail && \
																  $(RSCRIPT) $(SCRIPTS_DIR)/misc_tools/sufam_genotype.R \
																  --option 5 \
																  --input_file $(<) \
																  --output_file $(@)")
							       
..DUMMY := $(shell mkdir -p version; \
	     R --version > version/sufam_genotype.txt)
.DELETE_ON_ERROR:
.SECONDARY:
.PHONY: sufam clean

clean :
	rm -f sufam/*/*.vcf && \
	rm -f sufam/*/*.txt && \
	rm -f sufam/*/*.maf
