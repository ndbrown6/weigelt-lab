include weigelt-lab/Makefile.inc
include weigelt-lab/config/gatk.inc

LOGDIR ?= log/snp_fingerprint.$(NOW)

snp_fingerprint : snp_fingerprint/summary.vcf \
				  snp_fingerprint/summary_ft.vcf \
				  snp_fingerprint/sample_clustering.pdf

ifneq ($(findstring IMPACT,$(TARGETS_FILE)),)
DBSNP_SUBSET = $(HOME)/share/lib/bed_files/dbsnp_137.b37.IMPACT.bed
else
DBSNP_SUBSET ?= $(HOME)/share/lib/bed_files/dbsnp_137.b37.EXOME.bed
endif

GATK_WALL_TIME ?= 6:00:00
				 
PROJECT_DIR := $(notdir $(CURDIR))

define genotype-snps
snp_fingerprint/$1.vcf : bam/$1.bam
	$$(call RUN, -c -n 4 -s 2G -m 3G -p $(PROJECT_DIR)/snp_fingerprint -N $1/UnifiedGenotyper -w $(GATK_WALL_TIME),"set -o pipefail && \
																													$$(call GATK_CMD,8G) \
																													-T UnifiedGenotyper \
																													-rf BadCigar \
																													-nt 4 \
																													-R $(REF_FASTA) \
																													--dbsnp $(DBSNP) \
																													-I $$(<) \
																													-L $(DBSNP_SUBSET) \
																													-o $$(@) \
																													--output_mode EMIT_ALL_SITES")

endef
$(foreach sample,$(SAMPLES),\
	$(eval $(call genotype-snps,$(sample))))
	
snp_fingerprint/summary.vcf : $(foreach sample,$(SAMPLES),snp_fingerprint/$(sample).vcf)
	$(call RUN, -c -s 16G -m 20G -p $(PROJECT_DIR)/snp_fingerprint -N CombineVariants -w $(GATK_WALL_TIME),"set -o pipefail && \
																											$(call GATK_CMD,16G) \
																											-T CombineVariants \
																											$(foreach vcf,$^,--variant $(vcf) ) \
																											-o $@ \
																											--genotypemergeoption UNSORTED \
																											-R $(REF_FASTA)")

snp_fingerprint/summary_ft.vcf : snp_fingerprint/summary.vcf
	$(INIT) grep '^#' $< > $@ && grep -e '0/1' -e '1/1' $< >> $@

snp_fingerprint/sample_clustering.pdf : snp_fingerprint/summary_ft.vcf
	$(call RUN,-n 1 -s 16G -m 20G -p $(PROJECT_DIR)/snp_fingerprint -N plot -v $(VARIANT_ANNOTATION_ENV),"set -o pipefail && \
																										  $(RSCRIPT) $(SCRIPTS_DIR)/misc_tools/sample_clustering.R \
																										  --input_file $(<) \
																										  --output_file $(@) \
																										  --sample_pairs '$(SAMPLE_PAIRS)' \
																										  --genome b37")
								    
..DUMMY := $(shell mkdir -p version; \
	echo "GATK" > version/snp_fingerprint.txt; \
	R --version >> version/snp_fingerprint.txt)
.SECONDARY:
.DELETE_ON_ERROR:
.PHONY: snp_fingerprint clean

clean :
	bash -O extglob -c 'rm -f -- snp_fingerprint/!(summary|summary_ft).vcf*'