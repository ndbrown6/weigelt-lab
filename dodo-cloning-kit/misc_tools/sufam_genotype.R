#!/usr/bin/env Rscript

suppressPackageStartupMessages(library("optparse"))
suppressPackageStartupMessages(library("readr"))
suppressPackageStartupMessages(library("dplyr"))
suppressPackageStartupMessages(library("magrittr"))
suppressPackageStartupMessages(library("fuzzyjoin"))

if (!interactive()) {
    options(warn = -1, error = quote({ traceback(); q('no', status = 1) }))
}

optList = list(make_option("--option", default = NA, type = 'character', help = "analysis type"),
               make_option("--sample_set", default = NA, type = 'character', help = "sample set"),
		       make_option("--tumor_sample", default = NA, type = 'character', help = "tumor sample"),
		       make_option("--normal_sample", default = NA, type = 'character', help = "normal sample"),
		       make_option("--input_file", default = NA, type = 'character', help = "input file"),
		       make_option("--output_file", default = NA, type = 'character', help = "output file"))
parser = OptionParser(usage = "%prog", option_list = optList)
arguments = parse_args(parser, positional_arguments = T)
opt = arguments$options

if (as.numeric(opt$option)==1) {
	sample_set = unlist(strsplit(x = as.character(opt$sample_set), split = " ", fixed=TRUE))
	tumor_sample = unlist(strsplit(x = as.character(opt$tumor_sample), split = " ", fixed=TRUE))
	normal_sample = unlist(strsplit(x = as.character(opt$normal_sample), split = " ", fixed=TRUE))
	sample_set = setdiff(sample_set, normal_sample)
	smry = readr::read_tsv(file = as.character(opt$input_file), col_names = TRUE, col_types = cols(.default = col_character())) %>%
	       readr::type_convert() %>%
	       dplyr::filter(Tumor_Sample_Barcode %in% sample_set) %>%
	       dplyr::filter(Matched_Norm_Sample_Barcode == normal_sample) %>%
	       dplyr::mutate(UUID = paste0(Chromosome, ":", Start_Position, "_", Reference_Allele, ">", Tumor_Seq_Allele2)) %>%
	       dplyr::filter(!duplicated(UUID))
	
	maf = smry %>%
		  dplyr::select(-UUID, -qt, -q1, -q2) %>%
		  dplyr::mutate(Tumor_Sample_Barcode = NA) %>%
		  dplyr::mutate(Matched_Norm_Sample_Barcode = NA) %>%
		  dplyr::mutate(Chromosome = factor(Chromosome, levels = c(1:23, "X", "Y", "MT"), ordered = TRUE)) %>%
		  readr::type_convert() %>%
		  dplyr::arrange(Chromosome, Start_Position)
		  
	readr::write_tsv(maf, path = gsub(".vcf", ".maf", as.character(opt$output_file), fixed = TRUE), append = FALSE, col_names = TRUE)
	       
	 vcf = smry %>%
	 	   dplyr::mutate(`#CHROM` = Chromosome,
					     POS = Start_Position,
					     ID = UUID,
					     REF = Reference_Allele,
					     ALT = Tumor_Seq_Allele2,
					     QUAL = 100,
					     FILTER = "PASS",
					     INFO = ".") %>%
		   dplyr::select(`#CHROM`, POS, ID, REF, ALT, QUAL, INFO) %>%
	       dplyr::mutate(`#CHROM` = factor(`#CHROM`, levels = c(1:23, "X", "Y", "MT"), ordered = TRUE)) %>%
	       readr::type_convert() %>%
	       dplyr::arrange(`#CHROM`, POS)
	       
	cat("##fileformat=VCFv4.2\n", file = as.character(opt$output_file), append = FALSE)
	readr::write_tsv(x = vcf, path = as.character(opt$output_file), append = TRUE, col_names = TRUE)

} else if (as.numeric(opt$option)==2) {
	sample_set = unlist(strsplit(x = as.character(opt$sample_set), split = " ", fixed=TRUE))
	normal_sample = unlist(strsplit(x = as.character(opt$normal_sample), split = " ", fixed=TRUE))
	sample_set = setdiff(sample_set, normal_sample)
	smry = readr::read_tsv(file = as.character(opt$input_file), col_names = TRUE, col_types = cols(.default = col_character())) %>%
	       readr::type_convert() %>%
	       dplyr::filter(Tumor_Sample_Barcode %in% sample_set) %>%
	       dplyr::filter(Matched_Norm_Sample_Barcode == normal_sample) %>%
	       dplyr::mutate(UUID = paste0(Chromosome, ":", Start_Position, "_", Reference_Allele, ">", Tumor_Seq_Allele2)) %>%
	       dplyr::filter(!duplicated(UUID)) %>%
	       dplyr::mutate(`#CHROM` = Chromosome,
					     POS = Start_Position,
					     ID = UUID,
					     REF = Reference_Allele,
					     ALT = Tumor_Seq_Allele2,
					     QUAL = 100,
					     FILTER = "PASS",
					     INFO = ".") %>%
	       dplyr::select(`#CHROM`, POS, ID, REF, ALT, QUAL, INFO) %>%
	       dplyr::mutate(`#CHROM` = factor(`#CHROM`, levels = c(1:23, "X", "Y", "MT"), ordered = TRUE)) %>%
	       readr::type_convert() %>%
	       dplyr::arrange(`#CHROM`, POS)
	       
	cat("##fileformat=VCFv4.2\n", file = as.character(opt$output_file), append=FALSE)
	readr::write_tsv(x = smry, path = as.character(opt$output_file), append = TRUE, col_names = TRUE)

} else if (as.numeric(opt$option)==3) {
	tumor_sample = unlist(strsplit(x = as.character(opt$tumor_sample), split = " ", fixed=TRUE))
	normal_sample = unlist(strsplit(x = as.character(opt$normal_sample), split = " ", fixed=TRUE))
	
	t_maf = readr::read_tsv(file = paste0("sufam/", tumor_sample, "/", tumor_sample, ".maf"), comment = "#", col_names = TRUE, col_types = cols(.default = col_character())) %>%
		    readr::type_convert() %>%
		    dplyr::mutate(Chromosome = as.character(Chromosome)) %>%
		    dplyr::mutate(Chromosome = case_when(
							 Chromosome == "23" ~ "X",
							 Chromosome == "24" ~ "Y",
							 Chromosome == "25" ~ "MT",
							 TRUE ~ Chromosome
			))
			
	t_gt = readr::read_tsv(file = paste0("sufam/", tumor_sample, "/", tumor_sample, ".txt"), col_names = TRUE, col_types = cols(.default = col_character())) %>%
		   readr::type_convert() %>%
		   dplyr::select(t_depth = cov,
					     t_alt_count = val_al_count)
					     
	t_cn = readr::read_tsv(file = paste0("facets_suite/", tumor_sample, "_", normal_sample, "/", tumor_sample, "_", normal_sample, "_hisens.cncf.txt"), col_names = TRUE, col_types = cols(.default = col_character())) %>%
		   readr::type_convert() %>%
		   dplyr::mutate(chrom = as.character(chrom)) %>%
		   dplyr::mutate(chrom = case_when(
							 chrom == "23" ~ "X",
							 chrom == "24" ~ "Y",
							 chrom == "25" ~ "MT",
							 TRUE ~ chrom
			)) %>%
			readr::type_convert() %>%
			dplyr::mutate(qt = tcn.em,
						  q1 = lcn.em,
					      q2 = tcn.em - lcn.em) %>%
			dplyr::select(Chromosome = chrom,
						  Start_Position = loc.start,
						  End_Position = loc.end,
						  qt, q1, q2)

	n_gt = readr::read_tsv(file = paste0("sufam/", normal_sample, "/", normal_sample, ".txt"), col_names = TRUE, col_types = cols(.default = col_character())) %>%
		   readr::type_convert() %>%
		   dplyr::select(n_depth = cov,
					     n_alt_count = val_al_count)
					     
	t_maf = t_maf %>%
			dplyr::select(-t_depth, -t_ref_count, -t_alt_count, -n_depth, -n_ref_count, -n_alt_count) %>%
			dplyr::bind_cols(t_gt) %>%
		    dplyr::mutate(t_ref_count = t_depth - t_alt_count) %>%
			dplyr::bind_cols(n_gt) %>%
		  	dplyr::mutate(n_ref_count = n_depth - n_alt_count) %>%
		  	dplyr::mutate(Tumor_Sample_Barcode = tumor_sample,
		  				  Tumor_Sample_UUID = tumor_sample,
		  				  Matched_Norm_Sample_Barcode = normal_sample,
		  				  Matched_Norm_Sample_UUID = normal_sample) %>%
		  	dplyr::mutate(Chromosome = as.character(Chromosome)) %>%
	        fuzzyjoin::genome_left_join(t_cn, by = c("Chromosome", "Start_Position", "End_Position")) %>%
	        dplyr::select(-Chromosome.y, -Start_Position.y, -End_Position.y) %>%
	        dplyr::rename(Chromosome = Chromosome.x,
	    				  Start_Position = Start_Position.x,
	    				  End_Position = End_Position.x)
			
	readr::write_tsv(x = t_maf, path = as.character(opt$output_file), append = FALSE, col_names = TRUE)

} else if (as.numeric(opt$option)==4) {
	sample_pairs = unlist(strsplit(x = as.character(opt$sample_set), split = " ", fixed=TRUE))
	maf = list()
	for (i in 1:length(sample_pairs)) {
		maf[[i]] = readr::read_tsv(file = paste0("sufam/", sample_pairs[i], "/", sample_pairs[i], ".ann.maf"), comment = "#", col_names = TRUE, col_types = cols(.default = col_character()))
	}
	maf = do.call(bind_rows, maf) %>%
	      readr::type_convert()
	      
	readr::write_tsv(x = maf, path = as.character(opt$output_file), append = FALSE, col_names = TRUE)

} else if (as.numeric(opt$option)==5) {
	smry = readr::read_tsv(file = "summary/mutation_summary_ft.txt", col_names = TRUE, col_types = cols(.default = col_character())) %>%
	       readr::type_convert() %>%
	       dplyr::mutate(uuid = paste0(Chromosome, ":", Start_Position, ":", Reference_Allele, ">", Tumor_Seq_Allele2, "_", Tumor_Sample_Barcode)) %>%
	       dplyr::mutate(`Is_Present?` = TRUE) %>%
	       dplyr::select(uuid, `Is_Present?`)

	maf = readr::read_tsv(file = "sufam/mutation_summary.maf", col_names = TRUE, col_types = cols(.default = col_character())) %>%
		  readr::type_convert() %>%
		  dplyr::mutate(uuid = paste0(Chromosome, ":", Start_Position, ":", Reference_Allele, ">", Tumor_Seq_Allele2, "_", Tumor_Sample_Barcode)) %>%
		  dplyr::left_join(smry, by = "uuid") %>%
		  dplyr::mutate(`Is_Present?` = case_when(
		  		is.na(`Is_Present?`) ~ FALSE,
		  		TRUE ~ TRUE
		  )) %>%
		  dplyr::select(-uuid)
	      
	readr::write_tsv(x = maf, path = as.character(opt$output_file), append = FALSE, col_names = TRUE)
}
