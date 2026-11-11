# palettes ####
pal <- list(
  pal.earthtones = c("#4E6172","#D57500","#8F3B1B","#404F24","#613318","#668D3C"),
  pal.okabe = c("#000000","#E69F00","#56B4E9","#009E73","#F0E442","#0072B2","#D55E00","#CC79A7")
)

# %ni% ####
# "not in" logical expression
'%ni%' <- Negate('%in%')


# ra() ####
# relative abundance transformation
ra <- function(x){x/sum(x)}

# EE() ####
# calculate expected errors in a sequence from a vector of quality scores
EE <- function(qual.scores){
  sum(10^(-qual.scores/10))
}

# plot_bar2() ####
# phyloseq bar plot without lines for each ASV
plot_bar2 <- function (physeq, x = "Sample", y = "Abundance", fill = NULL, 
          title = NULL, facet_grid = NULL, width = 0.9) 
{
  mdf = psmelt(physeq)
  p = ggplot(mdf, aes_string(x = x, y = y, fill = fill))
  p = p + geom_bar(stat = "identity", position = "stack", width = width)
  p = p + theme(axis.text.x = element_text(angle = -90, hjust = 0))
  if (!is.null(facet_grid)) {
    p <- p + facet_grid(facet_grid)
  }
  if (!is.null(title)) {
    p <- p + ggtitle(title)
  }
  return(p)
}

# remove_primers() ####
# Function to remove primers from raw amplicon files

remove_primers <- function(metadata, # metadata object for multi-seq-run samples; must contain "run" column and fwd/rev filepath columns
                           amplicon.colname = "amplicon", # column name that contains the amplicon info for each sample
                           amplicon = "ITS", # which amplicon from the run are you processing (ITS, SSU, LSU, etc)?
                           sampleid.colname = "library_id", # column name in metadata containing unique sample identifier
                           fwd.fp.colname = "fwd_filepath", # name of column in metadata indicating fwd filepath to raw data
                           rev.fp.colname = "rev_filepath",
                           fwd_pattern="_R1_",
                           rev_pattern="_R2_",
                           fwd_primer="CTTGGTCATTTAGAGGAAGTAA",
                           rev_primer="GCTGCGTTCTTCATCGATGC",
                           multithread=parallel::detectCores()-1){
  
  library(tidyverse); packageVersion("tidyverse")
  library(dada2); packageVersion("dada2")
  library(purrr); packageVersion("purrr")
  library(Biostrings); packageVersion("Biostrings")
  library(ShortRead); packageVersion("ShortRead")
  library(parallel); packageVersion("parallel")
  
  # tests
  if(all(is.na(metadata[[fwd.fp.colname]]))){
    stop("Fwd filepath column has no filenames in it.")
  }
  
  # File parsing
  
  # subset metadata to just that amplicon and get fwd and rev file paths
  x <- metadata[metadata[[amplicon.colname]] == amplicon & !is.na(metadata[[fwd.fp.colname]]),]
  fnFs <- x[[fwd.fp.colname]]
  fnRs <- x[[rev.fp.colname]]

  FWD <- fwd_primer # Sequence of FWD primer
  REV <- rev_primer  # Sequence of REV primer
  
  allOrients <- function(primer) {
    # Create all orientations of the input sequence
    require(Biostrings)
    dna <- DNAString(primer)  # The Biostrings works w/ DNAString objects rather than character vectors
    orients <- c(Forward = dna, Complement = complement(dna), Reverse = reverse(dna), 
                 RevComp = reverseComplement(dna))
    return(sapply(orients, toString))  # Convert back to character vector
  }
  FWD.orients <- allOrients(FWD)
  REV.orients <- allOrients(REV)
  
  # Prefilter to remove reads with ambiguous (N) bases ####
  
  # build new directory names
  filtN_paths <- dirname(fnFs)
  filtN_paths <- filtN_paths[!is.na(filtN_paths)]
  filtN_paths <- file.path(filtN_paths,"filtN")
  
  # get sample_names
  sample_names <- x[[sampleid.colname]]
  # make output file paths
  fnFs.filtN <- file.path(filtN_paths, paste0(sample_names,"_filtN_fwd.fastq.gz")) # Put N-filterd files in filtN/ subdirectory
  fnRs.filtN <- file.path(filtN_paths, paste0(sample_names,"_filtN_rev.fastq.gz"))
  
  # create directories, if needed
  # create new directories as needed
  for(i in unique(filtN_paths)){
    if(!file_test("-d", i)){dir.create(i)}
  }
  
  dir.name <- dirname(fnFs) %>% unique
  
  # Check for missing files and remove them from fnFs, fnFs.filtN, fnRs, and fnRs.filtN
  extant_files <- file.exists(fnFs) & file.exists(fnRs)
  fnFs <- fnFs[extant_files]
  fnRs <- fnRs[extant_files]
  fnFs.filtN <- fnFs.filtN[extant_files]
  fnRs.filtN <- fnRs.filtN[extant_files]
  # c(fnFs,fnRs,fnFs.filtN,fnRs.filtN)[which(duplicated(c(fnFs,fnRs,fnFs.filtN,fnRs.filtN)))]
  # Remove reads with any Ns
  
  # only run this if the output files don't exist already from a previous pass through
  fnFs <- fnFs[!file.exists(fnFs.filtN)]; fnFs.filtN <- fnFs.filtN[!file.exists(fnFs.filtN)]
  fnRs <- fnRs[!file.exists(fnRs.filtN)]; fnRs.filtN <- fnRs.filtN[!file.exists(fnRs.filtN)]
  
  if(all(length(fnFs) > 0 & length(fnRs) > 0 & length(fnFs.filtN) > 0 & length(fnRs.filtN) > 0)){
    filterAndTrim(fnFs, fnFs.filtN, fnRs, fnRs.filtN, 
                  maxN = 0, 
                  multithread = ifelse(multithread>1,TRUE,FALSE)) # on Windows, set multithread = FALSE
  }
  
  # rebuild fnFs.filtN and fnRs.filtN BY SAMPLE NAME (bug fixed 2026-11-11). These were previously
  # re-listed with list.files(), which sorts alphabetically (SB1, SB10, SB100, ...), and then paired by
  # position with cutadapt output names in metadata order (SB1, SB2, SB3, ...), so every cutadapt file
  # except the first carried another sample's name. Samples whose filtN files are missing (no reads
  # passed the N filter) are dropped here together with their names.
  fnFs.filtN <- file.path(filtN_paths, paste0(sample_names,"_filtN_fwd.fastq.gz"))
  fnRs.filtN <- file.path(filtN_paths, paste0(sample_names,"_filtN_rev.fastq.gz"))
  has_filtN <- file.exists(fnFs.filtN) & file.exists(fnRs.filtN)
  if(any(!has_filtN)){message("No N-filtered reads for: ", paste(sample_names[!has_filtN], collapse = ", "))}
  sample_names <- sample_names[has_filtN]
  fnFs.filtN <- fnFs.filtN[has_filtN]
  fnRs.filtN <- fnRs.filtN[has_filtN]
  
  # build cutadapt file structure
  path.cut <- file.path(dir.name,"cutadapt")
  # create directories as needed
  for(i in unique(path.cut)){
    if(!dir.exists(i)) dir.create(i)
  }
  
  # build file names for cutadapt output
  fnFs.cut <- file.path(path.cut, paste0(sample_names,"_cutadapt_fwd.fastq.gz"))
  fnRs.cut <- file.path(path.cut, paste0(sample_names,"_cutadapt_rev.fastq.gz"))
  file.exists(fnFs.cut)
  file.info(fnFs.cut)
  # every cutadapt input must be the N-filtered file of the sample named in its output
  stopifnot(identical(sub("_filtN_fwd.fastq.gz$", "", basename(fnFs.filtN)), sub("_cutadapt_fwd.fastq.gz$", "", basename(fnFs.cut))),
            identical(sub("_filtN_rev.fastq.gz$", "", basename(fnRs.filtN)), sub("_cutadapt_rev.fastq.gz$", "", basename(fnRs.cut))))
  FWD.RC <- dada2:::rc(FWD)
  REV.RC <- dada2:::rc(REV)
  # Trim FWD and the reverse-complement of REV off of R1 (forward reads)
  R1.flags <- paste("-g", FWD, "-a", REV.RC) 
  # Trim REV and the reverse-complement of FWD off of R2 (reverse reads)
  R2.flags <- paste("-G", REV, "-A", FWD.RC) 
  
  # Run Cutadapt
  
  # clean up cutadapt command log file from previous attempts, if present
  if(file.exists(paste("./R/cutadapt_commands_",amplicon,".sh",sep=""))){
    file.remove(paste("./R/cutadapt_commands_",amplicon,".sh",sep=""))
  }
  
  for(i in seq_along(fnFs.cut)) {
    if(!file.exists(fnFs.cut[i])){
      
      args = c(R1.flags, 
               R2.flags, 
               "-n", 2, 
               "--minimum-length 100",
               "--cores 0",
               "--nextseq-trim=20",
               "-o", fnFs.cut[i],
               "-p", fnRs.cut[i], 
               fnFs.filtN[i], 
               fnRs.filtN[i])
      
      y <- paste("cutadapt",paste(args,collapse = " "),collapse = " ")
      sink(paste("./R/cutadapt_commands_",amplicon,".sh",sep=""),append = TRUE)
      cat(y,"\n")
      sink(NULL)
      
      system2("cutadapt", args = args)
    } else {next}
    
  }
  
}

# run_itsxpress() ####
# Isolate ITS region 

# Valid taxa_group arguments: 
# Alveolata,Bryophyta,Bacillariophyta,Amoebozoa,Euglenozoa,Fungi,Chlorophyta,Rhodophyta,Phaeophyceae,Marchantiophyta,Metazoa,Oomycota,Haptophyceae,Raphidophyceae, Rhizaria,Synurophyceae,Tracheophyta,Eustigmatophyceae,All

run_itsxpress <- function(directory="./data/raw/cutadapt", # where cutadapted reads live
                          itsregion="ITS1", # must be "ITS1" or "ITS2"
                          taxa_group="All",
                          nthreads=(parallel::detectCores()-1),
                          fwd_pattern="cutadapt_fwd.fastq.gz",
                          rev_pattern="cutadapt_rev.fastq.gz",
                          itsxpress.path="/home/gzahn/.local/bin/itsxpress", #path to executable
                          fwd.only=TRUE){
  
  # my paths, for easy reference:
  # itsxpress.path="/home/gzahn/.local/bin/itsxpress"
  # itsxpress.path="/uufs/chpc.utah.edu/common/home/u6033249/.local/bin/itsxpress"
  
  # find the "cutadapted" files
  fwds <- list.files(directory,pattern = fwd_pattern,full.names = TRUE)
  revs <- list.files(directory,pattern = rev_pattern,full.names = TRUE)

  
run7 <-
  run7 %>%
  filter(amplicon == "ITS")
file.size(fnFs.cut)
  
    fwds <- fwds[fwds %in% fnFs.cut]
    revs <- revs[revs %in% fnRs.cut]

    
    
  # build names for outfiles
  outs_fwd <- paste0(tools::file_path_sans_ext(fwds) %>% 
                   tools::file_path_sans_ext(), 
                 "_ITSxpress.fastq.gz")
  outs_rev <- paste0(tools::file_path_sans_ext(revs) %>% 
                     tools::file_path_sans_ext(), 
                   "_ITSxpress.fastq.gz")
  
  its_dir <- directory %>% str_replace('cutadapt','ITSx')

  if(!dir.exists(its_dir)){dir.create(its_dir)}
  
  outs_fwd <- file.path(its_dir,basename(outs_fwd))
  outs_rev <- file.path(its_dir,basename(outs_rev))
  file.exists(outs_fwd)
  # build the ITSxpress command and run it on each file in turn

  if(fwd.only){
    for(i in 1:length(fwds)){
      itsxpress <- paste0(itsxpress.path,
                          " --fastq ",fwds[i],
                          " --outfile ",outs_fwd[i],
                          " --region ",itsregion,
                          " --taxa ",taxa_group,
                          " --threads ",nthreads,
                          " --log ",outs_fwd[i],".log",
                          " --single_end")
      # write commands to file
      sink("./R/itsxpress_commands_run6.sh",append = TRUE)
      cat(itsxpress,"\n")
      sink(NULL)

      cat(outs_fwd[i])
      # if(!file.exists(outs_fwd[i])){
      #   system(command = itsxpress)
      # }
    }
  }

  if(!fwd.only){
    for(i in 1:length(fwds)){
      itsxpress <- paste0(itsxpress.path,
                          " --fastq ",fwds[i],
                          " --fastq2 ",revs[i],
                          " --outfile ",outs_fwd[i],
                          " --outfile2 ",outs_rev[i],
                          " --region ",itsregion,
                          " --taxa ",taxa_group,
                          " --threads ",nthreads,
                          " --log ",outs_fwd[i],".log"
      )
      system(command = itsxpress)
    }
  }
    
    
}



# build_asv_table() ####
# function to run dada2 pipeline on trimmed amplicon reads
# error profiling and correction should be done by sequencing run
# this function will run dada2 on files from a single sequencing run, given a metadata sheet that has samples from multiple runs

build_asv_table <- function(metadata, # metadata object for multi-seq-run samples; must contain "run" column and fwd/rev filepath columns
                            run.id.colname = "run_id", # name of column in metadata indicating which sequencing run a sample comes from
                            run.id, # the run ID to perform function on, from the run.id.colname column. Enter as a character, e.g., "1"
                            amplicon.colname = "amplicon", # column name that contains the amplicon info for each sample
                            amplicon = "SSU", # which amplicon from the run are you processing (ITS, SSU, LSU, etc)?
                            sampleid.colname = "library_id", # column name in metadata containing unique sample identifier
                            fwd.fp.colname = "fwd_filepath", # name of column in metadata indicating fwd filepath to trimmed data (e.g., cutadapt)
                            rev.fp.colname = "rev_filepath", # name of column in metadata indicating rev filepath to trimmed data (e.g., cutadapt)
                            fwd.pattern = "_R1_", # pattern in filepath column indicating fwd reads (to be safe)
                            rev.pattern = "_R2_", # pattern in filepath column indicating rev reads (to be safe),
                            maxEE = c(2,2), # max expected errors for filtration step of dada2 (for single-end cases like ITS, will default to maxEE=2)
                            trim.right = NA, # amount to trim off of 3' end after quality truncation
                            truncQ = 2, # special value denoting "end of good quality sequence"
                            rm.phix = TRUE, # remove phiX sequences?
                            compress = TRUE, # gzip compression of output?
                            multithread = (parallel::detectCores() -1), # how many cores to use? Set to FALSE on windows
                            single.end = TRUE, # use only forward reads and skip rev reads and merging (e.g., for ITS data)?
                            filtered.dir = "filtered", # name of output directory for all QC filtered reads. will be created if not extant. subdirectory of trimmed filepath
                            asv.table.dir = "./ASV_Tables", # path to directory where final ASV table will be saved
                            control.col = "treatment", # col containing negative control designation
                            control.indicator = "negative_ctl", # string indicating neg control
                            decontam.controls = NULL, # sample IDs used as negatives by decontam (default: all rows matching control.indicator)
                            decontam.exclude = NULL, # sample IDs left out of decontam scoring altogether (e.g., environmental swabs)
                            decontam.threshold = 0.1, # decontam prevalence threshold
                            qc.out = "./output/QC_Stats.RDS", # where filterAndTrim read counts are saved
                            random.seed = 666){
  
  # tests
  stopifnot("data.frame" %in% class(metadata))
  if(is.null(metadata[[run.id.colname]])){stop("run.id.colname is empty or not found in metadata.")}
  if(class(run.id) != 'character'){stop("run.id must be a character vector of length 1.")}
  if(class(fwd.fp.colname) != 'character'){stop("fwd.fp.colname must be a character vector of length 1, matching the column name in metadata.")}
  if(single.end & class(rev.fp.colname) != 'character'){stop("rev.fp.colname must be a character vector of length 1, matching the column name in metadata.")}
  
  # parse options
  if(single.end){
    paired <- FALSE
    maxEE <- maxEE[1]
  } else {
    paired <- TRUE
    maxEE <- maxEE
  }
  set.seed(random.seed)

  # subset to sequencing run and only rows with file names
  metadata <- 
  metadata[as.character(metadata[[run.id.colname]]) == as.character(run.id) & 
             !is.na(metadata[[fwd.fp.colname]]) & metadata[[amplicon.colname]] == amplicon,]
  
  # parse filepaths and sample names
  fns <- metadata[[fwd.fp.colname]]
  if(paired){rns <- metadata[[rev.fp.colname]]}
  
  sample_names <- metadata[[sampleid.colname]]
  names(fns) <- sample_names
  if(paired){names(rns) <- sample_names}
  
  filtered_paths <- file.path(dirname(fns),filtered.dir)
  
  filts_f <- file.path(filtered_paths,paste0(sample_names,"_filtered_fwd.fastq.gz"))
  names(filts_f) <- sample_names
  if(paired){
    filts_r <- file.path(filtered_paths,paste0(sample_names,"_filtered_rev.fastq.gz"))
    names(filts_r) <- sample_names
  }
  
  
  # create new directories as needed
  for(i in unique(filtered_paths)){
    if(!file_test("-d", i)){dir.create(i)}
  }
  
  
  fns %>% length; filts_f %>% length;rns %>% length; filts_r %>% length
  
  # FILTER AND TRIM ####
  # (re-enabled 2026-11-11: this step had been commented out and stale counts were read back from
  # ./output/QC_Stats.RDS)
  if(paired){
    out <- filterAndTrim(fns, filts_f, rns, filts_r,
                         maxN=0,
                         maxEE=maxEE,
                         truncQ=truncQ,
                         trimRight = ifelse(any(is.na(trim.right)),0,trim.right),
                         rm.phix=rm.phix,
                         compress=compress,
                         multithread=multithread)
  } else {
    out <- filterAndTrim(fns, filts_f,
                         maxN=0,
                         maxEE=maxEE[1],
                         truncQ=truncQ,
                         trimRight = ifelse(any(is.na(trim.right)),0,trim.right[1]),
                         rm.phix=rm.phix,
                         compress=compress,
                         multithread=multithread)
  }
  # rows of `out` follow the input files, which are named by sample
  stopifnot(identical(sub("_cutadapt_fwd.fastq.gz$", "", rownames(out)), sample_names))
  saveRDS(out, qc.out)

  # Keep samples whose filtered files exist (samples with no reads passing the filter get none),
  # BY NAME (bug fixed 2026-11-11). Metadata was previously reset to the first n rows of the global
  # `meta`, which shifted every row after the first dropped sample, so decontam used the wrong
  # samples as negative controls and the true controls were never removed.
  keep <- file.exists(filts_f)
  if(paired){keep <- keep & file.exists(filts_r)}
  if(any(!keep)){message("No reads passed filtering for: ", paste(sample_names[!keep], collapse = ", "))}
  filts_f <- filts_f[keep]
  if(paired){filts_r <- filts_r[keep]}
  sample_names <- sample_names[keep]
  metadata <- metadata[keep, ]
  stopifnot(identical(names(filts_f), sample_names), identical(as.character(metadata[[sampleid.colname]]), sample_names))

  
  # learn errors
  errF <- learnErrors(filts_f, multithread=ifelse(multithread>1,TRUE,FALSE),
                      MAX_CONSIST = 10,verbose = 1,
                      randomize = TRUE) # set multithread = FALSE on Windows
  errF_out <- paste0(amplicon,"_err_Fwd.RDS")
  if(!dir.exists(asv.table.dir)){dir.create(asv.table.dir)}
  saveRDS(errF,file.path(asv.table.dir,errF_out))

  if(paired){
  errR <- learnErrors(filts_r, multithread=ifelse(multithread>1,TRUE,FALSE),
                      MAX_CONSIST = 10,verbose = 1,
                      randomize = TRUE) # set multithread = FALSE on Windows
  errR_out <- paste0(amplicon,"_err_Rev.RDS")
  saveRDS(errR,file.path(asv.table.dir,errR_out))
  }

  # dereplication
  
  derepF <- derepFastq(filts_f, verbose=TRUE)
  saveRDS(derepF,file.path(asv.table.dir,paste0(amplicon,"_derep_Fwd.RDS")))
  if(paired){
    derepR <- derepFastq(filts_r, verbose=TRUE)
    saveRDS(derepR,file.path(asv.table.dir,paste0(amplicon,"_derep_Rev.RDS")))
    }
  
  # SAMPLE INFERRENCE ####
  dadaFs <- dada(derepF, err=errF, multithread=ifelse(multithread>1,TRUE,FALSE), 
                 selfConsist = FALSE, verbose=TRUE, pool = "pseudo") # set multithread = FALSE on Windows
  saveRDS(dadaFs,file.path(asv.table.dir,paste0(amplicon,"_dada_Fwd.RDS")))
  
  if(paired){
    dadaRs <- dada(derepR, err=errR, multithread=ifelse(multithread>1,TRUE,FALSE), 
                   selfConsist = FALSE, verbose=TRUE, pool = "pseudo") # set multithread = FALSE on Windows
    saveRDS(dadaRs,file.path(asv.table.dir,paste0(amplicon,"_dada_Rev.RDS")))
  }

    
  # MERGE FWD and REV READS ####
  if(paired){
    mergers <- mergePairs(dadaFs, filts_f, dadaRs, filts_r, verbose=FALSE)
  } 
    
  # MAKE SEQUENCE TABLE ####
  if(paired){
    seqtab <- makeSequenceTable(mergers)
  } else {
    seqtab <- makeSequenceTable(dadaFs)
    }
  
  
  # REMOVE CHIMERAS ####
  seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus", multithread=ifelse(multithread>1,TRUE,FALSE), verbose=TRUE)
  stopifnot(identical(rownames(seqtab.nochim), sample_names))
  saveRDS(seqtab.nochim, file.path(asv.table.dir, paste0(amplicon, "_seqtab_nochim.RDS")))
  # TRACK READS ####
  # every column indexed by sample name (out still holds all input files, including dropped ones)
  getN <- function(x) sum(getUniques(x))
  out_kept <- out[keep, , drop = FALSE]
  if(nrow(out_kept) > 1){
    if(paired){
      track <- cbind(out_kept, sapply(dadaFs, getN)[sample_names], sapply(dadaRs, getN)[sample_names],
                     sapply(mergers, getN)[sample_names], rowSums(seqtab.nochim)[sample_names])
      colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
      rownames(track) <- sample_names
    } else {
      track <- cbind(out_kept, sapply(dadaFs, getN)[sample_names], rowSums(seqtab.nochim)[sample_names])
      colnames(track) <- c("input", "filtered", "denoisedF", "nonchim")
      rownames(track) <- sample_names
    }
    
    # make name for read tracking output
    track.out <- paste0(asv.table.dir,"/",amplicon,"_trackreads.RDS")
    # export tracking results
    saveRDS(track,track.out)
    
  } else {
    warning("Warning: Only one sample is present in the seq table. Sequence stat tracking disabled. Something is very wrong.")
  }
    
  
  
  
  # REMOVE CONTAMINANTS ####
  
  # Controls are matched to sequence-table rows BY NAME (bug fixed 2026-11-11; see above).
  # decontam.controls: sample IDs used as negatives. decontam.exclude: samples left out of the scoring
  # altogether (e.g., environmental swabs, which pick up sample material). All control samples stay in
  # the saved table so they can be reported; downstream scripts drop them (R/05). Scores are saved.
  stopifnot(identical(rownames(seqtab.nochim), sample_names))
  if(is.null(decontam.controls)){
    decontam.controls <- as.character(metadata[[sampleid.colname]][metadata[[control.col]] %in% control.indicator])
  }
  no_reads <- setdiff(decontam.controls, rownames(seqtab.nochim))
  if(length(no_reads)){message("Negative controls with no reads after filtering (not used): ", paste(no_reads, collapse = ", "))}
  scored <- !(rownames(seqtab.nochim) %in% decontam.exclude)
  st <- seqtab.nochim[scored, , drop = FALSE]
  neg <- rownames(st) %in% decontam.controls
  if(!any(neg) || sum(st[neg, ]) == 0){stop("No negative controls with reads; decontam not run.")}
  contams <- decontam::isContaminant(st, neg = neg, method = "prevalence", threshold = decontam.threshold)
  stopifnot(identical(rownames(contams), colnames(seqtab.nochim)))
  saveRDS(list(scores = contams, negatives = rownames(st)[neg], excluded = intersect(decontam.exclude, rownames(seqtab.nochim)),
               threshold = decontam.threshold),
          file.path(asv.table.dir, paste0(amplicon, "_decontam.RDS")))
  seqtab.nochim <- seqtab.nochim[, !(contams$contaminant %in% TRUE), drop = FALSE]
  message(sum(contams$contaminant %in% TRUE), " contaminant ASVs removed (decontam prevalence, threshold ", decontam.threshold,
          "; negatives: ", paste(rownames(st)[neg], collapse = ", "), "; excluded from scoring: ",
          paste(intersect(decontam.exclude, sample_names), collapse = ", "), ")")
  
  # make output name for ASV table
  asv_out <- paste0(asv.table.dir,"/",amplicon,"_ASV_Table.RDS")
  
  saveRDS(seqtab.nochim,asv_out)

}



# assign_taxonomy_to_asv_table()
# function to assign taxonomy to an asv table from the dada2 pipeline
# inputs: asv table | path-to-database | 

assign_taxonomy_to_asv_table <- function(asv.table, # asv table object name
                                         tax.database, # path to taxonomic database (fasta)
                                         multithread=(parallel::detectCores()-1), # set to FALSE on Windows
                                         random.seed=666,
                                         try.rc = TRUE, # attempt revComplement assignments as well? (doubles time)
                                         min.boot=50 # bootstrap of 50% recommended for seqs shorter than 250nt
                                         ){
  x <- assignTaxonomy(seqs = asv.table,
                      refFasta = tax.database,
                      minBoot = min.boot,
                      tryRC = try.rc,
                      outputBootstraps = FALSE,
                      multithread = multithread,
                      verbose = FALSE)
  
  return(x)
  
}


# find_gps_dists() ####
# given two data.frames (x,y) of lat/lon points, finds the distance from each point 
# in x to each point in y. By default, returns the distance to only the closest point in y
# good for finding nearest points
find_gps_dists <- 
  function(points1,points2,min.only=TRUE){
    
    # tests
    stopifnot(any(class(points1) == "data.frame"))
    stopifnot(any(class(points2) == "data.frame"))
    
    if(ncol(points1) != 2 | ncol(points2) != 2){
      stop("data frames must have 2 columns only")
    }
    
    if(!apply(points1,2,class) %>% unique() %in% c("numeric","integer")){
      stop("columns must be numeric; col1=longitude,col2=latitude")
    }
    
    if(!apply(points2,2,class) %>% unique() %in% c("numeric","integer")){
      stop("columns must be numeric; col1=longitude,col2=latitude")
    }
    
    # actual function
    mylist <- list()
    for(i in 1:nrow(points1)){
      mylist[[i]] <- points1[i,] %>% unlist
    }
    
    distances <- list()
    for(i in 1:nrow(points2)){
      
      mydistfunction <- function(x){geosphere::distHaversine(x,points2[i,])}
      colname <- paste0("dist_to_",i)
      distances[[colname]] <- map_dbl(mylist, mydistfunction)
    }
    
    x <- as.data.frame(distances)
    mins <- apply(x,1,min)
    
    if(min.only){
      return(mins)
    } else {
      return(x)
    }
    
  }


# auto_permanova() ####
auto_permanova <- function(physeq,
                            data,
                            pred.cols,
                            strata.col,
                            mod.type = "additive"){
  
  ra_comm <- 
    physeq %>% 
    transform_sample_counts(ra) %>% 
    otu_table() %>% 
    as.matrix()
  
  cc <- data %>% 
    dplyr::select(all_of(c(pred.cols,strata.col))) %>% 
    complete.cases()
  
  df <- data[cc,]

  if(mod.type == "additive"){
    mod.formula <- as.formula(paste0("ra_comm[cc,]","~",paste(pred.cols,collapse=" + ")))
  }
  
  if(mod.type == "interactive"){
    mod.formula <- as.formula(paste0("ra_comm[cc,]","~",paste(pred.cols,collapse=" * ")))
  }
  
  
  # run simple permanova
  if(!is.na(strata.col)){
    mod <- 
      adonis2(data = df,
              formula = mod.formula,
              strata = df[[strata.col]])
  } else {
    mod <- 
      adonis2(data = df,
              formula = mod.formula)
  }
  
  
 return(mod) 
}


# clean_ps_taxonomy() ####
# get rid of the annoying "k__" stuff at the beginning of taxonomy assignments for each tax level
# these are usually only an issue with fungal assignments (e.g., UNITE format)


clean_ps_taxonomy <- function(physeq,
                              n.ranks=7 # number of taxonomic ranks in physeq object
                              ){
  
  # get rank names
  ranks <- rank_names(physeq)
  prefix <- str_sub(ranks,end=1) %>% str_to_lower() %>% paste0("__")
  
  x <- tax_table(physeq)@.Data
  
  for(i in seq_along(ranks)){
    x[,i] <- x[,i] %>% str_remove(prefix[i]) %>% str_remove("\\(([^)]*)\\)")
  }
  
  out <- phyloseq(otu_table(physeq,taxa_are_rows = FALSE),
                  tax_table(x),
                  sample_data(physeq))
  
  return(out)
}


# simplify_fungal_guilds() ####
# extract major guild groupings
# needs a data.frame with a "Guild" column that contains the results from FunGuild assignment
# will return the data.frame with a new column "major_guild"
simplify_fungal_guilds <- 
  function(x){
    x %>% 
      mutate(major_guild = case_when(grepl("Orchid Mycorrhizal",Guild,ignore.case = TRUE) ~ "Orchid Mycorrhizal",
                                     grepl("Ectomycorrhizal",Guild,ignore.case = TRUE) ~ "Ectomycorrhizal",
                                     grepl("ericoid",Guild,ignore.case = TRUE) ~ "Ericoid mycorrhizal",
                                     grepl("arbuscular",Guild,ignore.case=TRUE) ~ "Arbuscular mycorrhizal",
                                     grepl("Plant Pathogen",Guild,ignore.case=TRUE) &
                                       !grepl("mycorrhizal",Guild,ignore.case=TRUE) ~ "Plant pathogen",
                                     grepl("Animal Pathogen",Guild,ignore.case=TRUE) &
                                       !grepl("mycorrhizal",Guild,ignore.case=TRUE) ~ "Animal pathogen",
                                     grepl("Saprotroph",Guild,ignore.case=TRUE) &
                                       !grepl("mycorrhizal",Guild,ignore.case=TRUE) &
                                       !grepl("pathogen",Guild,ignore.case=TRUE) ~ "Saprotroph",
                                     grepl("lichenized",Guild,ignore.case=TRUE) &
                                       !grepl("mycorrhizal",Guild,ignore.case=TRUE) ~ "Lichenized",
                                     grepl("Animal Parasite",Guild,ignore.case = TRUE) &
                                       !grepl("mycorrhizal",Guild,ignore.case=TRUE) ~ "Animal Parasite",
                                     grepl("Algal Parasite|Plant Parasite",Guild,ignore.case = TRUE) &
                                       !grepl("mycorrhizal",Guild,ignore.case=TRUE) ~ "Plant Parasite",
                                     grepl("Animal Symbiotroph",Guild,ignore.case = TRUE) &
                                       !grepl("mycorrhizal",Guild,ignore.case=TRUE) ~ "Animal Symbiotroph"
      ))
  }

# googlemap_json_to_string()
# convert json google map styling to api string
googlemap_json_to_string <- 
  function (style_list) 
  {
    style_string <- ""
    for (i in 1:length(style_list)) {
      if ("featureType" %in% names(style_list[[i]])) {
        style_string <- paste0(style_string, "feature:", 
                               style_list[[i]]$featureType, "|")
      }
      if ("elementType" %in% names(style_list[[i]])) {
        style_string <- paste0(style_string, "element:", 
                               style_list[[i]]$elementType, "|")
      }
      elements <- style_list[[i]]$stylers
      a <- lapply(elements, function(x) paste0(names(x), ":", 
                                               x)) %>% unlist() %>% paste0(collapse = "|")
      style_string <- paste0(style_string, a)
      if (i < length(style_list)) {
        style_string <- paste0(style_string, "&style=")
      }
    }
    style_string <- gsub("#", "0x", style_string)
    style_string <- gsub("[|]", "%7C", style_string)
    return(style_string)
  }

# load_bacterial_tree() ####
# Minimum-evolution tree (DECIPHER Treeline, TN93+F distances, midpoint-rooted) of every spore-pool ASV, built in R by R/06
# (DECIPHER RNA alignment + Treeline, 10 search rounds; built 2026-11-09 after the R/05 filter fix). The .nwk copy is
# the deposited version. The earlier NJ tree (9,741 ASVs, MAFFT web server) stays on disk as
# data/phylogeny/bacterial_ASV_tree.{nwk,rds} but is no longer used.
load_bacterial_tree <- function(path = "./data/phylogeny/bacterial_ASV_tree_ME.rds") {
  tree <- readRDS(path)
  stopifnot(ape::is.rooted(tree))
  tree
}

# unifrac_dist() ####
# UniFrac distances for a pools x ASVs count matrix via rbiom (taxa as rows internally).
# weighted = TRUE gives normalized weighted UniFrac (on proportions; the project's primary metric,
# decision 2026-11-02); FALSE gives unweighted UniFrac. The tree is pruned to the matrix's ASVs and
# the output follows the matrix's row order. Matches phyloseq::UniFrac() to ~1e-15.
unifrac_dist <- function(M, tree, weighted = TRUE, cpus = 2) {
  M <- M[, colSums(M) > 0, drop = FALSE]
  tr <- ape::keep.tip(tree, colnames(M))
  d <- as.matrix(rbiom::bdiv_distmat(t(M), bdiv = "unifrac", weighted = weighted, normalized = TRUE,
                                     tree = tr, cpus = cpus))
  stats::as.dist(d[rownames(M), rownames(M)])
}

# community_dist() ####
# Distance matrix for a phyloseq object. "bray" uses relative abundances;
# "jaccard" and "sorensen" use presence-absence; "wunifrac" / "uunifrac" are weighted (normalized)
# and unweighted UniFrac on the bacterial ASV tree (`tree`, default load_bacterial_tree()).
community_dist <- function(physeq, method = c("bray", "jaccard", "sorensen", "wunifrac", "uunifrac"), tree = NULL) {
  method <- match.arg(method)
  m <- as(otu_table(physeq), "matrix")
  if (taxa_are_rows(physeq)) m <- t(m)
  if (method %in% c("wunifrac", "uunifrac")) {
    if (is.null(tree)) tree <- load_bacterial_tree()
    return(unifrac_dist(m, tree, weighted = method == "wunifrac"))
  }
  if (method == "bray") {
    vegan::vegdist(m / rowSums(m), "bray")
  } else {
    vegan::vegdist((m > 0) * 1, ifelse(method == "jaccard", "jaccard", "bray"), binary = TRUE)
  }
}

# isolate_block_permanova() ####
# Pool-level PERMANOVA with isolate-block permutation (the project's primary inference; AGENTS.md).
# Predictors are isolate-level values (TraitAM traits, AMF phylogeny axes, host labels) repeated
# across replicate pools. The null shuffles predictor values among ISOLATES, so all pools of an
# isolate move together. Isolates of the same species are treated as independent replicates of a
# trait value (project decision, 2026-10-16).
# - dist:    distance object for the pools (rows in the order of `meta`)
# - meta:    pool metadata with an `isolate` column
# - term:    predictor(s) tested together (marginal test given everything else in the model)
# - covars:  predictors kept in the model AND shuffled together with `term` (e.g. the other traits,
#            so trait covariance is preserved under the null)
# - fixed:   predictors kept in the model but NOT shuffled (e.g. phylogeny axes as a covariate)
# - strata:  NULL, or a column (e.g. "family") within which isolates are shuffled; the strata factor
#            is also added to the model, so the test is within-group
# Numeric predictors are standardized; character/factor predictors are dummy-coded.
# Returns a one-row data.frame: pseudo-F, df, partial R2 (SS_term / SS_total) and permutation P.
isolate_block_permanova <- function(dist, meta, term, covars = character(0), fixed = character(0),
                                    strata = NULL, isolate_col = "isolate", nperm = 9999, seed = 666) {
  set.seed(seed)
  n <- nrow(meta)
  g <- gower_center(dist)
  ssfit <- function(X) sum(diag(qr.fitted(qr(X), g$G)))
  meta[[isolate_col]] <- as.character(meta[[isolate_col]])
  shuffle_vars <- c(term, covars)
  iso <- meta[!duplicated(meta[[isolate_col]]), c(isolate_col, shuffle_vars, strata), drop = FALSE]
  L <- if (is.null(strata)) matrix(nrow = n, ncol = 0) else
    model.matrix(~ factor(as.character(meta[[strata]])))[, -1, drop = FALSE]
  Fx <- if (length(fixed)) do.call(cbind, lapply(fixed, function(v) code_predictor(meta[[v]]))) else matrix(nrow = n, ncol = 0)
  stat <- function(iso_perm) {
    m <- iso_perm[match(meta[[isolate_col]], iso_perm[[isolate_col]]), , drop = FALSE]
    Tm <- do.call(cbind, lapply(term, function(v) code_predictor(m[[v]])))
    Zm <- if (length(covars)) do.call(cbind, lapply(covars, function(v) code_predictor(m[[v]]))) else matrix(nrow = n, ncol = 0)
    full <- cbind(1, L, Fx, Zm, Tm)
    red <- cbind(1, L, Fx, Zm)
    ff <- ssfit(full); fr <- ssfit(red)
    dfT <- qr(full)$rank - qr(red)$rank
    dfR <- n - qr(full)$rank
    c(F = ((ff - fr) / dfT) / ((g$SST - ff) / dfR), R2 = (ff - fr) / g$SST, dfT = dfT, dfR = dfR)
  }
  s0 <- stat(iso)
  grp <- if (is.null(strata)) rep(1, nrow(iso)) else as.character(iso[[strata]])
  null_F <- replicate(nperm, {
    idx <- seq_len(nrow(iso))
    for (gk in unique(grp)) {
      w <- which(grp == gk)
      if (length(w) > 1) idx[w] <- w[sample.int(length(w))]
    }
    p <- iso
    p[, shuffle_vars] <- iso[idx, shuffle_vars]
    stat(p)[["F"]]
  })
  data.frame(term = paste(term, collapse = "+"), covariates = paste(covars, collapse = "+"),
             fixed = paste(fixed, collapse = "+"), strata = ifelse(is.null(strata), "none", strata),
             df_term = s0[["dfT"]], df_resid = s0[["dfR"]], F = s0[["F"]], partial_R2 = s0[["R2"]],
             P = (sum(null_F >= s0[["F"]] - 1e-12) + 1) / (nperm + 1), n_pools = n, nperm = nperm)
}

# code_predictor() ####
# standardize a numeric predictor (constant -> zeros); dummy-code a character/factor predictor
code_predictor <- function(x) {
  if (is.character(x) || is.factor(x)) return(model.matrix(~ factor(as.character(x)))[, -1, drop = FALSE])
  x <- as.numeric(x)
  if (sd(x) > 0) scale(x) else matrix(0, length(x), 1)
}

# gower_center() ####
# Gower-centred inner-product matrix of a distance object (McArdle & Anderson 2001)
gower_center <- function(dist) {
  D2 <- as.matrix(dist)^2
  n <- nrow(D2)
  C <- diag(n) - 1 / n
  G <- -0.5 * C %*% D2 %*% C
  list(G = G, SST = sum(diag(G)), n = n)
}

# adjusted_r2() ####
# adjusted R2 of a (distance-based) model: X is the predictor matrix (no intercept), g from gower_center()
adjusted_r2 <- function(X, g) {
  Z <- cbind(1, X)
  q <- qr(Z)
  ss <- sum(diag(qr.fitted(q, g$G)))
  p <- q$rank - 1
  1 - (1 - ss / g$SST) * (g$n - 1) / (g$n - p - 1)
}

# derive_compartments() ####
# Locked compartment definitions (AGENTS.md), applied within each isolate:
#   endosporic <- sterile_taxa minus soil_taxa
#   episporic  <- (unsterile_taxa minus soil_taxa) minus endosporic
# - otu:        pools x ASVs count matrix
# - isolate:    isolate label per pool
# - treatment:  "sterile"/"unsterile" per pool (shuffled for the label-swap null)
# - soil_taxa:  named list (by isolate) of ASVs with > 1 read in the matched bulk soil
# - min_reads:  ASVs with fewer total reads in a compartment are dropped
# Returns list(endo, ecto) count matrices (empty pools removed) and the ASV classification.
derive_compartments <- function(otu, isolate, treatment, soil_taxa, min_reads = 100, classify = TRUE) {
  endo <- ecto <- matrix(0, nrow(otu), ncol(otu), dimnames = dimnames(otu))
  cls <- list()
  for (i in unique(isolate)) {
    r <- which(isolate == i)
    st <- colSums(otu[r[treatment[r] == "sterile"], , drop = FALSE]) > 0
    un <- colSums(otu[r[treatment[r] == "unsterile"], , drop = FALSE]) > 0
    soil <- colnames(otu) %in% soil_taxa[[i]]
    is_endo <- st & !soil
    is_ecto <- un & !soil & !is_endo
    rs <- r[treatment[r] == "sterile"]; ru <- r[treatment[r] == "unsterile"]
    endo[rs, is_endo] <- otu[rs, is_endo]
    ecto[ru, is_ecto] <- otu[ru, is_ecto]
    if (classify) {
      present <- st | un
      cls[[i]] <- data.frame(isolate = i, asv = colnames(otu)[present], soil_taxon = soil[present],
                             in_sterile = st[present], in_unsterile = un[present],
                             compartment = ifelse(soil[present], "soil", ifelse(st[present], "endosporic", "episporic")))
    }
  }
  tidy <- function(m, rows) {
    m <- m[rows, , drop = FALSE]
    m <- m[rowSums(m) > 0, , drop = FALSE]
    m <- m[, colSums(m) >= min_reads, drop = FALSE]
    m[rowSums(m) > 0, , drop = FALSE]
  }
  list(endo = tidy(endo, treatment == "sterile"), ecto = tidy(ecto, treatment == "unsterile"),
       classification = if (classify) do.call(rbind, cls) else NULL)
}

# soil_taxa_by_isolate() ####
# ASVs with > 1 read in each isolate's matched bulk-soil sample(s); empty for isolates without soil
soil_taxa_by_isolate <- function(invam, isolates) {
  soil_otu <- as(otu_table(invam), "matrix")
  if (taxa_are_rows(invam)) soil_otu <- t(soil_otu)
  soil_iso <- as.character(invam@sam_data$isolate)
  sapply(unique(isolates), function(i) {
    if (!any(soil_iso == i)) return(character(0))
    s <- colSums(soil_otu[soil_iso == i, , drop = FALSE])
    names(s)[s > 1]
  }, simplify = FALSE)
}

# partition_fractions() ####
# Variance partition of composition (adjusted R2 of distance-based models) for pools with
# metadata `m` (from pool_metadata(ps, amf_tree)) and Gower-centred distances `g` (gower_center()).
#   P = AMF phylogeny axes, T = the four TraitAM traits, S = species, I = isolate (I nests S nests P, T)
# Used by R/09 (point estimates), R/10b (bootstrap CIs) and R/08b (with substrate added).
partition_fractions <- function(g, m) {
  z <- function(cols) do.call(cbind, lapply(cols, function(v) code_predictor(m[[v]])))
  X <- list(P = z(phylo_cols), T = z(trait_cols), O = z(other_trait_cols), H = z("orn_high"),
            S = code_predictor(m$g_spp), I = code_predictor(m$isolate))
  a <- function(...) adjusted_r2(cbind(...), g)
  aP <- a(X$P); aT <- a(X$T); aPT <- a(X$P, X$T); aS <- a(X$S); aI <- a(X$I)
  no_inv <- setdiff(other_trait_cols, "trait_investment_mean")
  aPOH <- a(X$P, X$O, X$H); aPO <- a(X$P, X$O)
  aPH_all <- a(X$P, X$H, X$O)
  aPH_noinv <- a(X$P, X$H, z(no_inv))
  c(traits_unique = aPT - aP, phylogeny_unique = aPT - aT, shared_phylogeny_traits = aP + aT - aPT,
    species_beyond_phylogeny_traits = aS - aPT, isolate_within_species = aI - aS, identity_total = aI,
    traits_total = aT, phylogeny_total = aP,
    heavy_ornamentation_unique = aPOH - aPO, wall_investment_unique = aPH_all - aPH_noinv)
}

# partial_r2_term() ####
# Partial R2 (SS_term / SS_total) of `term` given covars, fixed and strata: the effect size reported
# by isolate_block_permanova(), without the permutation test (for bootstrapping).
partial_r2_term <- function(g, m, term, covars = character(0), fixed = character(0), strata = NULL) {
  z <- function(cols) if (length(cols)) do.call(cbind, lapply(cols, function(v) code_predictor(m[[v]]))) else matrix(nrow = nrow(m), ncol = 0)
  Tm <- z(term)
  if (all(Tm == 0)) return(NA_real_)   # term has no variation in this sample
  L <- if (is.null(strata)) matrix(nrow = nrow(m), ncol = 0) else model.matrix(~ factor(as.character(m[[strata]])))[, -1, drop = FALSE]
  ssfit <- function(X) sum(diag(qr.fitted(qr(X), g$G)))
  red <- cbind(1, L, z(fixed), z(covars))
  (ssfit(cbind(red, Tm)) - ssfit(red)) / g$SST
}

# leave-one-isolate-out jackknife CIs ####
# Effect-size confidence intervals (decision 2026-11-03: report effect sizes with 95% CIs throughout).
# Each isolate is left out in turn (all of its pools); the statistic is recomputed on the rest.
# SE = sqrt((k - 1) / k * sum((theta_i - mean(theta_i))^2)); CI = estimate +/- t(0.975, k - 1) * SE;
# jackknife bias = (k - 1) * (mean(theta_i) - estimate), reported alongside, not subtracted.
# (A with-replacement cluster bootstrap was tried first and rejected: an isolate drawn twice enters as
# two isolates with identical communities, which biases the nested isolate/species fractions so badly
# that intervals excluded their own estimates.)
# Distances are not recomputed: rows/columns of the full distance matrix are indexed (gower_subset()).
jack_rows <- function(meta_isolates) {
  u <- sort(unique(as.character(meta_isolates)))
  setNames(lapply(u, function(i) which(meta_isolates != i)), u)
}
jack_summary <- function(estimate, reps) {
  # estimate: named vector (or scalar); reps: k x length(estimate) matrix (or vector) of leave-one-out values
  reps <- as.matrix(reps); if (ncol(reps) != length(estimate)) reps <- t(reps)
  k <- colSums(is.finite(reps))
  mu <- colMeans(reps, na.rm = TRUE)
  se <- sqrt((k - 1) / k * colSums(sweep(reps, 2, mu)^2, na.rm = TRUE))
  tq <- qt(0.975, pmax(k - 1, 1))
  tibble::tibble(jack_se = unname(se), ci_low = unname(estimate - tq * se), ci_high = unname(estimate + tq * se),
                 jack_bias = unname((k - 1) * (mu - estimate)), n_jack = unname(k))
}
gower_subset <- function(D, idx) {
  # Gower-centred matrix for a row subset of a full distance matrix D (matrix form)
  gower_center(stats::as.dist(D[idx, idx, drop = FALSE]))
}

# soil_taxa_for_rule() ####
# Soil-taxa list under a soil rule (decision 2026-11-03):
#   "paired" (primary): soil_taxa_by_isolate(), the isolate's matched bulk soil.
#   "any" (supplementary only): ASVs with > 1 read in at least one INVAM bulk-soil sample, applied to
#     every isolate (including the two with failed soil libraries). NEON soils are never used.
soil_taxa_for_rule <- function(invam, isolates, rule = c("paired", "any")) {
  rule <- match.arg(rule)
  if (rule == "paired") return(soil_taxa_by_isolate(invam, isolates))
  so <- as(otu_table(invam), "matrix")
  if (taxa_are_rows(invam)) so <- t(so)
  any_taxa <- colnames(so)[colSums(so > 1) > 0]
  sapply(unique(isolates), function(i) any_taxa, simplify = FALSE)
}

# soil_rule_arg() ####
# Reads --soil_rule=paired|any from the Rscript command line (default "paired") and returns the rule
# and the matching locations: compartment objects and statistics. The paired rule uses the standard
# locations; the supplementary any-soil rule writes under .../supplement/any_soil/. See run_pipeline.sh.
soil_rule_arg <- function() {
  a <- grep("^--soil_rule=", commandArgs(trailingOnly = TRUE), value = TRUE)
  rule <- if (length(a)) sub("^--soil_rule=", "", a[1]) else "paired"
  stopifnot(rule %in% c("paired", "any"))
  paths <- if (rule == "paired") list(comp = "./data/physeq/compartments", stats = "./output/stats") else
    list(comp = "./data/physeq/compartments/supplement/any_soil", stats = "./output/stats/supplement/any_soil")
  dir.create(paths$comp, showWarnings = FALSE, recursive = TRUE)
  dir.create(paths$stats, showWarnings = FALSE, recursive = TRUE)
  c(list(rule = rule), paths)
}

# plotting ####
# theme_pub(): project figure theme (theme_bw; 14 pt bold axis titles; 12 pt bold axis text)
theme_pub <- function(base_size = 12) {
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      axis.title = ggplot2::element_text(face = "bold", size = 14),
      axis.text = ggplot2::element_text(face = "bold", size = 12),
      legend.title = ggplot2::element_text(face = "bold", size = 12),
      legend.text = ggplot2::element_text(size = 11),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold", size = 12)
    )
}
# scale helpers for the earthtone palette (pal$pal.earthtones, defined at the top of this file)
scale_color_earth <- function(...) ggplot2::scale_color_manual(values = pal$pal.earthtones, ...)
scale_fill_earth <- function(...) ggplot2::scale_fill_manual(values = pal$pal.earthtones, ...)

# otu_matrix() ####
# pools x taxa count matrix from a phyloseq object
otu_matrix <- function(physeq) {
  m <- as(otu_table(physeq), "matrix")
  if (taxa_are_rows(physeq)) m <- t(m)
  m
}

# pool_metadata() ####
# Sample data as a data.frame with the columns the analyses use: isolate (character), g_spp (AMF
# species label), genus_species (matches AMF tree tips), ornamentation codings, and (if a tree is
# given) AMF phylogeny PCoA axes 1-3 of cophenetic distances among the study species.
# Ornamentation codings: orn (height, um); orn_high (>= 2 um, the natural gap in observed values:
# 0, 0.75, 1 | 2, 2.5, 3.75, 5); orn_low (> 0 and <= 1 um); orn_any (> 0); orn_rank (rank among isolates).
pool_metadata <- function(physeq, tree = NULL, k = 3) {
  m <- microbiome::meta(physeq)
  m$isolate <- as.character(m$isolate)
  m$g_spp <- as.character(m$g_spp)
  m$family <- as.character(m$family)
  m$genus_species <- paste(m$genus, m$species, sep = "_")
  m$orn <- m$trait_orn_height_mean
  m$orn_high <- as.numeric(m$orn >= 2)
  m$orn_low <- as.numeric(m$orn > 0 & m$orn <= 1)
  m$orn_any <- as.numeric(m$orn > 0)
  r <- unique(m[, c("isolate", "orn")]); r$orn_rank <- rank(r$orn)
  m$orn_rank <- r$orn_rank[match(m$isolate, r$isolate)]
  if (!is.null(tree)) {
    pc <- ape::pcoa(stats::cophenetic(tree))
    ax <- as.data.frame(pc$vectors[, 1:k]); names(ax) <- paste0("phylo_PC", seq_len(k))
    ax$genus_species <- rownames(ax)
    m <- dplyr::left_join(m, ax, by = "genus_species")
    stopifnot(!anyNA(m$phylo_PC1))
    attr(m, "phylo_var_explained") <- sum(pc$values$Rel_corr_eig[seq_len(k)])
  }
  m
}
trait_cols <- c("trait_orn_height_mean", "trait_vol_mean", "trait_shape_median", "trait_investment_mean")
other_trait_cols <- c("trait_vol_mean", "trait_shape_median", "trait_investment_mean")
phylo_cols <- paste0("phylo_PC", 1:3)
