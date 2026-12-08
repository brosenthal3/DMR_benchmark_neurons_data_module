# install package if not already installed
packages <- c("data.table", "optparse")
for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}

# load packages
library(data.table)
library(optparse)

# --- FORMAT DATA FOR DIFFERENT TOOLS --- #
# Currently: metilene, HOME, MethyLasso, CyberDMR

# get arguments
opt <- parse_args(OptionParser(option_list = list(
  make_option("--output_dir", type = "character", help = "Output directory"),
  make_option("--name",       type = "character", help = "Output file name"),
  make_option("--input_dir",  type = "character", help = "Input directory containing raw data")
)))
input_dir <- opt$input_dir

# file paths to input data
raw_data_paths <- c(
    paste0(input_dir, "/ex1/allc_AM_E1_19.tsv"),
    paste0(input_dir, "/ex2/allc_AM_E2_19.tsv"),
    paste0(input_dir, "/vip1/allc_AM_V8_19.tsv"),
    paste0(input_dir, "/vip2/allc_AM_V9_19.tsv")
)
# for every sample, which condition it belongs to
conditions <- c("E", "E", "VIP", "VIP")

format_metilene <- function(raw_data, conditions) {
    print("Formatting raw data for Metilene...")

    # requires one file for all samples
    # for each sample, select chr, pos, m_proportion
    raw_data <- lapply(raw_data, function(x){x[, .(chr, pos, m_proportion)]})
    # rename m_proportion to the sample name
    for (i in seq_along(raw_data)) {
        setnames(raw_data[[i]], "m_proportion", paste0(conditions[i], "_", i %% 2 + 1))
    }
    # merge all samples by chr and pos
    merged_data <- Reduce(function(x, y) merge(x, y, by = c("chr", "pos"), all = TRUE), raw_data)
    merged_data[is.na(merged_data)] <- "-"  # replace NA with "-"

    # make output dir
    output_dir <- file.path(opt$output_dir, "metilene")
    dir.create(output_dir, showWarnings = TRUE, recursive = TRUE)
    # write to file
    fwrite(merged_data, paste0(output_dir, "/metilene_input.tsv"), sep = "\t", col.names = TRUE)

    print("Metilene formatting complete.\n")
}

format_home <- function(raw_data, conditions) {
    print("Formatting raw data for HOME...")
    # create output dir
    output_dir <- file.path(opt$output_dir, "home")
    dir.create(output_dir, showWarnings = TRUE, recursive = TRUE)

    for (i in seq_along(raw_data)){
        df <- raw_data[[i]]
        # type column => always CG
        df[, type := "CG"]
        # select needed columns in order
        df <- df[, .(chr, pos, strand, type, mc_count, total)]
        save_name <- paste0(output_dir, "/", conditions[i], "_", i %% 2 + 1, ".tsv")
        fwrite(df, save_name, sep = "\t", col.names = FALSE)
    }
    print("HOME formatting complete.\n")
}

format_methylasso <- function(raw_data, conditions) {
    print("Formatting raw data for MethyLasso...")
    # create output dir
    output_dir <- file.path(opt$output_dir, "methylasso")
    dir.create(output_dir, showWarnings = TRUE, recursive = TRUE)

    for (i in seq_along(raw_data)){
        df <- raw_data[[i]]

        # add columns needed for methylasso
        df[, m_percentage := m_proportion*100]
        df[, not_mc_count := total - mc_count]
        df[, cpg_end := pos + 1]

        # select needed columns in order
        df <- df[, .(chr, pos, cpg_end, m_percentage, mc_count, not_mc_count)]

        # save file (no header)
        save_name <- paste0(output_dir, "/", conditions[i], "_", i %% 2 + 1, ".tsv")
        fwrite(df, save_name, sep = "\t", col.names = FALSE)
    }
    print("MethyLasso formatting complete.\n")
}

format_cyberdmr <- function(raw_data, conditions) {
    print("Formatting raw data for CyberDMR...")
    # create output dir
    output_dir <- file.path(opt$output_dir, "cyberdmr")
    dir.create(output_dir, showWarnings = TRUE, recursive = TRUE)

    for (i in seq_along(raw_data)){
        df <- raw_data[[i]]
        # select needed columns in order
        df <- df[, .(chr, pos, m_proportion, total)]

        # save file (no header)
        save_name <- paste0(output_dir, "/", conditions[i], "_", i %% 2 + 1, ".tsv")
        fwrite(df, save_name, sep = "\t", col.names = FALSE)
    }
    print("CyberDMR formatting complete.\n")
}

format_all <- function(raw_data_paths, conditions) {
    print("Formatting raw data for all tools...")
    # load all files into one vector
    raw_data <- lapply(raw_data_paths, fread)
    # compute m_proportion for each sample (mc_count / total)
    for (i in seq_along(raw_data)) {
        raw_data[[i]][, m_proportion := mc_count / total]
    }
    # filter any non CG context (keep CGA, CGC, CGG, CGT)
    raw_data <- lapply(raw_data, function(x){x[mc_class %in% c("CGA", "CGC", "CGG", "CGT", "CGN")]})

    # apply formatting functions for each tool
    format_metilene(raw_data, conditions)
    format_home(raw_data, conditions)
    format_methylasso(raw_data, conditions)
    format_cyberdmr(raw_data, conditions)
}

# check if data_processed contains folders for all tools
if (!all(dir.exists(file.path("data_processed", c("metilene", "home", "methylasso", "cyberdmr"))))) {
  format_all(raw_data_paths, conditions)
} else {
  print("All expected files already exist in data_processed, skipping formatting.")
}

# tarfile <- file.path(opt$output_dir)
# tar(tarfile, "data_processed", compression = "gzip")
# print(paste("Processed data saved to", tarfile))
