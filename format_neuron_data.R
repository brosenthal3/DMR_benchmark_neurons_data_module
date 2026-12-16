# install package if not already installed
packages <- c("data.table", "argparse")
for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}

# load packages
library(data.table)
library(argparse)

# --- FORMAT DATA FOR DIFFERENT TOOLS --- #
# Currently: metilene, HOME, MethyLasso, CyberDMR

# get arguments

parser <- ArgumentParser(description = "Benchmarking entrypoint")

parser$add_argument(
  "--output_dir", "-o",
  dest = "output_dir", type = "character",
  help = "output directory where files will be saved",
  default = getwd(), required = TRUE
)
parser$add_argument(
  "--name", "-n",
  dest = "name", type = "character",
  help = "name of the module",
  required = TRUE
)
parser$add_argument(
    "--output", 
    action = "append", 
    default = character(0),
    help = "key=path, repeatable (e.g. data.neurons=/path/file)"
)
parser$add_argument(
    "--negative_control",
    default = FALSE,
    type = "logical",
    help = "Whether to mix up the labels of the conditions for negative control (default: FALSE)"
)

# get arguments
args <- parser$parse_args()
name <- args$name

# parse output arguments into a named list
kv <- strsplit(unlist(args$output), "=", fixed = TRUE)
outputs <- setNames(
  vapply(kv, function(x) paste(x[-1], collapse = "="), character(1)),  # keeps any "=" in the path
  vapply(kv, `[`, character(1), 1)
)

neurons_path  <- outputs[["data"]]
output_dir <- sub(".tar.gz$", "", neurons_path)  # remove .tar.gz

# Hard code location of raw data based on how omnibenchmark stores the module code...
input_dir <- file.path("../../../../", "data_raw")

print(paste("Input directory:", input_dir))
print(paste("Output directory:", output_dir))
print(paste("Name:", name))

# file paths to input data
raw_data_paths <- c(
    paste0(input_dir, "/ex1/allc_AM_E1_19.tsv"),
    paste0(input_dir, "/ex2/allc_AM_E2_19.tsv"),
    paste0(input_dir, "/vip1/allc_AM_V8_19.tsv"),
    paste0(input_dir, "/vip2/allc_AM_V9_19.tsv")
)

# for every sample, which condition it belongs to
if (args$negative_control) {
    conditions <- c("VIP", "E", "VIP", "E")
} else {
    conditions <- c("E", "E", "VIP", "VIP")
}

format_metilene <- function(raw_data, conditions, output_file) {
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

    # write to file
    fwrite(merged_data, paste0(output_file, "/", "metilene", ".tsv"), sep = "\t", col.names = TRUE)

    print("Metilene formatting complete.\n")
}

format_home <- function(raw_data, conditions, output_file) {
    print("Formatting raw data for HOME...")

    for (i in seq_along(raw_data)){
        df <- raw_data[[i]]
        # type column => always CG
        df[, type := "CG"]
        # select needed columns in order
        df <- df[, .(chr, pos, strand, type, mc_count, total)]
        fwrite(df, paste0(output_file, "/", conditions[i], i, ".tsv"), sep = "\t", col.names = FALSE)
    }
    print("HOME formatting complete.\n")
}

format_methylasso <- function(raw_data, conditions, output_file) {
    print("Formatting raw data for MethyLasso...")

    for (i in seq_along(raw_data)){
        df <- raw_data[[i]]

        # add columns needed for methylasso
        df[, m_percentage := m_proportion*100]
        df[, not_mc_count := total - mc_count]
        df[, cpg_end := pos + 1]

        # select needed columns in order
        df <- df[, .(chr, pos, cpg_end, m_percentage, mc_count, not_mc_count)]

        # save file (no header)
        fwrite(df, paste0(output_file, "/", conditions[i], i, ".tsv"), sep = "\t", col.names = FALSE)
    }
    print("MethyLasso formatting complete.\n")
}

format_cyberdmr <- function(raw_data, conditions, output_file) {
    print("Formatting raw data for CyberDMR...")

    for (i in seq_along(raw_data)){
        df <- raw_data[[i]]
        # select needed columns in order
        df <- df[, .(chr, pos, m_proportion, total)]
        df[, chr := paste0("chr", chr)]  # add "chr" prefix to chromosome names

        # save file (no header)
        fwrite(df, paste0(output_file, "/", conditions[i], i, ".tsv"), sep = "\t", col.names = FALSE)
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
    
    # make file paths:
    metilene_path <- file.path(output_dir, "metilene")
    home_path <- file.path(output_dir, "home")
    methylasso_path <- file.path(output_dir, "methylasso")
    cyberdmr_path <- file.path(output_dir, "cyberdmr")
    # create dir for every tools data input
    for (path in c(metilene_path, home_path, methylasso_path, cyberdmr_path)) {
        dir.create(path, recursive = TRUE, showWarnings = TRUE)
    }

    # apply formatting functions for each tool
    format_metilene(raw_data, conditions, metilene_path)
    format_home(raw_data, conditions, home_path)
    format_methylasso(raw_data, conditions, methylasso_path)
    format_cyberdmr(raw_data, conditions, cyberdmr_path)

    # zip output_dir with tar.gz
    old <- setwd(dirname(output_dir))
    tarfile <- paste0(output_dir, ".tar.gz")
    tar(tarfile, files = basename(output_dir), compression = "gzip", tar = "internal")
}

# check if data_processed contains folders for all tools
if (!file.exists(paste0(output_dir, ".tar.gz"))) {
  format_all(raw_data_paths, conditions)
} else {
  print("Expected output already exists, skipping formatting.")
}
