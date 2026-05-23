############ Part 1 & 2: PubMed Literature Scraping and Retry Script ##############
########### Part 1: Main PubMed Scraping #########
library(rentrez)
library(tidyverse)
library(xml2)
library(stringr)

# ==============================================================================
# 1. Configuration Area
# ==============================================================================

# Highly recommended to apply for and fill in an NCBI API Key, otherwise you are 
# limited to 3 requests per second and it will easily crash/error out.
# Application URL: https://www.ncbi.nlm.nih.gov/account/settings/
NCBI_API_KEY <- "" # Leave as empty string "" if you don't have one, but it will be slow

# Define search terms (journal restrictions removed)
# Logic: Title or Abstract contains "CNV" AND "Cancer" AND "Gene/Driver"
search_term <- paste0(
  "(2000:2026[DP]) AND ", # Limit to years 2000 to present
  "(cancer[Title/Abstract] OR tumor[Title/Abstract]) AND ",
  "(copy number variation[Title/Abstract] OR copy number aberration[Title/Abstract] OR amplification[Title/Abstract] OR deletion[Title/Abstract] OR CNV[Title/Abstract] OR CNA[Title/Abstract]) AND ",
  "(driver[Title/Abstract] OR oncogene[Title/Abstract] OR tumor suppressor[Title/Abstract] OR pathogenesis[Title/Abstract])")

# Output file paths
output_file <- "../data/pancancer/cancer_gene/cnv_driver_genes_mining_pubmed.csv"
fail_log_file <- "../data/pancancer/cancer_gene/pubmed_failed_batches.csv" # Log file for failed batches

# Number of records to process per batch (200-500 recommended; too large will cause NCBI XML timeout or truncation)
batch_size <- 200

# ==============================================================================
# 2. Enhanced Functional Functions
# ==============================================================================

# Parsing function: Convert XML object to Dataframe
parse_xml_to_df <- function(xml_raw_string) {
  # Convert plain text to xml2 object
  doc <- read_xml(xml_raw_string)
  articles <- xml_find_all(doc, "//PubmedArticle")
  
  n <- length(articles)
  if (n == 0) return(NULL)
  
  res <- tibble(
    pmid = character(n),
    title = character(n),
    abstract = character(n),
    journal = character(n),
    year = character(n)
  )
  
  for (i in 1:n) {
    node <- articles[[i]]
    
    # Extract PMID
    res$pmid[i] <- xml_text(xml_find_first(node, ".//MedlineCitation/PMID"))
    
    # Extract Title
    res$title[i] <- xml_text(xml_find_first(node, ".//Article/ArticleTitle"))
    
    # Extract Abstract (Merge multiple paragraphs if present)
    abs_nodes <- xml_find_all(node, ".//Article/Abstract/AbstractText")
    res$abstract[i] <- if(length(abs_nodes) > 0) paste(xml_text(abs_nodes), collapse = " ") else "NA"
    
    # Extract Journal
    res$journal[i] <- xml_text(xml_find_first(node, ".//Article/Journal/Title"))
    
    # Extract Year
    yr <- xml_text(xml_find_first(node, ".//PubDate/Year"))
    if (is.na(yr)) yr <- str_extract(xml_text(xml_find_first(node, ".//PubDate/MedlineDate")), "\\d{4}")
    res$year[i] <- ifelse(is.na(yr), "NA", yr)
  }
  return(res)
}

# ==============================================================================
# 3. Main Execution Logic
# ==============================================================================

# --- A. Search Phase ---
message(">>> Initiating search request to PubMed...")

search_results <- entrez_search(
  db = "pubmed",
  term = search_term,
  use_history = TRUE, # Crucial: Use history server to handle >10k data points
  sort = "relevance",
  api_key = if(NCBI_API_KEY != "") NCBI_API_KEY else NULL
)

total_count <- search_results$count # e.g., 11261
web_env <- search_results$web_history$WebEnv
query_key <- search_results$web_history$QueryKey

message(paste0(">>> Search complete! Total retrieved literature: ", total_count, " articles."))
message(paste0(">>> WebEnv: ", web_env))

# --- B. File Initialization ---

# Results file: Create header if it does not exist
if (!file.exists(output_file)) {
  write.csv(data.frame(pmid=character(), title=character(), abstract=character(), 
                       journal=character(), year=character()), 
            output_file, row.names = FALSE)
}

# Failure log: Clear or create new before each run to ensure it only records failures from the current run
write.csv(data.frame(start_index=integer(), count=integer(), web_env=character(), query_key=character()), 
          fail_log_file, row.names = FALSE)

# --- C. Batch Download Loop ---
starts <- seq(0, total_count, by = batch_size)
pb <- txtProgressBar(min = 0, max = total_count, style = 3)

for (start_idx in starts) {
  
  attempt <- 1
  max_retries <- 3
  success <- FALSE
  
  # Retry Logic
  while (attempt <= max_retries && !success) {
    tryCatch({
      # 1. Download (parsed = FALSE is the key to resolving errors!)
      xml_raw <- entrez_fetch(
        db = "pubmed", 
        web_history = search_results$web_history, # Use search history
        retstart = start_idx, 
        retmax = batch_size, 
        rettype = "xml", 
        parsed = FALSE, # Return plain text, hand over to xml2 for processing
        api_key = if(NCBI_API_KEY != "") NCBI_API_KEY else NULL
      )
      
      # 2. Parse
      batch_df <- parse_xml_to_df(xml_raw)
      
      # 3. Write (Append mode)
      if (!is.null(batch_df)) {
        write.table(batch_df, output_file, sep = ",", 
                    row.names = FALSE, col.names = FALSE, 
                    append = TRUE, qmethod = "double")
      }
      
      success <- TRUE
      
    }, error = function(e) {
      # Error handling
      message(sprintf("\n[Warning] Batch %d failed (Attempt %d/%d): %s", start_idx, attempt, max_retries, e$message))
      Sys.sleep(5 * attempt) # Exponential backoff: 5s, 10s, 15s
      attempt <<- attempt + 1
    })
  }
  
  # If it still fails after 3 attempts, log it to the failure file
  if (!success) {
    message(sprintf("\n[Error] Batch %d failed completely. Logged to failure file.", start_idx))
    fail_log <- data.frame(start_index = start_idx, count = batch_size, 
                           web_env = web_env, query_key = query_key)
    write.table(fail_log, fail_log_file, sep = ",", 
                row.names = FALSE, col.names = FALSE, append = TRUE)
  }
  
  setTxtProgressBar(pb, min(start_idx + batch_size, total_count))
  # Slight rate limiting for polite scraping
  if(NCBI_API_KEY == "") Sys.sleep(0.5) 
}

close(pb)
message("\n>>> Main scraping task finished!")
message(paste(">>> Results saved to:", output_file))
message(paste(">>> Failures logged to:", fail_log_file))


############ Part 2: Retry Script for Failed PubMed Scraping Batches ##################
library(rentrez)
library(tidyverse)
library(xml2)
library(stringr)

NCBI_API_KEY <- "" # Leave as empty string "" if you don't have one, but it will be slow
# Output file paths
output_file <- "../data/pancancer/cancer_gene/cnv_driver_genes_mining_pubmed.csv"
fail_log_file <- "../data/pancancer/cancer_gene/pubmed_failed_batches.csv" # Log file for failed batches

# --- Must reload the parsing function (Keep it consistent) ---
parse_xml_to_df <- function(xml_raw_string) {
  doc <- read_xml(xml_raw_string)
  articles <- xml_find_all(doc, "//PubmedArticle")
  n <- length(articles)
  if (n == 0) return(NULL)
  res <- tibble(pmid = character(n), title = character(n), abstract = character(n), journal = character(n), year = character(n))
  for (i in 1:n) {
    node <- articles[[i]]
    res$pmid[i] <- xml_text(xml_find_first(node, ".//MedlineCitation/PMID"))
    res$title[i] <- xml_text(xml_find_first(node, ".//Article/ArticleTitle"))
    abs_nodes <- xml_find_all(node, ".//Article/Abstract/AbstractText")
    res$abstract[i] <- if(length(abs_nodes) > 0) paste(xml_text(abs_nodes), collapse = " ") else "NA"
    res$journal[i] <- xml_text(xml_find_first(node, ".//Article/Journal/Title"))
    yr <- xml_text(xml_find_first(node, ".//PubDate/Year"))
    if (is.na(yr)) yr <- str_extract(xml_text(xml_find_first(node, ".//PubDate/MedlineDate")), "\\d{4}")
    res$year[i] <- ifelse(is.na(yr), "NA", yr)
  }
  return(res)
}

# --- Retry Logic ---

if (!file.exists(fail_log_file)) {
  stop("Failed log file not found. Great! This means the main script succeeded completely and no retry is needed.")
}

failures <- read.csv(fail_log_file)

if (nrow(failures) == 0) {
  stop("Failure log file is empty. All data has been successfully downloaded.")
}

message(paste(">>> Detected", nrow(failures), "failed batches. Starting retry..."))

# Read WebEnv and QueryKey (Usually identical for the same search session, so take the first row)
# Note: If the previous search expired (usually >24 hours), this might throw an error. In that case, re-run the main script.
current_web_env <- failures$web_env[1]
current_query_key <- failures$query_key[1]

# Reconstruct web_history object
hist_obj <- list(WebEnv = current_web_env, QueryKey = current_query_key)
class(hist_obj) <- c("web_history", "list")

for (i in 1:nrow(failures)) {
  row <- failures[i, ]
  idx <- row$start_index
  count <- row$count
  
  message(paste("Retrying batch: Start =", idx))
  
  tryCatch({
    # Download
    xml_raw <- entrez_fetch(
      db = "pubmed", 
      web_history = hist_obj, 
      retstart = idx, 
      retmax = count, 
      rettype = "xml", 
      parsed = FALSE,
      api_key = if(NCBI_API_KEY != "") NCBI_API_KEY else NULL
    )
    
    # Parse
    batch_df <- parse_xml_to_df(xml_raw)
    
    # Write
    if (!is.null(batch_df)) {
      write.table(batch_df, output_file, sep = ",", 
                  row.names = FALSE, col.names = FALSE, 
                  append = TRUE, qmethod = "double")
      message(" -> Retry successful!")
    }
    
  }, error = function(e) {
    message(paste(" -> Still failed:", e$message))
    message(" -> Suggestion: If WebEnv is expired, please re-run the main script.")
  })
  
  Sys.sleep(1)
}

message(">>> Retry script finished.")


############## Part 3: Batch AI Literature Reading & Extracting CNV Cancer Genes #############
library(httr)
library(jsonlite)
library(tidyverse)
library(stringr)

# ==============================================================================
# 1. Core Configuration Area
# ==============================================================================

# A. DeepSeek API Configuration
# SiliconFlow API, group funding
DEEPSEEK_API_KEY <- ""
API_ENDPOINT <- ""
MODEL_NAME <- "deepseek-ai/DeepSeek-V3.2" # Corresponds to DeepSeek-v3.2

# B. Network Proxy (Ensure the port is correct if using a proxy)
#my_proxy_port <- 7897 
#set_config(use_proxy("127.0.0.1", port = my_proxy_port))

# C. File Configuration
input_file <- "../data/pancancer/cancer_gene/cnv_driver_genes_mining_pubmed.csv"
output_file <- "../data/pancancer/cancer_gene/deepseek_read_cnv_genes_strict.csv"

# ==============================================================================
# 2. Enhanced Analysis Function (Includes Auto JSON Repair + HGNC Conversion)
# ==============================================================================
analyze_with_deepseek_v3 <- function(abstract, title, max_retries = 3) {
  
  if (is.na(abstract) || nchar(abstract) < 10) return(NULL)
  
  prompt_text <- paste0(
    "You are a strict and skeptical biocurator. Your task is to extract PROVEN cancer driver genes driven SPECIFICALLY by Copy Number Variation (CNV) from the abstract.\n",
    
    "### STRICT INSTRUCTIONS ###\n",
    "1. **CNV EXCLUSIVE**: Extract a gene ONLY if the text explicitly associates it with 'Amplification', 'Deletion', 'Gain', 'Loss', or 'Copy Number Alteration'.\n",
    "   - **IGNORE** genes associated ONLY with mutation, methylation, overexpression (mRNA/protein levels) without mention of CNV, or phosphorylation.\n",
    "   - If the text says 'Gene X expression was upregulated' but does NOT mention amplification, **DO NOT** include it.\n",
    
    "2. **NO HALLUCINATIONS**: \n",
    "   - Do NOT invent gene names. The gene symbol must be present in the text (or be a standard synonym of a name in the text).\n",
    "   - If no specific gene is named (e.g., 'several genes were amplified'), return an empty list.\n",
    
    "3. **DRIVER EVIDENCE**: The text must assert that the CNV event is a DRIVER of tumorigenesis, progression, or a prognostic marker. Exclude 'passenger' CNVs.\n",
    
    "4. **HGNC STANDARDIZATION**: Convert all extracted names to current official HGNC Symbols (e.g., 'Her2/neu' -> 'ERBB2', 'Cyclin D1' -> 'CCND1').\n",
    
    "### OUTPUT FORMAT ###\n",
    "Return a JSON Array of objects. Each object must have:\n",
    "- gene: (String) Official HGNC Symbol.\n",
    "- cnv_type: (String) 'Amplification' or 'Deletion'.\n",
    "- cancer_type: (String) Specific cancer name mentioned.\n",
    "- evidence_quote: (String) A short snippet from the text proving it is a CNV (e.g., '...amplification of EGFR...').\n",
    "- confidence: (String) 'High' or 'Low'.\n",
    
    "If no genes meet these strict criteria, return [].\n",
    "Do NOT output markdown. Return raw JSON string only.\n",
    
    "\nTitle: ", title, "\nAbstract: ", abstract
  )
  
  body <- list(
    model = MODEL_NAME,
    messages = list(list(role = "user", content = prompt_text)),
    temperature = 0.1, # Set low for V3 to guarantee stable outputs
    response_format = list(type = "json_object")
  )
  
  retry_count <- 0
  wait_time <- 2 
  
  while (retry_count <= max_retries) {
    # --- Send Request ---
    resp <- tryCatch({
      POST(
        url = API_ENDPOINT,
        add_headers(Authorization = paste("Bearer", DEEPSEEK_API_KEY)),
        body = body,
        encode = "json",
        config(ssl_verifypeer = FALSE),
        timeout(60)
      )
    }, error = function(e) {
      message("\n[Network Connection Failed]: ", e$message)
      return(NULL)
    })
    
    # --- Error Handling ---
    if (is.null(resp)) {
      Sys.sleep(wait_time)
      retry_count <- retry_count + 1
      next
    }
    
    # 429 Rate Limit Handling
    if (status_code(resp) == 429) {
      message(sprintf("\n[429 Rate Limit] Waiting for %d seconds...", wait_time))
      Sys.sleep(wait_time)
      retry_count <- retry_count + 1
      wait_time <- wait_time * 2 
      next
    }
    
    if (status_code(resp) != 200) {
      message("\n[API Error] Code: ", status_code(resp))
      return(NULL)
    }
    
    # --- Core Fix: JSON Extraction and Cleaning ---
    tryCatch({
      # 1. Get raw text
      raw_content <- content(resp, "text", encoding = "UTF-8")
      
      # 2. Parse JSON structure to extract 'content' field
      # Note: Some relay stations might return slightly different structures, standard parsing is used here.
      parsed_json <- fromJSON(raw_content)
      ai_text <- parsed_json$choices$message$content[1]
      
      if (is.null(ai_text)) return(NULL)
      
      # 3. [Critical Fix] Use regex to extract the outermost [...]
      #    Explanation: \\[ matches left bracket, [\\s\\S]* matches all characters (including newlines), \\] matches right bracket.
      #    This perfectly removes any trailing garbage text.
      json_match <- str_extract(ai_text, "\\[[\\s\\S]*\\]")
      
      # If regex fails (e.g., AI only returned a single object {} instead of an array []), try extracting {}
      if (is.na(json_match)) {
        json_match <- str_extract(ai_text, "\\{[\\s\\S]*\\}")
        # If it is a single object, manually wrap it in an array
        if (!is.na(json_match)) json_match <- paste0("[", json_match, "]")
      }
      
      if (is.na(json_match)) {
        message("[Parsing Warning] AI did not return a valid JSON structure.")
        return(NULL)
      }
      
      # 4. Parse the cleaned JSON
      df <- fromJSON(json_match)
      
      if (length(df) > 0) return(as_tibble(df)) else return(NULL)
      
    }, error = function(e) {
      message("\n[Final JSON Parsing Failed]: ", e$message)
      # Print problematic text for debugging if needed
      # message("DEBUG Raw Text: ", substr(ai_text, 1, 100), "...") 
      return(NULL)
    })
    
    break 
  }
  return(NULL)
}

# ==============================================================================
# 3. Batch Execution Logic
# ==============================================================================

if (!file.exists(input_file)) stop("Input file not found!")

#### All PMID inputs
raw_data <- read.csv(input_file, stringsAsFactors = FALSE)

colnames(raw_data) <- tolower(colnames(raw_data))

final_cols <- c("pmid", "gene", "cnv_type", "cancer_type", "evidence_level", 
                "logic", "journal", "title", "abstract")

# Initialize file
if (!file.exists(output_file)) {
  write.csv(as.data.frame(matrix(ncol = length(final_cols), nrow = 0, 
                                 dimnames = list(NULL, final_cols))), 
            output_file, row.names = FALSE)
}

message(paste(">>> Starting DeepSeek-V3 Analysis (Target: HGNC Symbols), Total:", nrow(raw_data)))
pb <- txtProgressBar(min = 0, max = nrow(raw_data), style = 3)

for (i in 1:nrow(raw_data)) {
  row <- raw_data[i, ]
  
  # Checkpoint resumption: Read 'pmid' column of the existing file to skip processed rows
  is_done <- tryCatch({
    if(!file.exists(output_file)) FALSE else {
      exist_df <- read.csv(output_file, colClasses = c("pmid"="character"))
      as.character(row$pmid) %in% as.character(exist_df$pmid)
    }
  }, error = function(e) FALSE)
  
  if (is_done) {
    setTxtProgressBar(pb, i)
    next
  }
  
  # Call AI
  ai_res <- analyze_with_deepseek_v3(row$abstract, row$title)
  
  # Write results
  if (!is.null(ai_res) && nrow(ai_res) > 0) {
    colnames(ai_res) <- tolower(colnames(ai_res))
    
    ai_res$pmid <- as.character(row$pmid)
    ai_res$journal <- row$journal
    ai_res$title <- row$title
    ai_res$abstract <- row$abstract
    
    # Pad missing columns
    for(col in final_cols) if(!col %in% names(ai_res)) ai_res[[col]] <- "NA"
    
    write.table(ai_res[, final_cols], output_file, sep = ",", append = TRUE, 
                col.names = FALSE, row.names = FALSE, qmethod = "double")
    
    # V3 is fast and consumes fewer TPMs than R1; sleep time can be shortened.
    Sys.sleep(3) 
  } else {
    # Log even if no results were found, to prevent re-running empty results
    dummy <- as.data.frame(matrix("No_CNV", ncol = length(final_cols), nrow = 1))
    colnames(dummy) <- final_cols
    dummy$pmid <- as.character(row$pmid)
    dummy$journal <- row$journal 
    dummy$title <- row$title
    dummy$abstract <- row$abstract
    
    write.table(dummy, output_file, sep = ",", append = TRUE, col.names = FALSE, row.names = FALSE)
    Sys.sleep(1)
  }
  
  setTxtProgressBar(pb, i)
}

close(pb)
message("\n>>> Processing completed!")

# ==============================================================================
# Pipeline for Filtering and Constructing the CCDRef CNV Gene Reference
# Part 1: DeepSeek CNV Gene Filtering and Standardization
# ==============================================================================

library(dplyr)
library(org.Hs.eg.db)
library(readr)

# Load the initial DeepSeek CNV gene dataset
dsgene <- read_csv(file = "../data/pancancer/cancer_gene/deepseek_read_cnv_genes_strict.csv")

# Filter genes using regular expressions to ensure standard nomenclature
# This step retains only gene symbols containing valid letters, numbers, and hyphens
dsgene_clean <- dsgene %>%
  filter(grepl("^[A-Za-z0-9\\-]+$", gene))

# Identify and review genes that were removed during the regex filtering step
setdiff(dsgene$gene, dsgene_clean$gene)

# Validate gene symbols against the official org.Hs.eg.db database
# First, extract all valid Entrez gene symbols
valid_symbols <- keys(org.Hs.eg.db, keytype = "SYMBOL")

# Retain only the genes that are officially present in the database
dsgene_clean <- dsgene_clean %>%
  filter(gene %in% valid_symbols)

# Calculate the number of distinct publications (PMIDs) for each gene
# This accounts for duplicate entries where both the PMID and gene are identical
gene_pmid_stats <- dsgene_clean %>%
  group_by(gene) %>%
  summarise(pmid_count = n_distinct(pmid)) %>%
  arrange(desc(pmid_count))

# Check the total number of genes supported by more than one distinct publication
length(which(gene_pmid_stats$pmid_count > 1))

# Extract genes supported by multiple publications (Optional filter for higher confidence)
ds_gene_multiple_pmids <- gene_pmid_stats$gene[gene_pmid_stats$pmid_count > 1]

# Extract all unique, officially validated DeepSeek genes
ds_gene <- unique(dsgene_clean$gene)

# Save the cleaned DeepSeek gene data and statistical summaries
save(dsgene_clean, gene_pmid_stats, ds_gene, file = "../data/pancancer/cancer_gene/deepseek_read_cnv_genes.RData")


# ==============================================================================
# Part 2: Constructing CCDRef by Combining CGC, OncoKB, and DeepSeek Genes
# ==============================================================================

library(readr)
library(biomaRt)
library(dplyr)

# Extract CNV cancer genes from the COSMIC Cancer Gene Census (CGC)
cgc_amp <- read.csv(file = "../data/pancancer/cancer_gene/Census_amp_v103.csv", header = TRUE)
cgc_amp_gene <- unique(cgc_amp$Gene.Symbol)

cgc_del <- read.csv(file = "../data/pancancer/cancer_gene/Census_dels_v103.csv", header = TRUE)
cgc_del_gene <- unique(cgc_del$Gene.Symbol)

# Combine CGC amplification and deletion genes into a single list
cgc_gene <- base::union(cgc_amp_gene, cgc_del_gene)

# Extract CNV cancer genes from the OncoKB database
oncokb <- read_tsv(file = "../data/pancancer/cancer_gene/oncokb_biomarker_drug_associations_2512.tsv", col_names = TRUE)

# Filter the OncoKB data for genes explicitly associated with 'Amplification' or 'Deletion'
oncokb_gene <- unique(oncokb$Gene[oncokb$Alterations %in% c("Amplification", "Deletion")])

# Remove a specific anomalous or empty entry based on its index
oncokb_gene <- oncokb_gene[-11]

# Combine the curated genes from CGC and OncoKB databases
co_gene <- base::union(cgc_gene, oncokb_gene)

# Load the previously processed DeepSeek CNV genes
load(file = "../data/pancancer/cancer_gene/deepseek_read_cnv_genes.RData")

# Integrate the CGC, OncoKB, and DeepSeek gene sets to create the final comprehensive CCDRef
cnv_gene <- union(co_gene, ds_gene)

# Save the final integrated CNV gene reference list
save(cnv_gene, file = "../data/pancancer/cancer_gene/CCDRef.RData")
