#!/usr/bin/env Rscript  
# install_r_packages.R  
#  
# Install R packages required for the downstream analysis notebook  
# this script was ested with R 4.5.1
# run once before knitting downstream_analysis.Rmd
#  
# Rscript workflow/scripts/install_r_packages.R

cat("R version:", R.version.string, "\n\n")

if (!requireNamespace("BiocManager", quietly = TRUE))  
  install.packages("BiocManager", repos = "https://cloud.r-project.org")

# requirements 
# the versions used with the protocol are specified
# you know how it is with R

cran_pkgs <- c(  
  "Seurat",       # >= 5.4.0  
  "SeuratObject", # >= 5.1.0  
  "dplyr",        # >= 1.1.4  
  "ggplot2",      # >= 3.5.2  
  "ggrepel",      # >= 0.9.6  
  "patchwork",    # >= 1.3.1  
  "rmarkdown"     # >= 2.29  
)

bioc_pkgs <- c(  
  "glmGamPoi"     # >= 1.20.0, used by sctransform  
)

# install from CRAN   
for (pkg in cran_pkgs) {    
  if (!requireNamespace(pkg, quietly = TRUE)) {    
    cat("Installing", pkg, "from CRAN...\n")    
    install.packages(pkg, repos = "https://cloud.r-project.org")    
  } else {    
    cat(pkg, "\t", as.character(packageVersion(pkg)), "\t OK\n")    
  }    
}


# install from bioconductor  
for (pkg in bioc_pkgs) {    
  if (!requireNamespace(pkg, quietly = TRUE)) {    
    cat("Installing", pkg, "from Bioconductor...\n")    
    BiocManager::install(pkg, update = FALSE, ask = FALSE)    
  } else {    
    cat(pkg, "\t", as.character(packageVersion(pkg)), "\t OK\n")    
  }    
}  

# check
cat("\n---------------------------------\n")  
all_pkgs <- c(cran_pkgs, bioc_pkgs)  
missing <- all_pkgs[!sapply(all_pkgs, requireNamespace, quietly = TRUE)]

if (length(missing) == 0) {  
  cat("Packages are there or have been successfully installed\n\n")  
  cat("Proceed to render the notebook:\n")  
  cat('  Rscript -e \'rmarkdown::render("workflow/notebooks/downstream_analysis.Rmd", output_dir = "results/downstream/")\'\n')  
} else {  
  cat("ERROR: These packages failed to install:\n")  
  cat(" ", paste(missing, collapse = ", "), "\n")  
  cat("install them manually before running the notebook\n")  
  quit(status = 1)  
}  
