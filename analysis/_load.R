# Loads the example data. Used by the guides and by figures.R.
folder  <- if (dir.exists("data")) "data" else "../data"
coldata <- read.csv(file.path(folder, "coldata.csv"), row.names = "SampleID", stringsAsFactors = TRUE)
coldata$Day <- factor(coldata$Day)
counts  <- as.matrix(read.csv(file.path(folder, "counts.csv"), row.names = 1, check.names = FALSE))
colnames(counts) <- rownames(coldata)
