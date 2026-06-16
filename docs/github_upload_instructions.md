# GitHub Upload Instructions

## Option 1: Upload through GitHub website

1. Create a new public repository named `rna-seq-ra-tdmard-response`.
2. Do not initialize with a README, because this folder already contains one.
3. Upload the repository files and folders.
4. Check that large data files were not uploaded.
5. Preview `README.md` and make sure formatting looks correct.

## Option 2: Upload using Git command line

From the folder containing this repository:

```bash
git init
git add .
git commit -m "Initial RNA-seq analysis repository"
git branch -M main
git remote add origin https://github.com/YOUR_USERNAME/rna-seq-ra-tdmard-response.git
git push -u origin main
```

Replace `YOUR_USERNAME` with your GitHub username.

## Before making the repository public

Check that you have removed:

- Student ID numbers
- Instructor comments or grading comments
- Absolute server paths containing personal information
- Unfinished notes or placeholders
- Raw FASTQ/BAM files
- Large intermediate files

## Suggested pinned-repository description

RNA-seq analysis of rheumatoid arthritis synovial tissue before and after tDMARD therapy using UNIX, STAR, featureCounts, edgeR, pathway enrichment, and STRING network analysis.
