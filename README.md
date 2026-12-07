READ ME
# Bristol_Meat_Mystery
MSc bioinformatics Uni of Bristol report repository and README

# Repository contents
1) initial_command.sh -> Git Bash: copies the 100 FASTA files into one folder and adds the outlet name to every header
2) Meat_Mystery.sh -> SLURM job (Blue Pebble): aligns all 100 sequences with Clustal Omega
3) MeatMystery.rmd -> R Markdown: distances, PCoA, k-means, silhouette analysis, representative sequences, plots
4) predict_orfs.ipynb -> Python notebook: ORF prediction and translation for the five representative sequences
sequences_by_outlet_.zip -> raw sequence data

# Software and dependencies
RStudio (R-4.6.1): packages: ape (5.8.1), ggplot2 (4.0.4), cluster (2.1.8.3)
Python (3.14.6): Biopython (1.88), pandas (3.0.3), matplotlib (3.11.0)
GitBash and bluepebble (HPC) 
Clustal Omega 1.2.4
Web Pages: 
-BLAST/BLASTp, 
-phylogeny.fr: MUSCLE, BMGE, PhyML (v3)
-iTOL (v7.5)


# How to reproduce the analysis
1) (BASH-local)
1. Unzip sequences_by_outlet_.zip
2. In Git Bash, in the folder that contains sequences_by_outlet/, run initial_command.sh
3. The script creates prepared_sequences/ with one file per sequence and puts the outlet name at the start of each header and it will print the file count (100) and the first few headers.

2) Align the 100 sequences (Blue Pebble, SLURM, BASH)
1. Combine the files: `cat prepared_sequences/*.fasta > all_sequences.fasta`.
2. Copy `all_sequences.fasta` to `~/Mystery_Meat_Data/` on the cluster with `scp`.
3. Open `Meat_Mystery.sh`
   - SLURM settings: partition `teach_cpu`, 1 node, 1 task, 1 hour, 1000 MB memory.
4. sbatch Meat_Mystery.sh
5. Copy the aligned_sequences.fasta file back with scp into the folder from which you will run the R notebook.
(Note if reproducing this practical change bisc040764 for your account code)

3) Sequence groups and representatives (R)
Open `MeatMystery.Rmd` in RStudio, with `aligned_sequences.fasta` in the working directory and run all chunks (Knit or run chunk by chunk). The packages `ape`, `cluster` and `ggplot2` must be installed.

4) Predict ORFs (Python)
Run the cells of `predict_orfs.ipynb` in order, from the folder that contains `prepared_sequences/`. The `representatives` dictionary in the second cell lists the five sequences chosen in step 3.

- Both strands, three frames each were translated with Biopython’s Seq.translate function using the bacterial genetic code (NCBI table 11).
- Each translation is split at stop codons (`*`), and each stretch is trimmed to its first start codon (ATG, GTG or TTG).
- Only complete ORFs (start codon and in-frame stop codon) are eligible. The longest complete ORF is selected.
- ORFs of 100 amino acids or more are counted (`min_orf_aa = 100`), and the second-longest complete ORF is recorded for comparison.

Outputs: `representative_proteins.fasta`, `representative_orfs.fasta`, a summary table (strand, frame, start, end, start and stop codons, length, coverage) and a bar chart of the longest ORF in each reading frame.

5) Identify the proteins (BLASTp, MANUAL)
1. Open NCBI BLAST, choose BLASTp, and paste the five proteins from `representative_proteins.fasta`.
2. Database: RefSeq Select proteins (`refseq_select`) for all five proteins. Other settings: after top 2 hits selected (disregarding multi-species hits) change parameters to exclude their genus and increase number of hits to 5000. Then select the top 2 hits (again ignoring multi-species hits).
3. Record annotation, percent identity, query coverage, E-value and hit length for the selected hits.
4. List the accession numbers of chosen hits and save for step 7

6) Choose references and the outgroup (MANUAL)
Four references were chosen per representative from the `refseq_select` BLAST hits to cover a range of relatedness (two closely related, two less closely related), with a specific RpoB annotation and high query coverage. Unclassified entries (for example "Actinomycetota bacterium") and an implausible hit were rejected. The outgroup is *Thermus thermophilus* RpoB (PDB 1IW7, chain C), which is clearly RpoB but belongs to a different phylum and has a similar length (1,119 aa), so it aligns well.

7) Build the combined FASTA (MANUAL)
This step was done by hand in notepad.
1. In NCBI Protein paste your accession numbers (Batch Entrez), then send to, File, FASTA. Save as `downloaded_references.fasta`. It should contain 21 sequences.
2. Open a new plain-text file named `all_sequences_for_alignment.fasta`. Paste in the five proteins from `representative_proteins.fasta`, then the 21 downloaded sequences.
3. Edit every header line so that it has no spaces, brackets or other symbols, only letters, numbers, underscores and dots. For example, ‘>G1_QUERY_Lactiplantibacillus_plantarum_seq092`.

8) Protein alignment and tree (phylogeny.fr and iTOL, MANUAL)
1. phylogeny.fr, "A la carte": upload `all_sequences_for_alignment.fasta`. Alignment with MUSCLE; trimming with BMGE; tree with PhyML (v3). Save the alignment, trimmed alignment and Newick tree.
2. iTOL (7.5): upload the Newick tree, root on the Thermus sequence, rename the labels, highlight the five representatives (yellow) and the outgroup (red) and export the figure.

# REFLECTION:
-Clustal Omega- the sequences differ in lengths, future RStudio statistical tests would not be possible without alignment. Done on BluePebble as taught in class. More efficient to align 100 sequences as a batch job rather than individually.
-JC69, PCoA, K-means, silhouette width calculation – These are the statistical test taught during class and are recommended for this practical. JC69 is useful for closely related sequences, PCoA reduces the distance matrix to a few axes and calculating silhouette width means that we are given an exact number of grouops rather than reading from a graph. In my R script k-mean were run on the first 10 PCoA axes as axes 3 and 4 separated clusters that were overlapped in axes 1 and 2 however due to word limit restraints in the report this data could not be shown.
-ORF method- Based on class where we split the translation at stop codons but expanded in 3 ways: both strands, start codons and complete ORFs only. Allowing GTG and TTG in addition to ATG is required as these can be start-codons for bacteria.  
-BLASTp- BLASTp was used as it is recommended during class/in worksheets. Allows you to compare a sequence of amino acids to a protein database.
-Outgroup choice – the chosen outgroup (Thermus thermophilus) belongs to a different phylum so I can root the tree but still has a similar amino acid length so it can align well.
-PhyML- BioNJ was used originally but gave negative tree branch lengths, I then tested with PhyML and these issues were solved.
-There are no scripts in this repository for BLAST, phylogeny.fr or iTOL as these were all done on their respective websites with the most updated software, they have available.

