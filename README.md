# Bristol_Meat_Mystery
Msc bioinformatics Uni of Bristol report repository and README

# Repository contents
1) my_commands.txt -> Git Bash: copies the 100 FASTA files into one folder and adds the outlet name to every header |
2) Meat_Mystery.sh -> SLURM job (Blue Pebble): aligns all 100 sequences with Clustal Omega
3) MeatMystery.rmd -> R Markdown: distances, PCoA, k-means, silhouette analysis, representative sequences, plots |
4) predict_orfs.ipynb -> Python notebook: ORF prediction and translation for the five representative sequences
sequences_by_outlet.zip -> raw sequence data


#How to reproduce the analysis

1) (BASH-local)
1. Unzip sequences_by_outlet.zip
2. In Git Bash, in the folder that contains sequences_by_outlet/, run my_commands.txt
3. The script creates prepared_sequences/ with one file per sequence and puts the outlet name at the start of each header and it will print the file count (100) and the first few headers.

2) Align the 100 sequences (Blue Pebble, SLURM, BASH)
1. Combine the files: `cat prepared_sequences/*.fasta > all_sequences.fasta`.
2. Copy `all_sequences.fasta` to `~/Mystery_Meat_Data/` on the cluster with `scp`.
3. Open `scripts/02_align_job.sh`
   - SLURM settings: partition `teach_cpu`, 1 node, 1 task, 1 hour, 1000 MB memory.
5. Copy `aligned_sequences.fasta` back with `scp` into the folder from which you will run the R notebook.

### 3. Sequence groups and representatives (R)
Open `scripts/MeatMystery.Rmd` in RStudio, with `aligned_sequences.fasta` in the working directory, and run all chunks (Knit or run chunk by chunk). The packages `ape`, `cluster` and `ggplot2` must be installed.

Parameters:
- **Distances:** Jukes–Cantor (`ape::dist.dna`, model `"JC69"`).
- **PCoA:** `cmdscale(k = 10, eig = TRUE)`. The percentage of variation for each axis is eigenvalue / sum of positive eigenvalues.
- **Outlet:** the first nine characters of each sequence name (for example `outlet_08`).
- **K-means:** run on the 10 PCoA axes with `nstart = 25` and `set.seed(123)`, for k = 2 to 10.
- **Number of groups:** the k with the highest mean silhouette width (k = 5, mean width 0.806). The final clustering uses the same seed and `nstart`.
- **Representatives:** for each cluster, the sequence with the smallest mean JC69 distance to the members of its own cluster (the medoid): seq092 (group 1), seq077 (group 2), seq033 (group 3), seq074 (group 4) and seq053 (group 5).

Outputs (saved in the working directory): `pcoa_by_outlet.png`, `pcoa_by_cluster.png`, `pcoa_clusters_by_outlet.png`, `pcoa_representatives.png`, `pcoa_axes3_4.png`, plus the silhouette table and the per-cluster counts of sequences per outlet printed in the notebook output.

### 4. Predict ORFs (Python)
Run the cells of `scripts/predict_orfs.ipynb` in order, from the folder that contains `prepared_sequences/`. The `representatives` dictionary in the second cell lists the five sequences chosen in step 3.

Parameters:
- Both strands, three frames each, translated with Biopython's `Seq.translate` using the bacterial genetic code (NCBI table 11).
- Each translation is split at stop codons (`*`), and each stretch is trimmed to its first start codon (ATG, GTG or TTG).
- Only complete ORFs (start codon and in-frame stop codon) are eligible. The longest complete ORF is selected.
- ORFs of 100 amino acids or more are counted (`min_orf_aa = 100`), and the second-longest complete ORF is recorded for comparison.

Outputs: `representative_proteins.fasta`, `representative_orfs.fasta`, a summary table (strand, frame, start, end, start and stop codons, length, coverage) and a bar chart of the longest ORF in each reading frame.

### 5. Identify the proteins (BLASTp, MANUAL)
1. Open NCBI BLAST, choose blastp, and paste the five proteins from `representative_proteins.fasta`.
2. Database: RefSeq Select proteins (`refseq_select`) for all five proteins. Other settings: [FILL: defaults, or what you changed, for example maximum target sequences or organism limits].
3. Record annotation, percent identity, query coverage, E-value and hit length for the top hits. Save the hit tables in `results/blast/`, because BLAST result pages expire after a few days.

### 6. Choose references and the outgroup (MANUAL)
Four references were chosen per representative from the `refseq_select` BLAST hits to cover a range of relatedness (two closely related, two less closely related), with a specific RpoB annotation and high query coverage. Unclassified entries (for example "Actinomycetota bacterium") and an implausible hit were rejected. The outgroup is *Thermus thermophilus* RpoB (PDB 1IW7, chain C), which is clearly RpoB but belongs to a different phylum and has a similar length (1,119 aa), so it aligns well. The accessions are in `data/reference_accessions.txt`.

### 7. Build the combined FASTA (MANUAL)
This step was done by hand in a text editor.
1. In NCBI Protein, retrieve the accessions in `data/reference_accessions.txt` (Batch Entrez), then Send to, File, FASTA. Save as `downloaded_references.fasta`. It should contain 21 sequences.
2. Open a new plain-text file named `all_sequences_for_alignment.fasta`. Paste in the five proteins from `representative_proteins.fasta`, then the 21 downloaded sequences.
3. Edit every header line (the lines starting with `>`) so that it has no spaces, brackets or other symbols, only letters, numbers, underscores and dots. Use the `full_label` column of `data/name_map.csv`, for example `>G1_QUERY_Lactiplantibacillus_plantarum_seq092`, `>G1_ref_Lactiplantibacillus_plantarum_WP_058011659.1` and `>OUTGROUP_Thermus_thermophilus_1IW7_C`. If phylogeny.fr rejects long names, use the `short_name` column instead and apply `data/itol_labels.txt` in iTOL to restore the full names.
4. Check that the file has exactly 26 header lines (`grep -c ">" all_sequences_for_alignment.fasta`), that every header is unique, and that each sequence sits under its own header.

### 8. Protein alignment and tree (phylogeny.fr and iTOL, MANUAL)
1. phylogeny.fr, "A la carte": upload `all_sequences_for_alignment.fasta`. Alignment with MUSCLE; trimming with BMGE (1,370 alignment columns trimmed to 1,124); tree with PhyML [FILL: model and support type]. Save the alignment, trimmed alignment and Newick tree in `results/`.
2. A BioNJ tree was built first, following the worksheet. It left groups 3 and 4 unresolved and gave a negative branch length (set to 0 in a text editor), so a PhyML maximum-likelihood tree was built from the same trimmed alignment and used for the report.
3. iTOL: upload the Newick tree, root on the *Thermus* sequence, apply `data/itol_labels.txt` if short names were used, highlight the five representatives (yellow) and the outgroup (red), show support values, and export the figure.

### 9. Outlet distribution
The clusters present in each outlet come from the cluster-by-outlet plot and the per-cluster counts printed by `MeatMystery.Rmd`:
