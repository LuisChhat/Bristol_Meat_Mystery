# Bristol_Meat_Mystery
Msc bioinformatics Uni of Bristol report repository and README

# Repository contents
1) my_commands.txt -> Git Bash: copies the 100 FASTA files into one folder and adds the outlet name to every header
2) Meat_Mystery.sh -> SLURM job (Blue Pebble): aligns all 100 sequences with Clustal Omega
3) MeatMystery.rmd -> R Markdown: distances, PCoA, k-means, silhouette analysis, representative sequences, plots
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
3. Open `Meat_Mystery.sh`
   - SLURM settings: partition `teach_cpu`, 1 node, 1 task, 1 hour, 1000 MB memory.
4. Copy the aligned_sequences.fasta file back with scp into the folder from which you will run the R notebook.

3) Sequence groups and representatives (R)
Open `MeatMystery.Rmd` in RStudio, with `aligned_sequences.fasta` in the working directory, and run all chunks (Knit or run chunk by chunk). The packages `ape`, `cluster` and `ggplot2` must be installed.


4) Predict ORFs (Python)
Run the cells of `predict_orfs.ipynb` in order, from the folder that contains `prepared_sequences/`. The `representatives` dictionary in the second cell lists the five sequences chosen in step 3.

-Both strands, three frames each were translated with Biopython’s Seq.translate fucntion using the bacterial genetic code (NCBI table 11).
- Each translation is split at stop codons (`*`), and each stretch is trimmed to its first start codon (ATG, GTG or TTG).
- Only complete ORFs (start codon and in-frame stop codon) are eligible. The longest complete ORF is selected.
- ORFs of 100 amino acids or more are counted (`min_orf_aa = 100`), and the second-longest complete ORF is recorded for comparison.

Outputs: `representative_proteins.fasta`, `representative_orfs.fasta`, a summary table (strand, frame, start, end, start and stop codons, length, coverage) and a bar chart of the longest ORF in each reading frame.

5) Identify the proteins (BLASTp, MANUAL)
1. Open NCBI BLAST, choose BLASTp, and paste the five proteins from `representative_proteins.fasta`.
2. Database: RefSeq Select proteins (`refseq_select`) for all five proteins. Other settings: after 2 similar organisms are found, change parameters to exclude their phylum and increase number of hits to 5000.
3. Record annotation, percent identity, query coverage, E-value and hit length for the selected hits.

6) Choose references and the outgroup (MANUAL)
Four references were chosen per representative from the `refseq_select` BLAST hits to cover a range of relatedness (two closely related, two less closely related), with a specific RpoB annotation and high query coverage. Unclassified entries (for example "Actinomycetota bacterium") and an implausible hit were rejected. The outgroup is *Thermus thermophilus* RpoB (PDB 1IW7, chain C), which is clearly RpoB but belongs to a different phylum and has a similar length (1,119 aa), so it aligns well.

7) Build the combined FASTA (MANUAL)
This step was done by hand in notepad.
1. In NCBI Protein, retrieve the accessions in `data/reference_accessions.txt` (Batch Entrez), then Send to, File, FASTA. Save as `downloaded_references.fasta`. It should contain 21 sequences.
2. Open a new plain-text file named `all_sequences_for_alignment.fasta`. Paste in the five proteins from `representative_proteins.fasta`, then the 21 downloaded sequences.
3. Edit every header line (the lines starting with `>`) so that it has no spaces, brackets or other symbols, only letters, numbers, underscores and dots. Use the `full_label` column of `data/name_map.csv`, for example `>G1_QUERY_Lactiplantibacillus_plantarum_seq092`.

8) Protein alignment and tree (phylogeny.fr and iTOL, MANUAL)
1. phylogeny.fr, "A la carte": upload `all_sequences_for_alignment.fasta`. Alignment with MUSCLE; trimming with BMGE; tree with PhyML (7.5). Save the alignment, trimmed alignment and Newick tree in `results/`.
2. iTOL: upload the Newick tree, root on the Thermus sequence, rename the labels, highlight the five representatives (yellow) and the outgroup (red) and export the figure.
