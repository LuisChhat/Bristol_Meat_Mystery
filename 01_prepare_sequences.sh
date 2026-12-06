#!/bin/bash
# Copies the 100 FASTA files from the eight outlet folders into one folder
# (prepared_sequences/) and puts the outlet name at the start of every header,
# e.g. ">seq092" becomes ">outlet_08_seq092".
#
# Run this in Git Bash from the folder that contains "sequences_by_outlet/"
# (the unzipped data):   bash scripts/01_prepare_sequences.sh

mkdir -p prepared_sequences

cd sequences_by_outlet || exit 1
for outlet in outlet_*; do
    cd "$outlet" || exit 1
    for file in *.fasta; do
        sed "s/^>/>${outlet}_/" "$file" > "../../prepared_sequences/$file"
    done
    cd ..
done
cd ..

# Checks: should print 100, then the first few renamed headers
ls prepared_sequences | wc -l
grep '>' prepared_sequences/*.fasta | head
