#!/bin/bash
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
