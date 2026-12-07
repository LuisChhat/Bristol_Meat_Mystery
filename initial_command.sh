unzip sequences_by_outlet_.zip
mkdir prepared_sequences
cd sequences_by_outlet
for outlet in outlet_*; do cd $outlet; for file in *.fasta; do sed "s/^>/>${outlet}_/" $file > ../../prepared_sequences/$file; done; cd ..; done
cd "C:/Users/eb26296/OneDrive - University of Bristol/MysteryMeat/"
ls prepared_sequences | wc -l
grep '>' prepared_sequences/*.fasta | head
