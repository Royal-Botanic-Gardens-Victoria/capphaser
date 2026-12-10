

#remap data without dedupe which will remove paired reads!

remap_captus_reads3.sh -e input-markers/ -r hybphaser-map-reads/ -t 1 -o remapped/ -c mapped_reads_for_cladeassociation/ -T 48 -s namelist.txt

#cappahser expects config in same path as scripts - not my idea!!
cp CapPhaser_config.txt ~/bin/capphaser/
#ln -s /g/data/nm31/bin/capphaser/CapPhaser_config.txt ./CapPhaser_config.txt#####not needed if copy file

#Note, the hybphaser backbone is (weirdly) completey hard coded to expected directory structures and file names - check that every step has completed properly.

Rscript /g/data/nm31/bin/capphaser/a1_collect_data2.R

Rscript /g/data/nm31/bin/capphaser/a2_count_snps2.R

Rscript /g/data/nm31/bin/capphaser/a3_assess_dataset2.R

Rscript /g/data/nm31/bin/capphaser/a4_generate_sequence_lists.R