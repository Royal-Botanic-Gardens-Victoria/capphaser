2_extract_mapped_reads2.sh -b /g/data/dy44/r23_ferns_phylogenomics/capphaser_project/mapped_reads_for_cladeassociation/ -o /g/data/dy44/r23_ferns_phylogenomics/capphaser_project/clade_ass/mapped-reads/

cp /g/data/nm31/bin/HybPhaser/config.txt ./

2a_prepare_bbsplit_script.R 

2b_collate_bbsplit_results.R

3a_prepare_phasing_script.R
