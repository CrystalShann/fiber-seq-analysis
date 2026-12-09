# Archived THP-1 CAGE preparation

- `cage_consensus_thp1.sh`: downloads three FANTOM5 THP-1 CTSS replicates, retains positions present in all three, sums their tag counts, and adds nearest-gene/dominant-site annotations.

Input gene annotation: `/project/spott/cshan/annotations/TSS.gencode.v49.bed`; replicate URLs are specified in the script. Outputs go to `/project/spott/cshan/fiber-seq/macrophage_project/annotations/fantom5_thp1/`, including `THP1.consensus.CAGE_peaks.dominantPerGene.bed.gz`.

Run `bash code/nucleosome_positioning/archive/cage_consensus_thp1.sh` from the project root when rebuilding this annotation. The topic-model notebooks use the resulting dominant CAGE TSSs.
