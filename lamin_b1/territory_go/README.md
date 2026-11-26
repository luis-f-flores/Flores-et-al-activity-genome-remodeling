# LAD territory Gene Ontology analysis

This workflow assigns genes by TSS overlap to gained and lost LAD territory using the existing shared-HMM calls. The reference and target groups each contribute two libraries per selection. Every within-condition pair is evaluated, with one fixed background of 8,462 genes having one-to-one Ensembl–Entrez mappings.

Run the scripts in this order:

1. `prepare_annotations.R GENE_LINKS ANNOTATIONS` derives the mapping and GO annotations directly from `b1_pairwise_inputs/tables/64_gene_GO_links.tsv`. It does not require regional differential-binding tests.
2. `prepare_inputs.py --signals SIGNALS --states STATES --gene-links GENE_LINKS --annotations ANNOTATIONS --output RUN` builds gained/lost territories and TSS gene sets. Signals are `b1_select_hmm/b1_signal_vectors.npz`; states are `b1_select_hmm/selected_decoded.npz`.
3. `test_territory_go.R RUN` applies the established BP and CC enrichment tests with clusterProfiler 4.6.2, org.Mm.eg.db 3.16.0 and GO.db 3.16.0. The original P, adjusted-P and q-value cutoffs are 0.05, gene-set sizes are 10–500, and redundant terms are grouped with `simplify(cutoff=0.7)`.
4. `summarize_consistency.py --input RUN` identifies terms passing the original cutoffs in every balanced pair selection. Library-pair selections are overlapping sensitivity comparisons, not independent biological replicates.
5. `group_consistent_terms.R RUN` groups consistently significant CC terms once using the same Wang-similarity rule. Representatives are ranked by their largest pair-specific adjusted P value, with at most five per direction.
6. `plot_go.py --input RUN --output FIGURES` draws the retained bicuculline-versus-TTX panel and writes its numerical display table. Dot positions and sizes are median gene ratios and counts across selections; colors use the largest adjusted P value.

The all-library union is retained as a reference calculation, and the full tables contain all tested contrasts. The final main-figure plot shows only the bicuculline-versus-TTX comparison. Territory membership does not itself constitute a test of differential binding.
