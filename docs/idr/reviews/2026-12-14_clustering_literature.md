# Best practice for clustering IDRs: literature report

Source: report of an Opus subagent with web and PubMed access, delegated by Claude Sonnet 5.5 session `bfd-wgd-introns` on 2026-12-14. Kept verbatim (headings level unchanged except this header). It is model output. The agent says it read full text for Zarin 2019, Ruff 2025 (GIN), Pritisanac 2026, CAID2 and Sangster 2025, and only abstracts or metadata for the others. Claims marked UNVERIFIED were not confirmed by a source it read. The session did not re-check any citation. Verify a DOI before citing it.

---

## 1. Why alignment clustering fails, and what the field uses instead
- IDR primary sequences are poorly conserved in alignments. Only about 5% of disordered segments are conserved. Standard homology methods cannot annotate IDR function. Source: Zarin et al. 2019, "Proteome-wide signatures of function in highly diverged intrinsically disordered regions", *eLife* 8:e46883, https://doi.org/10.7554/eLife.46883.
- Function is carried by bulk "molecular features" such as charge, composition, repeats and short motifs, and selection keeps these features. The approach is to compare feature values across orthologs against simulated evolution. That simulation keeps short linear motifs (SLiMs) and the local evolutionary rate, but has no constraint on the features (Zarin 2019).
- In Zarin 2019, 17 of the 23 clusters had <1% of IDR pairs with high sequence similarity. This shows the clusters do not come from sequence homology.

## 2. Feature-based tools (each one verified)
- **κ (kappa)**: mixing of oppositely charged residues, from 0 to 1. FCR separates weak from strong polyampholytes. Das & Pappu 2013, *PNAS* 110:13392, https://doi.org/10.1073/pnas.1304749110.
- **Ω (Omega)**: Martin et al. 2016, *JACS*, https://doi.org/10.1021/jacs.6b10272. Zarin 2019 cites it as the source of Omega; the agent read only the title of this paper.
- **CIDER/localCIDER**: a web server and a Python package for high-throughput IDR sequence parameters. Holehouse et al. 2017, *Biophys J* 112:16, https://doi.org/10.1016/j.bpj.2016.11.3200.
- **NARDINI**: computes patterning z-scores against composition-fixed scrambles. It exists because older patterning parameters "are not interoperable across IDPs of different amino acid compositions and lengths." Cohan et al. 2022, *J Mol Biol* 434:167373, https://doi.org/10.1016/j.jmb.2021.167373.
- **NARDINI+/GIN**: a 90-feature z-score vector per IDR. It has 54 composition z-scores against the IDRome background and 36 patterning z-scores against 10^5 scrambles. Ruff et al. 2025, "Molecular grammars of predicted intrinsically disordered regions that span the human proteome", *Cell* 189:323, https://doi.org/10.1016/j.cell.2025.10.019.
- **SHEPHARD**: a Python framework for annotating and analysing proteome-scale data. Its documentation says it does no analysis itself. Ginell, Flynn & Holehouse 2023, *Bioinformatics*, https://github.com/holehouse-lab/shephard (the DOI was taken from PMC10423030 but not opened).
- **ALBATROSS**: predicts Rg, Re, the scaling exponent and asphericity from sequence. It was trained on simulations. Lotthammer et al. 2024, *Nat Methods* 21:465, https://doi.org/10.1038/s41592-023-02159-5.
- **PARROT**: a general bidirectional-RNN framework for training sequence predictors. Griffith & Holehouse 2021, *eLife* 10:e70576, https://doi.org/10.7554/eLife.70576. Note: this is *eLife*, not PLoS ONE.
- **metapredict**: V1 is Emenecker et al. 2021, *Biophys J* 120:4312. V3 is a preprint: Lotthammer et al. 2024, "Metapredict enables accurate disorder prediction across the Tree of Life", bioRxiv, https://doi.org/10.1101/2024.11.05.622168. The authors say it predicts a proteome "in seconds". They applied it to more than 20,000 proteomes. No journal version was found.
- **PLAAC**: scores prion-like composition. Lancaster et al. 2014, *Bioinformatics* 30:2501, https://doi.org/10.1093/bioinformatics/btu310.
- **Mittag/Pappu**: in prion-like domains, Arg is a context-dependent "sticker", Lys weakens sticker interactions, and Asp/Glu reduce phase separation. Bremer et al. 2022, *Nat Chem* 14:196, https://doi.org/10.1038/s41557-021-00840-w (abstract and summaries only).
- **Lindorff-Larsen**: CALVADOS ensembles for 28,058 human IDRs. Compaction correlates with function and localization. Tesei et al. 2024, *Nature* 626:897, https://doi.org/10.1038/s41586-023-07004-5 (abstract only).
- **Moses-lab follow-ups**:
  - FAIDR predicts GO terms from IDR features. Zarin et al. 2021, *eLife* 10:e60220, https://doi.org/10.7554/eLife.60220.
  - The human map uses 144 features. Pritišanac et al. 2026, "A functional map of the human intrinsically disordered proteome", *PNAS* 123, https://doi.org/10.1073/pnas.2604562123.

## 3. Embedding-based approaches
- **"Reverse homology"**: contrastive learning where the model must pick a held-out homolog. The network learned motifs, repeats and bulk features such as charge. Lu et al. 2022, *PLoS Comput Biol* 18:e1010238, https://doi.org/10.1371/journal.pcbi.1010238.
- **ZPS (zero-shot segmentation)**: ProtT5 per-residue embeddings averaged over each segment. It categorized more than 200 UniProt annotation types and found unannotated mitochondrial targeting signals and SYGQ prion-like domains. Sangster et al. 2025, *PLoS Comput Biol* 21:e1012929, https://doi.org/10.1371/journal.pcbi.1012929.
- **Key caveat from Sangster**: IDR and domain segments could also be separated by a one-hot amino acid composition (1-mer) baseline. Composition alone can therefore carry much of what embeddings separate.
- No published benchmark was found that clusters IDRs by pLM embeddings across many proteomes against a composition-matched null.
- The claim that mean-pooled embeddings are biased by length or composition is UNVERIFIED. No source tests it directly.
- Related, but about variant-effect prediction rather than clustering: deep-learning variant-effect tools have lower sensitivity in IDRs. Luppino et al. 2025, *BMC Genomics*, https://doi.org/10.1186/s12864-025-11534-9.

## 4. Clustering methods, choosing k, and nulls
- **Zarin 2019**:
  - Data: 4,646 yeast IDRs.
  - Clustering: hierarchical, average linkage, weighted uncentred correlation (Eisen cosine) distance, chosen to limit the effect of correlated features. Result: at least 23 clusters.
  - Validation: hypergeometric GO test with BH FDR 5%, plus permutation tests.
  - Composition control: k-means (K=25) on amino acid composition z-scores. They then drew random clusters matched for composition.
- **Ruff 2025 (GIN)**:
  - Clustering: k-means on IDRs of length 100–300 (n=4,529) "to limit length-dependent effects" and noise in short IDRs. Remaining IDRs were assigned to the nearest centroid.
  - Choosing k: silhouette "generally flat" over k=10–100. They picked 30 from inertia "to allow for tractability."
  - Robustness: z-scores capped at ±3. A rerun on all IDRs ≥30 aa matched 23 of 30 clusters.
- **Pritišanac 2026**:
  - Longer IDRs accumulate more extreme z-scores. Cosine distance was used to reduce this.
  - Controls: randomized GO assignment gave GO overrepresentation in only 4% of clusters. Average and complete linkage gave consistent results.
  - About 40% of clusters had no GO enrichment.
- **Negative result**: the same evolutionary-signature approach in 7,500+ *Drosophila* IDRs found widespread constraint but "limited evidence of IDR clusters with specific biological functions." Singleton & Eisen 2024, *PLoS Comput Biol* 20:e1012028, https://doi.org/10.1371/journal.pcbi.1012028.
- **Leiden**: guarantees connected communities. Louvain can give badly connected communities (up to 25%) or disconnected ones (up to 16%). Traag et al. 2019, *Sci Rep* 9:5233, https://doi.org/10.1038/s41598-019-41695-z.
- **2-D embeddings (UMAP/t-SNE)**: reduction to 2 dimensions "inevitably induces significant distortion." Use them only for display, not for clustering or inference. Chari & Pachter 2023, *PLoS Comput Biol* 19:e1011288, https://doi.org/10.1371/journal.pcbi.1011288.
- HDBSCAN and mini-batch k-means: no source was verified. Their use for IDRs is UNVERIFIED.

## 5. Scale
- **Proven**:
  - Linclust clusters 1.6 billion sequences at 50% identity in 10 h on one server, in linear time. Steinegger & Söding 2018, *Nat Commun* 9:2542, https://doi.org/10.1038/s41467-018-04964-5.
  - FAISS built a kNN graph over 1 billion vectors in <12 h on 4 GPUs. Johnson, Douze & Jégou, arXiv:1702.08734, https://arxiv.org/abs/1702.08734. The journal venue is UNVERIFIED.
  - metapredict V3 was run on more than 20,000 proteomes (preprint).
- **Plausible only, no IDR-specific evidence found**:
  - Linclust at low identity on IDRs, which align poorly, so it will remove little redundancy.
  - k-mer or minimizer sketching of IDRs.
  - Fitting k-means on a subsample and assigning the rest to centroids. This is the same pattern Ruff used at 24k scale, not at 10^8 scale.

## 6. Disorder predictors and CAID
- **CAID1**: 43 methods, 646 DisProt proteins. The top predictor had F_max 0.483 on full DisProt and 0.792 on DisProt-PDB. Deep learning beat physicochemical methods. Runtime varied by up to 4 orders of magnitude. SPOT-Disorder2, fIDPnn, RawMSA and AUCpreD were consistently in the top five, and their differences were not significant. IUPred2A-long had F1 0.406. Necci et al. 2021, *Nat Methods* 18:472, https://doi.org/10.1038/s41592-021-01117-3.
- **CAID2**:
  - "None of the methods performed well on both" Disorder-NOX and Disorder-PDB.
  - AlphaFold-pLDDT and AlphaFold-RSA do well on Disorder-PDB but are not in the top 10 by APS on NOX. AlphaFold "is better at detecting absence of order."
  - Dispredict3 had the best AUC on NOX. SPOT-Disorder2 and AlphaFold-rsa stand out on NOX F_max.
  - Runtime is inversely related to accuracy. ESpritz is about 3% lower in AUC at about 100× less compute.
  - Source: Del Conte et al. 2023, *Proteins* 91:1925, https://doi.org/10.1002/prot.26582.
- flDPnn (*Nat Commun* 2021, https://doi.org/10.1038/s41467-021-24773-7) and IUPred3 (*NAR* 2021, https://doi.org/10.1093/nar/gkab408) exist as described.
- **Predictor choice changes IDR calls**: Ruff 2025 got 24,508 human IDRs from MobiDB and 28,864 from AlphaFold RSA.
- **Minimum length**:
  - ≥30 aa: Zarin 2019 (DISOPRED3) and Ruff 2025. Ward et al. 2004 (*J Mol Biol*, https://doi.org/10.1016/j.jmb.2004.02.002) is widely cited for the >30 aa threshold.
  - ≥20 aa: MobiDB-lite 4.0 (Mehdiabadi et al. 2025, *Bioinformatics*, https://doi.org/10.1093/bioinformatics/btaf297).
  - The stated reason in Ruff is noise in short IDRs. A formal justification of the 30-aa cut-off is UNVERIFIED.
- A survey of 128 predictors reports that protein-language-model methods outperform older methods. Wang et al. 2026, *Cell Mol Life Sci*, https://doi.org/10.1007/s00018-026-06087-3.

## 7. Validation and controls
- **Used in published work**:
  - GO and phenotype enrichment with hypergeometric or Fisher tests and BH correction (Zarin, Ruff).
  - Held-out protein-level cross-validation: AUC ≥0.7, PPV ≥0.35 for 146 GO terms (Pritišanac).
  - Localization (Human Protein Atlas), DepMap fitness correlations, and imaging (Ruff).
  - BioGRID interaction partners (Pritišanac).
- **Taxon confound**: absolute feature values of phase-separating proteins "differ markedly across taxa." Shifts relative to each taxon's own proteome background are conserved. Benchmarks need taxonomy-aware, disorder-matched negatives. Hou et al. 2026, *Genome Biol*, https://doi.org/10.1186/s13059-026-04164-1.
- **Databases that exist**:
  - DisProt (2026 NAR update, https://doi.org/10.1093/nar/gkaf1175).
  - PhaSepDB 3.0 (https://doi.org/10.1093/nar/gkaf973).
  - MobiDB-lite (above).
  - DrLLPS: UNVERIFIED (not confirmed by the search).

## 8. Read first (ranked)
1. Zarin 2019 *eLife*. This is the template for features plus an evolutionary null, clustering, and composition-matched permutation controls.
2. Ruff 2025 *Cell* (GIN). Shows scramble-based z-scores, length restriction, k selection and robustness checks at proteome scale.
3. Pritišanac 2026 *PNAS*. Shows the human-scale map, held-out GO prediction, randomized-GO control and the length/z-score bias.
4. Singleton & Eisen 2024 *PLoS CB*. A negative result: constraint does not guarantee functional clusters.
5. Del Conte 2023 *Proteins* (CAID2). Predictor choice, the effect of the reference set, and runtime trade-offs.
6. Cohan 2022 *JMB* (NARDINI). Why patterning metrics need composition-matched nulls.
7. Sangster 2025 *PLoS CB*. The embedding route, with a composition baseline.
8. Hou 2026 *Genome Biol*. Taxon and disorder confounds in cross-taxon comparison.

## What this means for a plan (proposals only, not facts)
1. Fix one predictor and threshold before analysis. metapredict V3 is the fast candidate, but its CAID ranking is not verified here. Run a second predictor on a stratified subsample and report how much the IDR calls agree.
2. Set a minimum IDR length (proposed ≥30 aa). Cluster within length bins, or restrict to a band like Ruff's 100–300 aa, then assign the rest to the nearest centroid.
3. Use a feature representation: composition, FCR, NCPR, κ, Ω, hydropathy, a complexity score, PLAAC, and NARDINI-style scramble z-scores. Normalize per genome or clade, following Hou 2026.
4. Do not deduplicate redundant IDRs (for example with linclust) before choosing representatives. Instead, sample representatives balanced by taxon, so large clades do not dominate the result.
5. Fit k-means or a Leiden kNN graph on a subsample of about 10^5–10^6 IDRs (an untested size). Assign all IDRs with FAISS. Pre-register a k range and run bootstrap and seed stability.
6. Required nulls:
   - Composition-preserving shuffles. Clusters must show patterning signal beyond them.
   - A composition-only k-means baseline. Report the gain over it.
   - Length-matched and genome-GC-matched random clusters.
   - Randomized GO labels.
7. Validate on held-out taxa and proteins: GO/Pfam enrichment and localization. Check *S. cerevisiae* IDRs against the Zarin 2019 clusters.
8. Use embeddings (ESM/ProtT5) only as a secondary arm, compared against the composition baseline.

**Open risks**
- Genome-wide amino acid bias from GC content or codon usage may drive the clusters.
- Gene-model errors across 24,000 assemblies will add false IDRs.
- Fungal IDR clusters may not map to function, as in Drosophila.
- Predictor bias across clades has not been benchmarked for fungi.
- Without orthologs, there is no evolutionary-signature signal, only single-sequence features.
