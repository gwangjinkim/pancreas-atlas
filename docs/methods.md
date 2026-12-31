# The pancreas shortlist

**Which ranking finds genes with an islet expression profile given a whole-pancreas shortlist?** An original exploratory comparison using two public bulk RNA-seq panels, aggregated human scRNA-seq and a static AI embedding benchmark.

[Open the interactive analysis](docs/index.html) · [Gene data](results/genes.csv) · [Robustness checks](results/checks.json) · [Input URLs and checksums](manifest.json)

## The result depends on the number of genes you can review

Given the HPA pancreas-peak pool, bulk specificity retrieves zero islet hits at 25. Twenty of those 25 favour acinar cells by the analogous rule. Switching to Geneformer recovers three. An exploratory pituitary to salivary gland expression ratio recovers six.

Ranker | First 10 | First 25 | First 50 | First 100 | Acinar at 25 | Average precision | GTEx pool at 25 | Legacy labels at 25
---|---:|---:|---:|---:|---:|---:|---:|---:
HPA | 0 | 0 | 1 | 5 | 20 | 0.04774 | 0 | 0
GTEx | 0 | 0 | 4 | 4 | 22 | 0.04257 | 0 | 0
Geneformer | 3 | 3 | 4 | 5 | 9 | 0.11572 | 1 | 3
Gland ratio | 2 | 6 | 8 | 10 | 8 | 0.18132 | 3 | 5
Bulk neighbours | 0 | 4 | 9 | 10 | 4 | 0.11926 | 2 | 4
Geneformer 316M | 2 | 3 | 5 | 10 | 9 | 0.15488 | 0 | 2

Only 16 of 395 candidates meet the default islet rule. A random set of 25 would average 1.01 hits under uniform sampling. The last two columns change one thing at a time: the bulk shortlist (GTEx, 9 hits among 514) or the single-cell reference (HPA v23 using the original pool). Neither is fully independent replication. The top-10 advantage for Geneformer disappears with GTEx candidates. At 50 the ordinary tissue-neighbour score moves ahead in HPA.

**Interpretation.** Whole-organ specificity often favours acinar digestive functions. One possible reason the ratio works here is that it contrasts an endocrine gland with a digestive exocrine gland. This analysis cannot establish a mechanism, a disease effect, a clinical target or a beta-cell-specific profile. The ratio was an exploratory addition after the initial analysis. The model comparison is descriptive and uses a small number of positive genes. Rank choices and thresholds were not preregistered. The comparison does not establish a general winner.

## Rebuild

Tested with Python 3.12.14, NumPy 2.3.5 and curl on macOS. Run from the repository root.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python analysis.py
python verify.py
```

Open docs/index.html directly or use GitHub Pages from main /docs. The precomputed explorer also works offline. Use the CSV for checking individual values. The first run downloads roughly 190 MB of public files to data/. If a server replaces an archive, the pipeline fails closed on changed SHA-256. Retrieve a matching archived copy or treat a newer snapshot as a separate version. For offline use copy the seven verified files into data/. Original archives and model weights are excluded from Git.

## Inputs

- [Human Protein Atlas tissue data](https://www.proteinatlas.org/humanproteome/tissue/data). Panel A is HPA bulk RNA-seq (40 tissues). Panel B is GTEx bulk RNA-seq summarized by HPA (28 groups). Both use normalized nTPM. Donors are not matched across assays.
- [HPA single cell type data](https://www.proteinatlas.org/humanproteome/single+cell/single+cell+type/data). Human pancreas source listed by HPA: [GSE221237](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE221237). The three aggregate profiles in rna_single_cell_type.tsv.zip are in nCPM. The original study enriched endothelial cells. These are published gene-level profiles from processed scRNA-seq. I did not realign reads, recluster cells or model donor-level uncertainty. Ambient RNA and sample enrichment may influence the profiles. Expression values cannot be read as cell fractions.
- [HPA v23](https://v23.proteinatlas.org/about/download) changes the reference to pancreatic endocrine, exocrine glandular and ductal summaries (nTPM). Definitions and units differ. Use this as a sensitivity check only.
- [Geneformer model card](https://huggingface.co/ctheodoris/Geneformer), [pinned checkpoint](https://huggingface.co/ctheodoris/Geneformer/blob/1f7fbae4e469a5f4f1af8c111a529cfe1b3829f5/Geneformer-V2-104M/model.safetensors). Only the little-endian float32 input embedding matrix is fetched via HTTP byte range 12618888-74903687 (inclusive) derived from the safetensors header for bert.embeddings.word_embeddings.weight. Its shape is 20275 × 768. V2 was pretrained on approximately 104 million single-cell transcriptomes. This analysis uses frozen gene vectors and cosine similarities. It does not run the transformer on individual cells, retrain a model or use a chatbot to generate ranks. Pretraining could include overlapping experiments or known gene associations.

A second, larger [V2-316M checkpoint](https://huggingface.co/ctheodoris/Geneformer/blob/1f7fbae4e469a5f4f1af8c111a529cfe1b3829f5/Geneformer-V2-316M/model.safetensors) uses the same vocabulary and anchors with a 20275 × 1152 embedding table (inclusive range 18928408–112355607). It tied the 104M model at 25 in the main analysis, but had zero top-25 hits in the alternative GTEx pool. All other references to Geneformer alone in the results table and jackknife mean V2-104M. Each model contributes gene-level features. Only the similarity scoring runs locally.

## Scoring and evaluation

1. Inner join Ensembl IDs from the three HPA summaries and model vocabulary. Require all tissue groups and a pancreas value of at least 1 nTPM in both panels. Exclude all 16 seed symbols. 12317 rows pass. For the selected source keep genes whose expression in pancreas equals or exceeds every other tissue in that panel. The union of the pools contains 689 rows. HPA and GTEx scores use (pancreas + 1)/(max other tissue + 1).
2. Islet seeds: INS GCG SST PPY IAPP PCSK1 ISL1 PAX6. Acinar seeds: PRSS1 PRSS2 CPA1 PNLIP AMY2A CELA3A CTRB1 CTRB2. Geneformer uses mean cosine to the first set minus mean cosine to the second. The bulk neighbour score uses the same formula on centred log(1+nTPM) vectors over all 27 non-pancreas GTEx groups. The gland score is (pituitary + 1)/(salivary gland + 1) using GTEx nTPM. The methods have different prior information. None use the single-cell values as ranking features. This does not constitute a blinded benchmark.
3. An atlas hit requires islet ≥10 nCPM and islet ≥2 × max(acinar, duct). The acinar count uses the analogous rule. Others include weak, mixed and ductal profiles. Restriction to three populations does not imply specificity across all cells. Compare 2× and 5× and expression-floor variants in the JSON file. The counts are genes, not independent patients. Closely related families can dominate.
4. Sort decreasing by score, then ascending by Ensembl ID. Average precision sums recall increments times precision, grouping equal scores at their final rank. The browser uses ten-decimal cosine scores. The gene table shows HPA pancreas expression even when the candidate filter is GTEx.
5. The seed jackknife removes each exemplar in order from its similarity average while excluding all 16 from evaluation. Geneformer recovers 2–4 islet hits at 25 in the primary pool. This tests that score's dependence on example choice.

## Reuse and attribution

analysis.py rebuilds results/genes.csv and results/checks.json and creates docs/profiles.js. The first six CSV fields describe gene identity and tissue signals. The next three are current single-cell values, followed by Geneformer, two GTEx gland values, their smoothed ratio, the bulk score, Geneformer 316M score and three v23 columns. The site computes its counts from the included rows. verify.py checks parity against results without a network connection.

Expression values and annotations adapted from the [Human Protein Atlas](https://www.proteinatlas.org/about/licence), CC BY 4.0 with third-party terms as applicable, and GTEx. [Geneformer](https://huggingface.co/ctheodoris/Geneformer) model metadata lists Apache 2.0. MIT applies to the original code only. Exploratory portfolio work, not a peer-reviewed discovery.

## Publish this project

Unpack the source archive, including its .github folder, into an empty repository. Keep the processed CSV, verification outputs and docs directory in Git. Run python3 verify.py, then push main to your own remote. Enable GitHub Pages from main /docs to publish the explorer only. The separate consulting site ZIP contains a copy with links to the booking section. Deploy it separately if you want pricing and booking. Keep the outreach workbook and other private files outside both repositories.

## Audit log

I explored both the full detected gene set and pancreas-peak subsets, inspecting early ranks at 10, 25, 50 and 100. I then tried pituitary expression alone, brain and salivary expression and the pituitary-to-salivary ratio, keeping the ratio and the full tissue-neighbour approach for the case study. The initial result was visible when choosing follow-up scores. This gives the exploratory baseline a selection advantage. No statistical superiority test was performed. A separate single-cell cohort scored under a frozen rule would make a stronger next benchmark.

The applicable marker criterion uses the maximum of the two comparator profiles, not their mean. The current HPA profile is a cell-type aggregate, so this study assesses relative expression, not a fraction of positive cells. In the main pool a gene may also be expressed elsewhere in the body. The gene list is not a medical test.

The data archive hashes and resolved checkpoint identifiers in manifest.json determine the input snapshot. With the provided script I replayed both models with fresh public downloads, compared the generated gene table, JSON checks and browser data byte for byte, and verified the included outputs. No files need to be sent to a cloud AI service.
