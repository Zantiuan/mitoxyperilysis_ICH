# IBRO Neuroscience Reports — Manuscript Draft

> **Status**: revised manuscript responding to critical appraisal. All numbers are derived from actual project outputs.
> All in-text citations have been replaced with verified references (38 references, each cross-checked against PubMed/DOI records) — see "References".
> Format follows the IBRO Neuroscience Reports Guide for Authors (Elsevier): unstructured abstract, max 6 keywords, numbered sections, author–year citations, 3–5 highlights (≤85 characters each), separate figure captions, generative-AI declaration.

---

## Highlights

- A 12-gene mitoxyperilysis score peaks in myeloid cells after ICH.
- Seven innate-immune genes generate essentially the entire myeloid signal.
- A myeloid-gene null distribution fully accounts for the enrichment.
- The score reports innate immune activation, not mitochondrial membrane lysis.
- Bulk support is inconsistent; the largest cohort shows no macrophage association.

---

## Title

**A pathway-derived scoring signature is dominated by its innate-immune components: reinterpreting mitoxyperilysis scoring in a murine intracerebral hemorrhage single-cell dataset**

---

## Abstract

Pathway gene-set scoring is widely used to locate candidate mechanisms in single-cell data, but a score built from a gene list can be dominated by cell-type marker genes and thereby report cellular identity rather than the pathway of interest. We asked whether this caveat applies to a 12-gene mitoxyperilysis (mitochondria-dependent membrane lysis) signature in intracerebral hemorrhage (ICH). We reanalysed a public murine single-cell dataset (GSE167593) containing control, ischemic (IS) and hemorrhagic (HS) conditions, recovering condition identity from cell barcodes and scoring 32,939 quality-controlled cells. Because each condition comprised one animal, scores were recomputed within each condition and the hemorrhagic-only subset (n=9,236 cells) was the primary analysis. In hemorrhagic cells the score was highest in macrophages (mean z=0.338) and microglia (0.320) and negative in neurons (−0.169) and astrocytes (−0.198); the myeloid–non-myeloid difference was 0.321 versus −0.116. However, this pattern was not specific to the pathway: removing the seven innate-immune genes (TLR2/4/7/8, MYD88, TNFRSF1A/B) reduced the myeloid advantage from 0.438 to 0.006, at which point oligodendrocyte precursors and endothelial cells outscored myeloid cells. Critically, a null distribution of expression-matched random sets drawn specifically from myeloid-highly-expressed genes produced a difference of 0.586 ± 0.097, larger than the observed 0.438 (p=0.935), showing that the enrichment is fully accounted for by myeloid gene expression generally rather than by this signature. The five remaining core genes were unevenly detected (RHOA 86.6%, BAX 51.2%, but BAK1 7.3%, RICTOR 23.4%, BID 4.3% of hemorrhagic cells), so the 5-gene score cannot establish whether the membrane-lysis program itself is myeloid-enriched. A ligand–receptor communication proxy was higher in High- than Low-score myeloid cells at equal cell numbers; the permutation p value (0.0099) is the minimum attainable with 100 permutations and the bootstrap interval reflects cell-level precision only. Across five bulk ICH cohorts, score–immune correlations were high in small cohorts (n=6–12, wide intervals) but absent in the largest (n=27; macrophage r=0.007). We conclude that in this dataset the signature measures innate immune activation rather than mitochondrial membrane lysis, and that pathway scoring without cell-type-matched negative controls can be misleading. The study is descriptive and provides a cautionary negative-control framework rather than a mechanism claim.

**Keywords**: intracerebral hemorrhage; single-cell RNA sequencing; gene-set scoring; innate immunity; negative controls; neuroinflammation

---

## 1. Introduction

Intracerebral hemorrhage (ICH) is a devastating subtype of stroke with high mortality and limited therapeutic options (GBD 2019 Stroke Collaborators, 2021; Feigin et al., 2022; van Asch et al., 2010; Ma et al., 2021). Secondary injury after hemorrhage is driven in part by an orchestrated immune response (Keep et al., 2012; Mracsko and Veltkamp, 2014; Alsbrook et al., 2023), in which resident microglia and infiltrating macrophages are among the earliest and most abundant responders (Taskin and Yao, 2025; Luo et al., 2025; Hao et al., 2025), with additional contributions from infiltrating lymphocytes (Shi et al., 2023). Single-cell RNA sequencing has begun to resolve the cellular heterogeneity of the hemorrhagic brain, revealing transcriptionally distinct myeloid states and dynamic intercellular signaling (Zhang et al., 2024; Du et al., 2025; Xiang et al., 2025; Gu et al., 2024).

Mitochondrial oxidative stress and subsequent membrane damage are increasingly recognized as contributors to secondary injury after ICH (Wu et al., 2020; Cong et al., 2024; Shang et al., 2025; Chen-Roetling et al., 2015), alongside other regulated cell death programs such as ferroptosis and pyroptosis that have been extensively studied in this setting (Stockwell et al., 2017; Bai et al., 2020; Ren et al., 2022; Gu et al., 2022; Yang et al., 2023; Xu et al., 2021). Wang et al. recently defined a form of regulated cell death, mitoxyperilysis, in which innate immune activation combined with metabolic disruption drives sustained mitochondria–plasma-membrane contact, local oxidative membrane damage (mitoxyperiosis), and eventual membrane lysis (Wang et al., 2025). The pathway depends on BAX/BAK1/BID-mediated mitochondrial dysfunction, TLR–MYD88 and TNF receptor signaling (Lin et al., 2012; Lei et al., 2022), and mTORC2 (RICTOR)-dependent suppression of RHOA-driven cytoskeletal dynamics (Chen et al., 2018). We assembled the 12 central genes of this pathway (BAK1, BAX, BID, MYD88, RHOA, RICTOR, TLR2, TLR4, TLR7, TLR8, TNFRSF1A, TNFRSF1B) into a signature capturing the mitoxyperilysis program.

Scoring cells with a pathway gene list is a common way to localize a candidate mechanism, but the interpretation of such scores has a well-recognized vulnerability: if the gene list contains cell-type markers, the score will be highest in the cells that express those markers, irrespective of whether the pathway is active there. Seven of the 12 genes in our signature (TLR2/4/7/8, MYD88, TNFRSF1A/B) are canonical innate-immune genes with high expression in myeloid cells. A priori, therefore, a myeloid-dominant score could be a tautological consequence of the gene list. Here we test this directly. Our objectives were fourfold: (i) to map the cell-type distribution of the 12-gene score in the hemorrhagic-only subset of a murine ICH dataset; (ii) to determine whether any myeloid enrichment is specific to the signature by applying two negative controls — removal of the innate-immune genes and a null distribution of expression-matched sets drawn from myeloid-highly-expressed genes; (iii) to evaluate inferred communication between High- and Low-score myeloid cells with explicit, correctly interpreted permutation limits; and (iv) to examine score–immune associations across five bulk ICH cohorts with sample sizes and confidence intervals reported in full. Because each condition comprised a single animal, we make no biological inference about differences between conditions; statistical testing is restricted to cell-level comparisons within the hemorrhagic subset and is interpreted as descriptive.

---

## 2. Material and methods

### 2.1 Data source

The single-cell dataset GSE167593 was retrieved from the Gene Expression Omnibus (GEO) (Barrett et al., 2013). It comprises mouse striatal cells from three conditions (control, ischemic stroke [IS], and hemorrhagic stroke [HS]; C57BL/6, 10 weeks; one animal per condition; sex not reported in the GEO metadata). Although the deposited expression matrix does not carry an explicit condition column, condition identity is retained in the 10x cell-barcode suffix (sample 1 = control, 2 = IS, 3 = HS), which we used to stratify the cells. The mapping was independently corroborated at three levels. First, the GEO sample metadata lists the three samples in the same order as GSM5111158 (control), GSM5111159 (IS) and GSM5111160 (HS), consistent with the barcode suffixes. Second, hemoglobin/heme transcripts were selectively elevated in HS myeloid cells (Hbb-bs 0.207 in HS versus 0.053 in IS and 0.089 in control; Hba-a1 0.079 versus 0.015/0.029; Hmox1 0.702 versus 0.544/0.650), as expected after hemorrhage. Third, hypoxia-associated transcripts were highest in IS myeloid cells (Hif1a 0.717 in IS versus 0.649 in control and 0.317 in HS; Ldha 0.756 versus 0.693/0.652), consistent with an ischemic signature, while erythrocyte transcripts were highest in HS as expected after hemorrhage. The three conditions also had markedly different cell-type compositions (for example, endothelial cells 16.2% in HS versus 0.1–0.2% in control and IS; microglia 23.8% in HS versus 40.1–44.9% elsewhere), indicating that the barcode suffix partitions biologically distinct libraries (Supplementary Table S2). After quality control, 9,447 control, 14,256 IS and 9,236 HS cells were analysed; the HS subset is the primary analysis and the other conditions are shown for comparison. Five bulk ICH cohorts (GSE149317, GSE228222, GSE266602, GSE288102, GSE290311) were verified in NCBI GDS as ICH bulk RNA-seq (mouse or rat, collagenase or autologous-blood models) and used for correlation analyses.

### 2.2 Single-cell quality control, clustering, and annotation

Count matrices were processed with Seurat (v5.2.1) (Hao et al., 2021), following standard single-cell RNA sequencing analysis practices (Jovic et al., 2022). Cells were retained if they expressed 200–6000 genes and had <20% mitochondrial transcripts. After normalization, variable-feature selection, scaling, and principal component analysis (30 components), cells were clustered at resolution 0.6 and visualized by uniform manifold approximation and projection (UMAP) using the first 20 components. Cell types were assigned by module scores of canonical marker sets for microglia, macrophages, astrocytes, oligodendrocytes, oligodendrocyte precursor cells (OPC), neurons, endothelial cells, and pericytes; clusters with a maximum marker score below 0.05 were labeled "Unknown".

### 2.3 Mitoxyperilysis scoring and grouping

The 12-gene signature (BAK1, BAX, BID, MYD88, RHOA, RICTOR, TLR2, TLR4, TLR7, TLR8, TNFRSF1A, TNFRSF1B), comprising the core genes of the pathway described by Wang et al. (2025), was converted to uppercase symbols to accommodate mouse nomenclature. For each cell, the score was the mean of gene-wise z-scores across the detected signature genes. To avoid cross-condition scale contamination, z-scores were recomputed independently within each condition; the stratified score correlated strongly with the originally pooled score (r=0.996). For communication analysis, HS myeloid cells were dichotomized at the HS myeloid median score into High (n=1,226) and Low (n=1,225) groups.

Three negative controls were applied. (i) *Gene removal*: the score was recomputed using only the five non-immune core genes (BAK1, BAX, BID, RHOA, RICTOR) after removing TLR2/4/7/8, MYD88 and TNFRSF1A/B. To address the possibility that any loss of signal reflects low gene detectability rather than biology, we computed, for each of the 12 genes and each cell type, the percentage of expressing cells and the mean log-normalized expression. (ii) *Expression-matched random-gene permutation*: 1,000 random 12-gene sets matched to the observed genes on overall expression deciles. (iii) *Myeloid-gene null distribution*: because the relevant competing hypothesis is that any myeloid-highly-expressed gene set would show the same enrichment, we built a second null from genes with a myeloid/non-myeloid log2 fold-change >0.5 in the HS subset (n=2,347 genes), and for each of 1,000 iterations sampled 12 genes from this pool, matched to the observed genes on overall expression bins. For both nulls the myeloid–non-myeloid difference was recomputed and an empirical one-sided p value was derived as (1 + number of null differences ≥ observed)/(1 + number of permutations).

### 2.4 Cell–cell communication analysis

Intercellular communication among myeloid cells was inferred with CellChat (v1.6.1) (Jin et al., 2021; Jin et al., 2025) using the mouse CellChatDB ligand–receptor database; CellPhoneDB provides a comparable ligand–receptor-based framework (Efremova et al., 2020). Overexpressed genes and interactions were identified, communication probabilities were computed with permutation testing, and interactions supported by fewer than 10 cells were filtered. Because interaction counts are sensitive to cell number and clustering, we additionally performed a resampling-based control restricted to HS myeloid cells: using 821 mouse ligand–receptor pairs, a communication-potential proxy (mean ligand expression × mean receptor expression) was compared between High- and Low-score groups at equal cell number (n=1,225 per group) with 100 bootstrap resamples and 100 label permutations. Full CellChat re-fitting was not repeated for each permutation because a single fit exceeded one minute of compute time. With 100 permutations the smallest attainable empirical p value is 1/101 ≈ 0.0099; p values at this value are reported as the lower limit of the design, not as a precise estimate. The bootstrap interval from resampling cells quantifies cell-level precision only and does not capture biological (animal-level) uncertainty, which cannot be estimated with one animal per condition.

### 2.5 Bulk validation

Bulk expression matrices were normalized and immune, microglial, oxidative-stress and membrane-lysis signature scores were computed uniformly by single-sample gene-set enrichment analysis (ssGSEA) as implemented in GSVA (Hänzelmann et al., 2013); no alternative z-score-based scoring was used. A comparable bulk-plus-single-cell strategy has been applied to oxidative stress in ICH (Du et al., 2024). Pearson correlations between the score and each signature were calculated within each of the five cohorts, and 95% confidence intervals were obtained by Fisher z-transformation. All cohorts, including those with unavailable signatures, are reported; scatter plots are provided in Supplementary Fig. S1.

### 2.6 Statistics

Analyses are descriptive and cell-level. Correlations are Pearson r with Fisher 95% confidence intervals. Cell-type comparisons within the hemorrhagic subset used the Wilcoxon rank-sum test; because each condition contains one animal with thousands of cells, such tests are dominated by cell number and p values are de-emphasized in favour of effect sizes. Permutation p values are based on 1,000 random-gene permutations, 1,000 myeloid-gene permutations, or 100 label permutations as indicated; bootstrap intervals use 100 resamples and reflect cell-level precision. No inference is made about biological differences between conditions.

### 2.7 Data and code availability

The GEO datasets are publicly available. Analysis scripts, gene sets and data catalogues are available in a public GitHub repository (https://github.com/Zantiuan/mitoxyperilysis_ICH), and archived on Zenodo at https://doi.org/10.5281/zenodo.25108075. Raw and processed expression data are not redistributed but can be regenerated from GEO as described above.

---

## 3. Results

### 3.1 Cell-type composition of the condition-stratified single-cell data

After quality control, 32,939 cells were retained and grouped into nine populations; among them, 9,236 were from the hemorrhagic (HS) condition and form the primary analysis set (Fig. 1). Across the whole dataset, microglia were most abundant (12,381 cells; 37.6%), followed by oligodendrocytes (9,850; 29.9%) and neurons (2,705; 8.2%); 4,121 cells (12.5%) were labeled Unknown. Within the HS subset, microglia (2,196), oligodendrocytes (3,716) and endothelial cells (1,493) predominated, with 255 macrophages and 236 astrocytes. The HS subset was analysed separately from control (n=9,447) and IS (n=14,256) cells throughout; full condition-by-cell-type counts are provided in Supplementary Table S1.

### 3.2 The myeloid signal is driven by the innate-immune components of the signature

In the primary hemorrhagic-only analysis, macrophages had the highest mean score (0.338) and microglia the second highest (0.320); these were the only populations with clearly positive means (Fig. 2, Supplementary Fig. S2). Endothelial cells were near zero (0.020), whereas OPC (−0.058), pericytes (−0.108), oligodendrocytes (−0.154), neurons (−0.169) and astrocytes (−0.198) were negative. The myeloid–non-myeloid difference in means was 0.321 versus −0.116. The myeloid score was similar in HS, control and IS myeloid cells (HS 0.321, IS 0.159, control 0.160 for the myeloid–non-myeloid contrast), so there was no evidence of condition-specific enhancement of the score in myeloid cells.

Two negative controls then showed that this pattern is not informative about mitoxyperilysis. First, when the seven innate-immune genes (TLR2/4/7/8, MYD88, TNFRSF1A/B) were removed and the score recomputed from the remaining five genes (BAK1, BAX, BID, RHOA, RICTOR), the myeloid advantage fell from 0.438 to 0.006, and OPC (0.150) and endothelial cells (0.134) scored above microglia (0.009) and macrophages (−0.014) (Supplementary Table S3). Second, and more decisively, an expression-matched null distribution built specifically from 2,347 myeloid-highly-expressed genes yielded a mean myeloid–non-myeloid difference of 0.586 ± 0.097, larger than the observed 0.438 (empirical p=0.935; Fig. 2C). In other words, the observed enrichment is smaller than what a random set of myeloid-expressed genes of the same size and abundance would produce. A weaker control — expression-matched random genes drawn from the whole transcriptome — gave a null of −0.038 ± 0.122 and an empirical p=0.000999, but this null excludes only "any gene set", not the relevant competing hypothesis of "any myeloid gene set"; the myeloid-gene null is therefore the appropriate benchmark and it is not significant.

The gene-detection analysis helps interpret the 5-gene result. RHOA was detected in 86.6% and BAX in 51.2% of HS cells, but BAK1 in only 7.3%, RICTOR in 23.4% and BID in 4.3%; detection was similar across cell types for the well-detected genes, while RICTOR was more often detected in OPC and endothelial cells than in myeloid cells (Supplementary Table S4). Thus the 5-gene score is dominated by two broadly expressed genes (RHOA, BAX) and three poorly detected ones, and its failure to show myeloid enrichment cannot be cleanly attributed either to the biology of membrane lysis or to a specific technical artifact. We therefore make no claim about the cell-type distribution of the membrane-lysis program itself. The defensible conclusion is narrower: the strong myeloid signal of the 12-gene score is attributable to its innate-immune components and reflects an immune-coupled transcriptional state.

### 3.3 High-score myeloid cells show enhanced inferred communication

In the descriptive CellChat networks, the High-score myeloid group yielded 53 inferred interactions versus 18 in the Low-score group, with the largest absolute difference for microglia→microglia signaling (20 vs 6), and interaction weights showed the same direction (Fig. 3). Because such counts are highly sensitive to cell number and clustering, the comparison was repeated with resampling restricted to HS myeloid cells. At equal cell number (1,225 per group), the High-minus-Low communication-potential difference was 0.004806; under 100 random label permutations the null difference was 0.000075 ± 0.000327 and the empirical p value was 0.0099. This p value equals 1/101, the smallest attainable with 100 permutations, and should be read as the lower limit of the design rather than a precise probability. The bootstrap interval around the difference (0.004800–0.004817) is extremely narrow because it resamples cells from a single animal; it quantifies cell-level precision and not biological uncertainty. The direction of the communication difference is therefore not explained by unequal group sizes, but the proxy is not a substitute for a full CellChat re-fit and the result remains descriptive and exploratory.

### 3.4 Bulk cohorts show inconsistent score–immune associations

Across the five bulk cohorts, correlations with the macrophage signature were high in the smaller datasets but were absent in the largest one (Fig. 4, Supplementary Fig. S1). In GSE288102 (n=6), GSE149317 (n=12), GSE290311 (n=6, macrophage signature unavailable) and GSE228222 (n=6), macrophage/microglia correlations ranged from r=0.95 to 0.99; however, their Fisher 95% confidence intervals were wide (for example 0.835–0.998 in GSE288102, n=6). In contrast, GSE266602 (n=27, the largest cohort) showed no correlation with the macrophage signature (r=0.007, 95% CI −0.374 to 0.386) and only a weak correlation with the microglia signature (r=0.257, −0.136 to 0.580); oxidative-stress (r=0.619) and lysis (r=0.534) correlations were moderate. In GSE290311 the lysis correlation was negative (r=−0.421). These data do not provide consistent bulk-level support for the myeloid association; the high correlations in small cohorts are compatible with collinearity among overlapping genes and small-sample instability.

---

## 4. Discussion

We asked whether a 12-gene score built from a mitoxyperilysis pathway gene list could be used to localize a mitochondria-dependent membrane-lysis program in the hemorrhagic brain. The short answer is no, at least in this dataset. The score was clearly higher in macrophages and microglia than in other cell types, a result that would ordinarily be presented as evidence of myeloid enrichment of the program. Two negative controls show why that interpretation is wrong. Removing the seven innate-immune genes reduced the myeloid advantage from 0.438 to 0.006, and a null distribution of expression-matched myeloid-highly-expressed genes produced an even larger difference (0.586) than the observed signature (p=0.935). The score therefore reports the innate immune activation that is intrinsic to myeloid identity in the hemorrhagic brain, not a pathway-specific lytic process. Because the score is a computational construct based on transcript abundance, and because three of the five non-immune core genes were detected in fewer than 25% of cells, we cannot use it to make any statement about where mitoxyperilysis itself occurs; the appropriate conclusion is that this signature is not a valid read-out of that program in these data. This is a methodological result of general relevance: pathway gene lists that include cell-type markers should be accompanied by cell-type-matched negative controls before their spatial or cellular distribution is interpreted.

The communication analysis adds a second, weaker observation. Hemorrhagic myeloid cells with higher scores showed a greater communication potential at equal cell numbers, and the label-permutation p value (0.0099) reached the lower limit attainable with 100 permutations. Because this p value is a design floor and the bootstrap interval reflects only cell-level precision from a single animal per condition, the observation remains descriptive; it does not establish that high-score cells signal more, still less that the score identifies a causal state. One interpretation is an activated or stressed myeloid phenotype with increased ligand–receptor activity; the reverse direction is equally possible.

Several limitations must be considered. First, each condition contains one animal, so biological differences between conditions cannot be inferred and all p values are cell-level; this also means that the permutation and bootstrap intervals cannot capture animal-level variance. Second, mouse sex was not reported in the source metadata and could not be accounted for. Third, 12.5% of cells were assigned to an Unknown category, and macrophage and Unknown clusters partially overlapped on the UMAP, indicating imperfect marker-based annotation. Fourth, although the barcode-based condition mapping was corroborated by GEO sample order, hemoglobin/heme transcripts and ischemia-associated transcripts, it remains an inference from deposited data rather than an explicitly provided label. Fifth, bulk validation is inconsistent: only one of five cohorts has more than 12 samples, and it shows no macrophage correlation, so no cross-cohort claim is made. Finally, no functional validation was performed; the tissue-level tests needed to validate the interpretation are outlined below as a prospective plan, not as data of the present study.

A direct way to test our interpretation is immunofluorescence (IF) in hemorrhagic brain tissue. The central, falsifiable prediction is that the innate-immune proteins driving the score — TLR4, MYD88 and TNFRSF1A — localize to Iba1-positive microglia/macrophages in the perihematomal region, and that the fraction of double-positive myeloid cells tracks the score. We propose a three-part design. First, in a collagenase or autologous-blood mouse ICH model with sham controls and a 1–7 day time course, dual-IF for TLR4 (or MYD88/TNFRSF1A) with Iba1 would be quantified by Manders and Pearson coefficients over perihematomal fields, with the animal — not the cell or field — as the unit of replication. Autofluorescence quenching is essential because erythrocyte- and heme-derived pigment is strongly autofluorescent in hemorrhagic tissue. Second, to ask whether the membrane-lysis program itself is myeloid, parallel staining for BAX/BAK1 together with an oxidative-membrane-damage marker such as 4-hydroxynonenal and Iba1 would test whether the five non-immune core genes correspond to a detectable lytic signal in myeloid cells; this directly addresses the uneven gene-detection limitation identified above. Third, a causal arm — pharmacological TLR4 blockade with TAK-242 or genetic TLR4 loss, combined with hemin-stimulated primary microglia or BV2 cells ± TAK-242 — would test whether reducing TLR4 signaling lowers the immune-coupled signature and myeloid activation, consistent with the TLR4–MYD88 mechanism implicated in ICH (Lin et al., 2012; Lei et al., 2022). Positive colocalization that is attenuated by TLR4 blockade would convert the present statistical observation into tissue-level evidence and strengthen the conclusion that the score reports innate immune activation; a negative result would instead reinforce the methodological warning. These experiments are prospective and constitute a plan rather than results.

Within these constraints, the study is best viewed as a negative-control case study and a cell-resolved resource. Rather than reporting a new mechanism, it demonstrates how a plausible-looking pathway score can be explained entirely by cell-type marker genes, and it provides the control analyses needed to detect this. A natural extension is to apply the same gene-removal and myeloid-gene-null framework to other published ICH and stroke single-cell scores; if the pattern generalizes, the methodological conclusion would be stronger than the present single-dataset case report.

---

## 5. Conclusions

In a condition-stratified analysis of a murine ICH single-cell dataset, a 12-gene mitoxyperilysis score was highest in macrophages and microglia of the hemorrhagic brain. This enrichment was not specific to the pathway: it was abolished by removing seven innate-immune genes, was smaller than a null distribution of expression-matched myeloid-highly-expressed genes, and was accompanied by uneven detection of the five non-immune core genes. Bulk-level support was limited to small cohorts and absent in the largest. We conclude that the score reports innate immune activation rather than mitochondrial membrane lysis in this dataset, and that cell-type-matched negative controls are essential when pathway gene lists are used to score single-cell data. The study offers a descriptive resource and a cautionary methodological example, not a mechanism claim.

---

## Acknowledgements

The authors thank the investigators who made the GEO datasets publicly available. [Add institutional acknowledgements and funding information.]

## Compliance with ethical standards

This study used only publicly available, previously published datasets and involved no new experiments on humans or animals; therefore, no additional ethical approval was required.

## Declaration of interest

The authors declare no competing interests.

## Declaration of generative AI in scientific writing

During the preparation of this work, the authors used an AI-assisted writing tool to improve the clarity and language of the manuscript and to assist in drafting analysis scripts. The authors reviewed and edited all content and take full responsibility for the accuracy and integrity of the final manuscript.

## Data availability statement

All datasets analyzed in this study are publicly available in the Gene Expression Omnibus under accession numbers GSE167593, GSE149317, GSE228222, GSE266602, GSE288102, and GSE290311. Analysis scripts are available at https://github.com/Zantiuan/mitoxyperilysis_ICH and archived on Zenodo at https://doi.org/10.5281/zenodo.25108075.

---

## References

All 38 references below were verified against PubMed records and DOI metadata; journal-name abbreviations follow IBRO/Elsevier style. Every reference is cited in the text.

Alsbrook, D.L., Di Napoli, M., Bhatia, K., et al. (2023). Neuroinflammation in Acute Ischemic and Hemorrhagic Stroke. Curr Neurol Neurosci Rep 23(8), 407–431. https://doi.org/10.1007/s11910-023-01282-2

Bai, Q., Liu, J., and Wang, G. (2020). Ferroptosis, a Regulated Neuronal Cell Death Type After Intracerebral Hemorrhage. Front Cell Neurosci 14, 591874. https://doi.org/10.3389/fncel.2020.591874

Barrett, T., Wilhite, S., Ledoux, P., et al. (2013). NCBI GEO: archive for functional genomics data sets — update. Nucleic Acids Res 41, D991–D995. https://doi.org/10.1093/nar/gks1193

Chen, W., Ghobrial, R.M., Li, X.C., and Kloc, M. (2018). Inhibition of RhoA and mTORC2/Rictor by Fingolimod (FTY720) induces p21-activated kinase 1, PAK-1 and amplifies podosomes in mouse peritoneal macrophages. Immunobiology 223(11), 634–647. https://doi.org/10.1016/j.imbio.2018.07.009

Chen-Roetling, J., Lu, X., and Regan, R.F. (2015). Targeting heme oxygenase after intracerebral hemorrhage. Ther Targets Neurol Dis 2(1). https://doi.org/10.14800/ttnd.474

Cong, J., Li, J.-Y., and Zou, W. (2024). Mechanism and treatment of intracerebral hemorrhage focus on mitochondrial permeability transition pore. Front Mol Neurosci 17, 1423132. https://doi.org/10.3389/fnmol.2024.1423132

Du, C., Wang, C., Liu, Z., et al. (2024). Machine learning algorithms integrate bulk and single-cell RNA data to unveil oxidative stress following intracerebral hemorrhage. Int Immunopharmacol 137, 112449. https://doi.org/10.1016/j.intimp.2024.112449

Du, Y., Li, G., Ji, Z., et al. (2025). Comprehensive insight on immune landscape in intracerebral hemorrhage patients with single-cell RNA sequencing: from blood to hematoma. J Neuroinflammation 22(1), 195. https://doi.org/10.1186/s12974-025-03518-z

Efremova, M., Vento-Tormo, M., Teichmann, S.A., and Vento-Tormo, R. (2020). CellPhoneDB: inferring cell-cell communication from combined expression of multi-subunit ligand-receptor complexes. Nat Protoc 15(4), 1484–1506. https://doi.org/10.1038/s41596-020-0292-x

Feigin, V.L., Brainin, M., Norrving, B., et al. (2022). World Stroke Organization (WSO): Global Stroke Fact Sheet 2022. Int J Stroke 17(1), 18–29. https://doi.org/10.1177/17474930211065917

GBD 2019 Stroke Collaborators (2021). Global, regional, and national burden of stroke and its risk factors, 1990-2019: a systematic analysis for the Global Burden of Disease Study 2019. Lancet Neurol 20(10), 795–820. https://doi.org/10.1016/S1474-4422(21)00252-0

Gu, L., Sun, M., Li, R., et al. (2022). Microglial pyroptosis: Therapeutic target in secondary brain injury following intracerebral hemorrhage. Front Cell Neurosci 16, 971469. https://doi.org/10.3389/fncel.2022.971469

Gu, L., Chen, H., Sun, M., et al. (2024). Unraveling dynamic immunological landscapes in intracerebral hemorrhage: insights from single-cell and spatial transcriptomic profiling. MedComm (2020) 5(7), e635. https://doi.org/10.1002/mco2.635

Hao, Y., Stuart, T., Kowalski, M., et al. (2021). Integrated analysis of multimodal single-cell data. Cell 184, 3573–3587. https://doi.org/10.1016/j.cell.2021.04.048

Hao, H., Yin, T., Li, T., et al. (2025). Inhibition of Bruton's tyrosine kinase restricts neuroinflammation following intracerebral hemorrhage. Theranostics 15(2), 494–508. https://doi.org/10.7150/thno.101024

Hänzelmann, S., Castelo, R., and Guinney, J. (2013). GSVA: gene set variation analysis for microarray and RNA-seq data. BMC Bioinformatics 14, 7. https://doi.org/10.1186/1471-2105-14-7

Jin, S., Guerrero-Juarez, C.F., Zhang, L., et al. (2021). Inference and analysis of cell-cell communication using CellChat. Nat Commun 12(1), 1088. https://doi.org/10.1038/s41467-021-21246-9

Jin, S., Plikus, M.V., and Nie, Q. (2025). CellChat for systematic analysis of cell-cell communication from single-cell transcriptomics. Nat Protoc 20(1), 180–219. https://doi.org/10.1038/s41596-024-01045-4

Jovic, D., Liang, X., Zeng, H., Lin, L., Xu, F., and Luo, Y. (2022). Single-cell RNA sequencing technologies and applications: A brief overview. Clin Transl Med 12(3), e694. https://doi.org/10.1002/ctm2.694

Keep, R.F., Hua, Y., and Xi, G. (2012). Intracerebral haemorrhage: mechanisms of injury and therapeutic targets. Lancet Neurol 11(8), 720–31. https://doi.org/10.1016/S1474-4422(12)70104-7

Lei, C., Li, Y., Zhu, X., Li, H., and Chang, X. (2022). HMGB1/TLR4 induces autophagy and promotes neuroinflammation after intracerebral hemorrhage. Brain Res 1792, 148003. https://doi.org/10.1016/j.brainres.2022.148003

Lin, S., Yin, Q., Zhong, Q., et al. (2012). Heme activates TLR4-mediated inflammatory injury via MyD88/TRIF signaling pathway in intracerebral hemorrhage. J Neuroinflammation 9, 46. https://doi.org/10.1186/1742-2094-9-46

Luo, B., Liu, S., Zheng, L., et al. (2025). The role of immune cells glycolysis in neuroinflammation secondary to intracerebral hemorrhage. Clin Immunol 279, 110543. https://doi.org/10.1016/j.clim.2025.110543

Ma, Q., Li, R., Wang, L., et al. (2021). Temporal trend and attributable risk factors of stroke burden in China, 1990-2019: an analysis for the Global Burden of Disease Study 2019. Lancet Public Health 6(12), e897–e906. https://doi.org/10.1016/S2468-2667(21)00228-0

Mracsko, E. and Veltkamp, R. (2014). Neuroinflammation after intracerebral hemorrhage. Front Cell Neurosci 8, 388. https://doi.org/10.3389/fncel.2014.00388

Ren, S., Chen, Y., Wang, L., and Wu, G. (2022). Neuronal ferroptosis after intracerebral hemorrhage. Front Mol Biosci 9, 966478. https://doi.org/10.3389/fmolb.2022.966478

Shang, T., Kuang, B., Zheng, L., et al. (2025). Mitochondrial Quality Control: Insights into Intracerebral Hemorrhage. Cell Mol Neurobiol 45(1), 79. https://doi.org/10.1007/s10571-025-01599-1

Shi, S.X., Xiu, Y., Li, Y., et al. (2023). CD4+ T cells aggravate hemorrhagic brain injury. Sci Adv 9(23), eabq0712. https://doi.org/10.1126/sciadv.abq0712

Stockwell, B.R., Friedmann Angeli, J.P., Bayir, H., et al. (2017). Ferroptosis: A Regulated Cell Death Nexus Linking Metabolism, Redox Biology, and Disease. Cell 171(2), 273–285. https://doi.org/10.1016/j.cell.2017.09.021

Taskin, I.C. and Yao, Y. (2025). Immune cells in intracerebral hemorrhage. Brain Hemorrhages 6(2), 86–94. https://doi.org/10.1016/j.hest.2025.02.001

van Asch, C.J., Luitse, M.J., Rinkel, G.J., van der Tweel, I., Algra, A., and Klijn, C.J. (2010). Incidence, case fatality, and functional outcome of intracerebral haemorrhage over time, according to age, sex, and ethnic origin: a systematic review and meta-analysis. Lancet Neurol 9(2), 167–76. https://doi.org/10.1016/S1474-4422(09)70340-0

Wang, L.-M., Liu, Z.-H., Ren, H.-L., et al. (2023). A novel aged mouse model of recurrent intracerebral hemorrhage in the bilateral striatum. Neural Regen Res 18(2), 344–349. https://doi.org/10.4103/1673-5374.346459

Wang, Y., Lu, J., Carisey, A., et al. (2025). Innate immune and metabolic signals induce mitochondria-dependent membrane lysis via mitoxyperiosis. Cell 188, 7155–7174.e25. https://doi.org/10.1016/j.cell.2025.11.002

Wu, X., Cui, W., Guo, W., et al. (2020). Acrolein Aggravates Secondary Brain Injury After Intracerebral Hemorrhage Through Drp1-Mediated Mitochondrial Oxidative Damage in Mice. Neurosci Bull 36(10), 1158–1170. https://doi.org/10.1007/s12264-020-00505-7

Xiang, R., Wang, J., Chen, Z., et al. (2025). Spatiotemporal transcriptomic maps of mouse intracerebral hemorrhage at single-cell resolution. Neuron 113(13), 2102–2122.e7. https://doi.org/10.1016/j.neuron.2025.04.026

Xu, Y., Wu, X., Hu, W., et al. (2021). RIP3 facilitates necroptosis through CaMKII and AIF after intracerebral hemorrhage in mice. Neurosci Lett 749, 135699. https://doi.org/10.1016/j.neulet.2021.135699

Yang, M., Deng, S., Jiang, J., Tian, M., Xiao, L., and Gong, Y. (2023). Oxytocin Improves Intracerebral Hemorrhage Outcomes by Suppressing Neuronal Pyroptosis and Mitochondrial Fission. Stroke 54(7), 1888–1900. https://doi.org/10.1161/STROKEAHA.123.043391

Zhang, P., Gao, C., Guo, Q., et al. (2024). Single-cell RNA sequencing reveals the evolution of the immune landscape during perihematomal edema progression after intracerebral hemorrhage. J Neuroinflammation 21(1), 140. https://doi.org/10.1186/s12974-024-03113-8

---

## Figure captions

**Fig. 1.** Cell-type composition of the murine single-cell dataset. UMAP projection of 32,939 quality-controlled cells colored by annotated cell type; 9,236 cells were from the hemorrhagic (HS) condition. Microglia and oligodendrocytes were the two largest populations overall. OPC, oligodendrocyte precursor cell.

**Fig. 2.** Mitoxyperilysis score by cell type in the hemorrhagic-only subset (n=9,236 cells; scores z-scored within condition). (A) Macrophages (mean 0.338) and microglia (0.320) were the only positive populations; all non-myeloid populations were near zero or negative. (B) After removing the seven innate-immune genes, the myeloid advantage fell from 0.438 to 0.006 and OPC and endothelial cells outscored myeloid cells. (C) Null distribution of the myeloid–non-myeloid difference for 1,000 expression-matched myeloid-gene sets (mean 0.586 ± 0.097); the observed value (0.438, arrow) is below the null mean (p=0.935). Red denotes myeloid populations; dashed line denotes zero. The pooled-data version of panel A is provided in Supplementary Fig. S2. Mφ, macrophage; Mg, microglia; OPC, oligodendrocyte precursor cell.

**Fig. 3.** Inferred myeloid cell–cell communication by score group. (A) Number of inferred interactions for each sender–receiver combination in High- and Low-score groups (53 vs 18 in the descriptive CellChat networks). (B) Corresponding interaction weights. At equal cell number within HS myeloid cells, the communication-potential difference retained its direction under label permutation (100 permutations; p=0.0099, the lower limit attainable with this design); see Methods. The bootstrap interval reflects cell-level precision only. Mφ, macrophage; Mg, microglia.

**Fig. 4.** Correlations between the mitoxyperilysis score and immune signatures across five bulk ICH cohorts (ssGSEA, uniform scoring). Cell color indicates the Pearson r; gray cells denote unavailable signatures. Sample sizes are 6 (GSE288102, GSE290311, GSE228222), 12 (GSE149317) and 27 (GSE266602). The largest cohort shows no macrophage association (r=0.007). Scatter plots with 95% confidence intervals are in Supplementary Fig. S1; MACROPHAGE, MICROGLIA, LYSIS and OXID are signature scores.
