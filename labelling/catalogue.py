"""Group the methods found in the papers into capabilities, and say which skill covers each.

    python labelling/catalogue.py 100-papers            the table: capability, papers, skill
    python labelling/catalogue.py 100-papers --rest     the method names no capability takes

A capability is one thing a workflow node can do ("volcano plot", "kNN imputation"). Each has a
pattern that is tried against a method's name, in the order written, within its kind; the first
that matches takes the method. `skill` names the skill that does it, with "" where none does yet,
and "-" where it is not a node at all (a step of the search, a wet-lab design, or a method that
needs data MSFlow does not have).
"""
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

# (kinds, capability, pattern, skill)
T, C, P, A, G = "test", "correction", "processing", "analysis", "plot"
CAPABILITIES = [
    # ---- tests ---------------------------------------------------------------------------------------
    ((T,), "limma moderated t-test", r"limma|moderated", "limma-differential-expression"),
    ((T, C), "t-test with permutation FDR and s0 (Perseus, SAM)", r"permutation|\bsam\b|microarrays|\bs0\b|significance curve|smooth-curve",
     "permutation-fdr-test"),
    ((T,), "peptide-level linear or mixed model (MSstats, myProMS, mapDIA)", r"msstats|mixed model|linear model|mapdia|artms", "msstats-differential"),
    ((T,), "survival analysis (Cox, log-rank)", r"\bcox\b|log-rank|kaplan|survival", "survival-analysis"),
    ((T, A), "classifier with cross-validation and ROC", r"logistic regression|classifier|random forest|support vector|machine learning|"
     r"cross-validation|feature (importance|elimination|selection)|\broc\b|auroc|k-nearest neighbou?rs? class", "classifier-roc"),
    ((T,), "paired t-test", r"paired(?! or un)(?<!unpaired)|within-subject|repeated measures", "statistical-testing"),
    ((T,), "ANOVA with post hoc", r"anova|tukey|dunnett", "statistical-testing"),
    ((T,), "Kruskal-Wallis with Dunn's post hoc", r"kruskal|dunn", "statistical-testing"),
    ((T,), "Mann-Whitney / Wilcoxon", r"mann-?whitney|wilcoxon", "statistical-testing"),
    ((T,), "Welch's t-test", r"welch|unequal variance", "statistical-testing"),
    ((T,), "distribution tests (Kolmogorov-Smirnov, F-test, normality, chi-squared, outlier)",
     r"kolmogorov|f-test|normality|shapiro|agostino|chi-?squared?|grubbs", "distribution-tests"),
    ((T, A), "overlap of two lists (hypergeometric test, representation factor)", r"hypergeometric test for (the )?(list )?overlap|"
     r"hypergeometric.*(two|lists?)|representation factor|jaccard", "list-overlap-test"),
    ((T,), "count-based differential test (edgeR, T-fold on spectral counts)", r"edger|t-?fold|spectral counts? (versus|vs)", "spectral-count-test"),
    ((T,), "ROTS", r"\brots\b|reproducibility-optimi", "rots-differential"),
    ((T, P), "z-score of fold changes", r"z-(score|statistics?) (of|on) (the )?fold|z-test", "fold-change-zscore"),
    ((T, A), "presence / absence between groups", r"presence[ /-]*(and|or)?[ /-]*absence|found only|detected in (only )?one|on/off|unique to (one|each)|"
     r"exclusive", "presence-absence"),
    ((T, P, A), "fold change cutoff without a test", r"fold[- ]change (cutoff|rule|only|threshold|filter)|ratio cutoff|fold over|fold enrich|"
     r"fold change (and|with|plus)|-fold", "fold-change-filter"),
    ((T,), "Student's t-test", r"t-?\s?tests?\b", "statistical-testing"),
    ((T,), "correlation significance test", r"correlation", "correlation-analysis"),
    ((T,), "test built into a vendor program, or not named", r"not named|unnamed|not stated|unspecified|proteinpilot|spectronaut|peaks|"
     r"progenesis|iquant|ratio-adjusted|asterisk|differential (abundance|expression|phosphosite)", "-"),
    # ---- corrections ---------------------------------------------------------------------------------
    ((C,), "Benjamini-Hochberg FDR", r"benjamini-hochberg|\bbh\b", "statistical-testing"),
    ((C,), "Storey q-value", r"storey", "qvalue-correction"),
    ((C,), "Bonferroni / Holm", r"bonferroni|holm", "statistical-testing"),
    ((C,), "identification FDR (search level)", r"identification|psm|percolator|protein-level|peptide and protein|decoy", "-"),
    ((C,), "correction not named, or inside another tool", r".", "-"),
    # ---- processing ----------------------------------------------------------------------------------
    ((P,), "TMT batch alignment (internal reference scaling, sample loading)", r"internal reference|\birs\b|sample[- ]loading|bridge|pooled reference|"
     r"reference channel|computational pool|\biron\b", "tmt-irs-normalization"),
    ((P,), "variance-stabilising normalisation (VSN)", r"\bvsn\b|variance[- ]stabili", "normalize-matrix"),
    ((P,), "normalisation to a bait, housekeeping protein or spike-in", r"(normali[sz]\w+|relative) (to|against|by) (the )?(a )?(bait|tag|gfp|housekeep|"
     r"control|actin|gapdh|internal standard|spike|reference protein|untreated|parasite|protein amount)|bait[- ]normali", "reference-normalization"),
    ((P,), "normalisation (median, quantile, total intensity)", r"normali[sz]|median[- ]cent|centering|centring|scaling to|equali[sz]", "normalize-matrix"),
    ((P,), "batch correction", r"batch|combat|inter-individual effect", "batch-correction"),
    ((P,), "imputation from a down-shifted normal distribution (Perseus)", r"down-?shift|normal distribution|left-censored|mnar|width", "impute-missing-values"),
    ((P,), "imputation (kNN, minimum, QRILC, BPCA)", r"imput|missing values? (replaced|filled|set)|pseudocount|zero.*replaced|replace\w* (zero|missing)", "impute-missing-values"),
    ((P,), "log transformation", r"\blog\s?(2|10)?\b.*transform|log-?transform|log2 (of|ratio)|logarithm", "log2-transform"),
    ((P,), "z-score or row scaling", r"z-?scor|standardi[sz]|row[- ](scal|mean|normal)|scal(ed|ing) (each|per|to its)|unit variance|pareto|min-max", "zscore-scaling"),
    ((P,), "contaminant, reverse and site-only removal", r"contaminant|reverse hit|decoy hits|only identified by site|keratin", "contaminant-filter"),
    ((P,), "valid-value filter (found in N of M replicates)", r"valid value|\bof \w+ (replicates|samples|experiments)|in at least|all replicates|"
     r"missing (value )?(filter|threshold)|reproducib\w+ (filter|identified)|quantified in|detected in|identified in (both|all|at least)|% (of )?(samples|missing)", "filter-valid-values"),
    ((P,), "peptide or site to protein summarisation (sum, median, Top3, iBAQ)", r"summari[sz]|roll-?up|top-?3|three most intense|\bibaq\b|"
     r"median of peptides|sum(med|ming)? (of )?(the )?(peptide|fragment|transition|precursor|intensit|psm)|collaps|protein (abundance|quantity) (as|from)|"
     r"aggregat|median polish", "summarize-to-protein"),
    ((P,), "mean or median of replicates; ratio between two groups", r"averag|mean of|median of|\bratio\b|fold[- ]change (calculation|computation|"
     r"as|from|of|between|against|relative)|log2 fold|relative (abundance|quantif)|percentage of|per ?cent|proportion|fraction of", "group-fold-change"),
    ((P,), "identification filters (FDR, peptides per protein, score, localisation probability)", r"fdr|false discovery|unique peptide|"
     r"peptides per protein|two peptides|score (cutoff|threshold|filter)|localization|localisation|probability|q-?value|mass (tolerance|error)|razor|"
     r"protein inference|protein group|grouping|minimum (of )?\w+ (peptide|psm|spectr)", "-"),
    ((P,), "quantification done by the search or vendor program", r".", "-"),
    # ---- analyses ------------------------------------------------------------------------------------
    ((A, G), "GSEA and single-sample GSEA", r"\bgsea\b|gene set enrichment|ssgsea|gsva|fgsea|leading[- ]edge|normali[sz]ed enrichment score|\bnes\b", "gsea"),
    ((A,), "kinase activity from phosphosites (KSEA, kinase-substrate enrichment)", r"ksea|kinase[- ]substrate|kinase (activity|enrichment|prediction)|"
     r"upstream kinase|inka|networkin|kea3|rokai|kinome|activation[- ]loop", "kinase-substrate-enrichment"),
    ((A, G), "sequence motif around a site (logo, motif enrichment)", r"motif|logo|sequence (context|window)|cleavage (specificity|site (pref|spec))|consensus", "sequence-logo"),
    ((A,), "Ingenuity Pathway Analysis and other licensed pathway tools", r"ingenuity|\bipa\b|metacore|pathway ?studio", "-"),
    ((G,), "bar, dot or bubble chart of enriched terms", r"(bar|dot|bubble|heat ?map).*(enrich|\\bgo\\b|kegg|pathway|term)|"
     r"(enrich|\\bgo\\b|kegg|pathway|term).*(bar|dot|bubble)", "enrichment-dot-plot"),
    ((G,), "UpSet plot", r"upset", "upset-plot"),
    ((A, G), "over-representation enrichment (GO, KEGG, Reactome, domains, complexes)", r"enrich|over-?representation|gene ontology|\bgo\b|kegg|"
     r"reactome|david|panther|metascape|g:profiler|clusterprofiler|corum|cog (categor|class)|\bkog\b|functional (annotation|classif|categor)", "pathway-enrichment"),
    ((A, G), "protein interaction network (STRING, Cytoscape)", r"string|cytoscape|interaction network|\bppi\b|network|hub|cytohubba|mcode|"
     r"betweenness|clusterone", "stringdb-enrichment"),
    ((A, G), "trend clustering of profiles (fuzzy c-means, k-means)", r"c-means|mfuzz|k-means|trend|profile cluster|cluster(ing)? of (trajector|profiles|"
     r"time|dose)|soft cluster|consensus cluster|cluster profiles", "profile-clustering"),
    ((A, G), "hierarchical clustering heatmap", r"hierarchical|heat ?map|cluster", "deg-heatmap"),
    ((A, G), "supervised projection (PLS-DA, discriminant analysis)", r"pls-?da|discriminant", "plsda-analysis"),
    ((A, G), "PCA", r"\bpca\b|principal component", "pca-analysis"),
    ((A, G), "other sample ordinations (MDS, PCoA, t-SNE, UMAP)", r"multidimensional|\bmds\b|principal coordinate|\bpco|t-?sne|umap|ordination", "umap-visualization"),
    ((A, G), "comparison of protein with mRNA or another dataset", r"transcript|mrna|rna-?seq|proteome (versus|vs|and) |multi-?omics|"
     r"between (two )?(datasets|comparisons|experiments|studies)|published|previous|literature|cptac|cross-omics|integration", "dataset-comparison"),
    ((A, G), "correlation between samples or replicates", r"correlat|pearson|spearman|reproducib|multi-?scatter|replicate (vs|versus|against)", "correlation-analysis"),
    ((A, P), "annotation against a reference list (localisation, organelle, matrisome, secretome, database of known hits)",
     r"mitocarta|matrisome|exocarta|vesiclepedia|syngo|swisspalm|surfaceome|human protein atlas|localis|localiz|compartment|organelle|"
     r"annotat|classif|categor|marker|transmembrane|signal peptide|secret|wolf psort|uniprot keyword|protein famil|database of", "annotate-proteins"),
    ((A, P, G), "PTM site occupancy and stoichiometry", r"occupancy|stoichiometr|percentage of the unmodified|modified.*(relative|versus|vs|over).*"
     r"(unmodified|protein)|site.*against.*protein|normali[sz]\w+ to (total )?protein (level|abundance)", "ptm-site-occupancy"),
    ((A, P, G), "PTM site counts and distribution (per residue, per protein, multiplicity)", r"site (count|distribution|number|mapping|identif)|"
     r"ps/pt/py|serine|residue distribution|modif\w+ (sites?|peptides?) (per|count|number|distribution|identif|mapping)|phosphosites? (per|count|identif)|"
     r"glyc|ubiquit|diglycine|n-termin|crosstalk|co-modification|enrichment (purity|efficiency|specificity)", "ptm-site-summary"),
    ((A, P, G), "absolute quantification with labelled standards (AQUA, calibration curve)", r"aqua|absolute|calibration|heavy (peptide|standard|"
     r"labell?ed)|stable isotope[- ]labell?ed (peptide|standard)|\bsil\b|fmol|pmol|lloq|copy number", "absolute-quantification"),
    ((A, P, G), "targeted assay read-out (PRM / SRM / MRM peak areas)", r"\bprm\b|\bsrm\b|\bmrm\b|reaction monitoring|transition|skyline", "targeted-protein-quant"),
    ((A, P, G), "protein turnover and half-life", r"half-?li|turnover|decay|pulse|per cent remaining|degradation rate", "protein-turnover"),
    ((A, P, G), "thermal proteome profiling (melting curves)", r"thermal|melting", "thermal-profiling"),
    ((A, P, G), "structural mass spectrometry (cross-linking, HDX, structure mapping)", r"cross-?link|hdx|deuterium|structure|alphafold|docking|3d|"
     r"cryo|model building|residue-level", "-"),
    ((A, P, G), "sequence coverage of one protein", r"sequence coverage|coverage map|peptide map", "sequence-coverage"),
    ((A, P, G), "annotated spectrum or chromatogram of one peptide", r"spectr(um|a)|ms/ms|fragment ion|chromatogram|\bxic\b|extracted ion|"
     r"mirror|isotope (envelope|signature|pattern)|elution", "ms2-spectrum-viewer"),
    ((A, P, G), "metaproteomics (taxonomy, biomass per taxon)", r"taxon|taxa|lowest common ancestor|biomass|metaproteom|genus|species assignment|microb", "taxonomy-summary"),
    ((A, P), "custom search database (six-frame translation, proteogenomics, variants)", r"six-frame|three-frame|proteogenom|custom (search )?database|"
     r"translat|orf|variant|error-tolerant|open search|mass[- ]shift|semi-specific|non-?specific|de novo|in silico|multi-search|search engine", "-"),
    ((A,), "phylogeny and sequence comparison (BLAST, alignment, trees)", r"blast|alignment|ortholog|homolog|phylogen|parsimony|ancestral|conservation|tree", "-"),
    ((A, P), "affinity purification design (bait versus control)", r"affinity purification|pull-?down|\bip-ms\b|co-ip|immunoprecipit|bait|bioid|turboid|"
     r"apex|proximity|interactor|interactome", "fold-change-filter"),
    # ---- plots ---------------------------------------------------------------------------------------
    ((G,), "volcano plot", r"volcano", "deg-volcano-plot"),
    ((G, A), "Venn, Euler or UpSet diagram; overlap of lists", r"venn|upset|euler|overlap|intersection|shared|common|unique", "venn-diagram"),
    ((G,), "pie or donut chart of categories", r"pie|donut|doughnut|sunburst|waffle|treemap", "category-pie-chart"),
    ((G,), "bar chart of identification counts", r"bar.*(number|count|identif)|(number|count)s? of (identified|quantified|protein|peptide|site|"
     r"phospho)|identification (count|number)", "barplot-protein-identification"),
    ((G, A), "identification quality plots (peptide length, mass error, missed cleavages, coverage distribution)", r"peptide length|"
     r"mass error|missed cleavage|peptides per protein|molecular weight|\bqc\b|quality control|charge state|isoelectric|hydrophob|gravy|"
     r"distribution of (peptide|protein|sequence)|coefficient of variation|\bcv\b", "id-quality-plots"),
    ((G,), "histogram or density of values", r"histogram|density|distribution|cumulative|rank|ranked|dynamic range|s-curve|waterfall", "distribution-plot"),
    ((G,), "box, violin or dot plot of abundance per group", r"box|violin|dot plot|strip|jitter|per-protein dot|scatter dot|superplot|individual (values|points)", "abundance-boxplot"),
    ((G,), "line plot of a profile over time, dose or fraction", r"line|time[- ]course|profile|kinetic|dose|curve|trajector|slope chart", "profile-line-plot"),
    ((G,), "scatter plot of two quantities", r"scatter|versus|\bvs\b|against|quadrant|ma plot|ratio.*intensity|bubble", "scatter-plot"),
    ((G,), "bar chart of abundance or fold change for chosen proteins", r"bar", "abundance-barplot"),
    ((G,), "pathway map or diagram coloured by the data", r"pathway (map|diagram)|map overlay|ipath|kegg map|schematic|diagram|cartoon|chord|circos|sankey|"
     r"circular|circle plot|tile map|funnel|flow ?chart|workflow", "-"),
    ((G,), "table shown as a figure", r"table|list of", "-"),
]
CAPABILITIES += [((T, A, P, G), "other", r".", "")]


def capability(kind: str, name: str) -> tuple[str, str]:
    """The capability a method belongs to, and the skill that covers it."""
    for kinds, title, pattern, skill in CAPABILITIES:
        if kind in kinds and re.search(pattern, name, re.I):
            return title, skill
    return "other", ""


def table(folder: Path) -> dict:
    """Capability -> the skill, the papers that use it on mass spectrometry data, and the names it took."""
    found = defaultdict(lambda: {"skill": "", "papers": set(), "names": defaultdict(int)})
    for source in sorted((folder / "claude" / "out").glob("PXD*.json")):
        for m in json.loads(source.read_text(encoding="utf-8")).get("methods", []):
            if m.get("data") != "mass spec":
                continue
            title, skill = capability(m["kind"], m["name"])
            row = found[title]
            row["skill"] = skill
            row["papers"].add(source.stem)
            row["names"][f"{m['kind']}: {m['name'].lower().strip()}"] += 1
    return found


def main() -> None:
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    found = table(Path(sys.argv[1]).resolve())
    if "--rest" in sys.argv:
        print("\n".join(sorted(found["other"]["names"])))
        return
    if "--names" in sys.argv:
        for title in sys.argv[sys.argv.index("--names") + 1:]:
            print(f"## {title}\n" + "\n".join(sorted(found[title]["names"])))
        return
    for title, row in sorted(found.items(), key=lambda item: -len(item[1]["papers"])):
        print(f"{len(row['papers']):3d}  {title:95s} {row['skill']}")


if __name__ == "__main__":
    main()
