# TopAnat — Galaxy Tool Wrapper

A Galaxy tool wrapper for **TopAnat**, the anatomical enrichment analysis provided by the [Bgee](https://www.bgee.org) database. Given a foreground gene set and an optional background, TopAnat identifies anatomical structures and cell types that are significantly over-represented in the foreground based on curated, normal expression data.

The analysis is conceptually analogous to a Gene Ontology enrichment analysis, but uses anatomy ontology terms ([UBERON](https://www.ebi.ac.uk/ols4/ontologies/uberon)) and cell type terms ([CL](https://www.ebi.ac.uk/ols4/ontologies/cl)) instead of GO terms. Gene-to-anatomy annotations come from actual expression evidence (bulk RNA-seq, single-cell RNA-seq, Affymetrix microarray) integrated across many species by Bgee.

The wrapper calls the [BgeeDB](https://bioconductor.org/packages/release/bioc/html/BgeeDB.html) R/Bioconductor package with a `topGO`-based enrichment engine.

---

## Installation on Galaxy

Install directly from the [Galaxy ToolShed](https://toolshed.g2.bx.psu.edu):

1. In Galaxy, go to **Admin → Install and Uninstall**.
2. Search for `topanat` (owner: `gkr0110`).
3. Install with the default conda dependency resolver — the tool requires `bioconductor-bgeedb 2.38.1`.

---

## Inputs

| Parameter | Description |
|-----------|-------------|
| **Species** | Species in `Genus_species` format. Covers 50+ vertebrates and model organisms from the Bgee database. |
| **Data types** | Expression evidence to include: bulk RNA-seq, full-length scRNA-seq, droplet-based scRNA-seq, Affymetrix microarray. Leave blank to use all available types. |
| **Developmental stage filter** | Restrict expression calls to a developmental stage using an ontology ID (e.g. `UBERON:0000092` for post-embryonic). Optional. |
| **Foreground genes** | Gene set of interest. Provide Ensembl gene IDs (e.g. `ENSG00000244734`) — gene symbols are not accepted. Input as pasted text or a single-column file (no header). |
| **Background genes** | Gene universe for the enrichment test. Default: all genes with expression data in Bgee for the selected species. Can be overridden with a custom gene list. |

### Advanced Options

| Parameter | Default | Description |
|-----------|---------|-------------|
| **Decorrelation algorithm** | `classic` | Controls how anatomy ontology topology is handled. `classic` tests each term independently; `elim`, `weight`, `weight01`, `lea`, `parentchild` apply various decorrelation strategies. See [topGO docs](https://bioconductor.org/packages/release/bioc/html/topGO.html). |
| **Test statistic** | `fisher` | Statistical test for enrichment p-values. |
| **Minimum node size** | `10` | Anatomical entities annotated to fewer genes than this threshold are excluded. |
| **Expression call quality** | `silver` | Minimum call quality: `silver` or `gold` (Bgee ≥ 14), `all` or `high_quality` (Bgee < 14). |

---

## Output

A tab-separated file with one row per tested anatomical entity, sorted by p-value:

| Column | Description |
|--------|-------------|
| `organId` | UBERON or CL ontology ID |
| `organName` | Human-readable term name |
| `annotated` | Number of background genes annotated to this entity |
| `significant` | Number of foreground genes annotated to this entity |
| `expected` | Expected number of foreground genes under the null |
| `foldEnrichment` | Observed / expected ratio |
| `pValue` | Raw enrichment p-value |
| `FDR` | Benjamini-Hochberg adjusted p-value |

---

## Repository Structure

```
topanat/
├── topanat.xml                    # Galaxy tool definition (inputs, outputs, tests)
├── topanat.R                      # R script — BgeeDB API calls and enrichment logic
├── .shed.yml                      # Galaxy ToolShed metadata
├── dependency_resolvers_conf.xml  # Local dev: skip conda, use system R
└── test-data/
    ├── foreground.tsv             # 14 Bos taurus Ensembl gene IDs (test foreground)
    ├── background.tsv             # 96 Bos taurus Ensembl gene IDs (test background)
    ├── expected_results_test1.tsv # Expected output — no stage filter
    └── expected_results_test2.tsv # Expected output — post-embryonic stage, gold confidence
```

---

## Development

### Prerequisites

- [Planemo](https://planemo.readthedocs.io) (`pip install planemo`)
- R with [BgeeDB](https://bioconductor.org/packages/release/bioc/html/BgeeDB.html) installed (`BiocManager::install("BgeeDB")`)

### Running the planemo test

```bash
# Using system R (requires BgeeDB installed locally — fast, no conda overhead)
planemo test \
  --dependency_resolvers_config_file dependency_resolvers_conf.xml \
  --test_timeout 300 \
  topanat.xml

# Using conda (planemo manages the bioconductor-bgeedb environment)
TMPDIR=/tmp planemo test \
  --conda_prefix /tmp/tc \
  --test_timeout 300 \
  topanat.xml
```

The test downloads expression data for *Bos taurus* from the Bgee API and runs the full enrichment pipeline (~60–90 seconds depending on network speed). The test uses `compare="sim_size"` with a 50 KB delta because exact numerical results can vary slightly between Bgee data releases.

### Linting

```bash
planemo lint topanat.xml
```

---

## Citations

If you use this tool, please cite:

- **Bgee database**: Bastian FB et al. (2025). The Bgee suite: integrated curated expression atlas and comparative transcriptomics in animals. *Nucleic Acids Research*, 53(D1), D878-D888. https://doi.org/10.1093/nar/gkae1118
- **TopAnat**: Bastian FB et al. (2016). Unifying gene expression across species. *F1000Research*, 5:1071. https://doi.org/10.12688/f1000research.9973.2
- **topGO**: Alexa A, Rahnenfuhrer J (2024). topGO: Enrichment Analysis for Gene Ontology. R package version 2.56.0. https://bioconductor.org/packages/topGO

---

## License

MIT
