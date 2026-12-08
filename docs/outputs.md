# TideCluster output files

This document describes every file and directory written by `TideCluster.py run_all` and by
the comparative analysis (`tc_comparative_analysis.R`, `tc_summarize_comparative_analysis.R`).
`prefix` is the value of `-pr` (default `tc`).

## Where to start

1. **`prefix_index.html`**: the HTML report; open it in a web browser. It links the TAREAN,
   KITE and Superfamilies tables and one page per TRC (all under `prefix_report/`).
2. **`prefix_annotation.gff3`**: the genome annotation, one feature per tandem repeat array,
   labelled with its TRC and the library annotation. Without `-l/--library`, use
   `prefix_clustering.gff3` (the same arrays without library annotation).
3. **`prefix_report/data/trc_table.tsv`** (one row per TRC), **`tra_table.tsv`** (one row per
   array) and **`tra_peaks.tsv`** (one row per periodicity peak of each array): the report's
   tables as plain tab-separated files. `prefix_report/data/columns.tsv` describes every column.
4. **`prefix_consensus_dimer_library.fasta`**: consensus sequences of the TRCs as a RepeatMasker
   library, for annotating other genomes.

## Terms and conventions

- **TRA** (tandem repeat array): one genomic instance of a tandem repeat.
- **TRC** (tandem repeat cluster): a family of similar arrays, numbered `TRC_1`, `TRC_2`, … by
  decreasing total array length (numbers of TRCs dropped during overlap resolution are not
  reused). `repeat_type` is `TR`, or `SSR` for simple sequence repeats.
- **Superfamily**: TRCs whose consensus sequences share BLAST similarity.
- **Founder period**: the basic monomer of an array; **strongest period**: its best-conserved
  period; **multiplicity** = round(strongest / founder). An array is a higher-order repeat (HOR)
  when the multiplicity is 2 or more. See [Concepts](../README.md#concepts-family-superfamily-and-the-continuum-of-satellite-repeats).
- Coordinates are 1-based and inclusive in GFF3 and TSV files, 0-based half-open in BED.
- **Level** of each file: **primary**, the results most users need; **secondary**, the per-step
  tables the report is built from, per-TRC detail and provenance; **intermediate**, working
  files, not needed to read the results.
- **`--cleanup`**: whether the file survives the optional cleanup (see
  [Cleaning up intermediates](../README.md#cleaning-up-intermediates)). *Kept* files are the ones
  the report, its re-render, the comparative analysis and the per-TRA consensus depend on.

## How the outputs relate

```mermaid
flowchart TB
    fasta[/"genome FASTA"/]
    th("TideHunter")
    thg["prefix_tidehunter.gff3"]
    cl("clustering")
    clg["prefix_clustering.gff3<br/>prefix_consensus/"]
    ann("library annotation<br/>(only with -l)")
    ang["prefix_annotation.gff3"]
    tar("TAREAN<br/>(TRCs with total length ≥ -M)")
    tarr["prefix_tarean_report.tsv<br/>prefix_consensus_dimer_library.fasta"]
    sf("superfamilies<br/>(BLAST of the consensus library)")
    sfo["prefix_trc_superfamilies.csv<br/>dotplots/"]
    kh("kitehor, every array:<br/>kite, rescore, ssr-scan, tandem-validate")
    kho["prefix_kite/kitehor.*.tsv"]
    mg("TideCluster merge:<br/>founder, multiplicity, HOR")
    ms["prefix_kite/monomer_size_top3_estimats.csv"]
    rep["HTML report: prefix_index.html, prefix_report/<br/>tables: prefix_report/data/*.tsv"]

    fasta --> th --> thg --> cl --> clg
    clg --> ann --> ang
    clg --> tar --> tarr --> sf --> sfo
    clg --> kh --> kho --> mg --> ms
    ang --> rep
    tarr --> rep
    sfo --> rep
    ms --> rep
```

Rounded boxes are processing steps; rectangles are output files. Library annotation, TAREAN and
kitehor all start from the clustering output; superfamilies need the TAREAN consensus library.

The founder, strongest period, multiplicity and HOR tier of each array are decided by
TideCluster when it merges the kitehor outputs into `monomer_size_top3_estimats.csv`; the report
(and its `tra_table.tsv`) is rendered from that file, not from live code. `tra_peaks.tsv` shows
the rescored peaks of `kitehor.rescored.peaks.tsv` (the per-array "Details" rows of the KITE
table).

## Files written by `run_all`

### Report and summary

| Output | Level | Description | `--cleanup` |
|---|---|---|---|
| `prefix_index.html` | primary | **Main report**: start here; everything else links from it. | kept |
| `prefix_report/` | primary | The report's pages: `tarean.html` (per TRC), `kite.html` (per array: periods, HOR), `superfamilies.html`, `trc/TRC_N.html` (one page per TRC), with `docs/` (report texts), `assets/` and `img/`. Self-contained: images and TAREAN drill-downs are copied into it, so it survives deletion of the trees below. | kept |
| `prefix_report/data/trc_table.tsv`, `tra_table.tsv`, `tra_peaks.tsv` | primary | The report's tables as TSV (see [Where to start](#where-to-start)). | kept |
| `prefix_report/data/columns.tsv` | primary | Column dictionary of the three tables, with the source field of each column. | kept |
| `prefix_report/data/report.json` | secondary | The report's data model, as used by the web pages. | kept |
| `prefix_report_legacy/` | secondary | The original (v1) HTML reports: `prefix_index.html`, `prefix_tarean_report.html`, `prefix_trc_superfamilies.html`. | kept |
| `prefix_pipeline_stats.json` | secondary | TRC / array counts, total lengths, input length, TideCluster version; after `--cleanup` also `cleanup_files_removed` / `cleanup_bytes_freed`. | kept |
| `prefix_cmd_args.json` | secondary | Every argument the run was given, defaults included: the run's provenance. | kept |
| `prefix_seqid_lengths.tsv` | secondary | Length of every input sequence (used by the report's ideograms). | kept |

### TideHunter step

| Output | Level | Description | `--cleanup` |
|---|---|---|---|
| `prefix_tidehunter.gff3` | secondary | All tandem repeats detected by TideHunter, before clustering (attributes `consensus_sequence`, `consensus_length`, `copy_number`, `cverage_match`). With `--long`, the union of three period ranges. | kept |
| `prefix_chunks.bed` | intermediate | How the input was split into overlapping chunks for parallel TideHunter runs. | kept |
| `prefix_tidehunter_round{1,2,3}.gff3` | intermediate | Per-round results, only with `--long --keep_rounds`. | kept (explicitly requested) |

### Clustering step

| Output | Level | Description | `--cleanup` |
|---|---|---|---|
| `prefix_clustering.gff3` | secondary (primary without `-l`) | Tandem repeat arrays labelled by TRC (`Name`), each with `repeat_type` (`TR` or `SSR`; SSR arrays also carry `ssr` = motif). By default **non-overlapping across TRCs**: where variant arrays of a satellite cluster into separate TRCs that overlap at their boundaries, each contested span goes to the dominant TRC (largest total array length); no base of the union is lost. A TRC whose arrays all lie inside a dominant TRC's arrays loses every span and is dropped (the log names it as "fully absorbed"); TRC numbers are not reused, so the numbering has gaps. From 1.22.3 a dropped TRC is also absent from every other output. `--keep_overlaps` keeps the raw, possibly overlapping regions. | kept |
| `prefix_clustering_split_files/` | secondary | One GFF3 per TRC. | kept |
| `prefix_tidehunter_short.gff3` | secondary | Detected arrays shorter than the clustering minimum length (`--min_length`); not clustered into TRCs. | kept |
| `prefix_consensus/` | secondary | One FASTA per TRC with all TideHunter consensus sequences (`TRC_x.fasta`), plus their dimers (`TRC_x_dimers.fasta`). | kept |
| `prefix_consensus/consensus_sequences_all.fasta` | secondary | All per-TRC dimers concatenated, in TRC order. Used by the annotation step and **required by the comparative analysis**. | kept |
| `prefix_clustering.gff3_1.gff3` | intermediate | Clusters from `mmseqs2`, before BLASTN; features named by representative TideHunter IDs. | **removed** |

### Annotation step (only with `-l/--library`)

| Output | Level | Description | `--cleanup` |
|---|---|---|---|
| `prefix_annotation.gff3` | primary | `prefix_clustering.gff3` plus `annotation` = library entries with the percentage of the TRC consensus they cover (`%` written as `%25`); rDNA TRCs also carry `rDNA_type` and `rDNA_coverage`. | kept |
| `prefix_annotation.tsv` | secondary | Annotation per TRC: library entries and the proportion of the consensus each covers. | kept |
| `prefix_annotation_split_files/` | secondary | One annotated GFF3 per TRC. | kept |
| `prefix_tidehunter_short_annotation.gff3`, `.tsv` | secondary | Library annotation of the short arrays excluded from clustering (the TSV's first column holds TideHunter array IDs). | kept |
| `prefix_consensus/*_renamed.fasta*` | intermediate | RepeatMasker working files (`.cat`, `.masked`, `.tbl`). | **removed** |

### rDNA identification

| Output | Level | Description | `--cleanup` |
|---|---|---|---|
| `prefix_rdna.tsv` | secondary | Per-TRC rDNA calls (`45S` / `5S`) with reference coverage. The same calls appear in `prefix_annotation.gff3` and `trc_table.tsv`. | kept |

### TAREAN step

| Output | Level | Description | `--cleanup` |
|---|---|---|---|
| `prefix_consensus_dimer_library.fasta` | primary | One consensus dimer per TRC in RepeatMasker library format; use it to annotate other genomes (`tc_reannotate.py`). Only TRCs above `-M/--min_total_length` appear. | kept |
| `prefix_tarean_report.tsv` | secondary | Per-TRC TAREAN summary (monomer length, k-mer, score, array statistics, consensus, annotation). Quoted, with HTML in the image and link columns; `trc_table.tsv` is easier to use in scripts. | kept |
| `prefix_tarean/<TRC>.fasta_tarean/` | secondary | Per-TRC TAREAN output: `report.html`, `img/`, `summary_table.csv`, `ppm_*.csv`, `consensus.fasta`, `consensus_dimer.fasta`, `tarean_contigs.fasta` … | kept |
| `prefix_tarean/SSRS_summary.csv` | secondary | Which TRCs are SSRs, with motif and coverage. Required by the comparative analysis. | kept |
| `prefix_tarean/fasta/` | secondary | Per-TRC array sequences. Required by `tc_per_tra_consensus.py`. | kept |
| `prefix_tarean/<TRC>.fasta_tarean/{*.kmers,ggmin.RData,monomers.RData,TRC_x.fasta}` | intermediate | TAREAN scratch: k-mer counts, two R objects that are written but never read, and a second copy of the array FASTA. | **removed** |

### KITE step (periodicity and HOR, every array)

| Output | Level | Description | `--cleanup` |
|---|---|---|---|
| `prefix_kite/monomer_size_top3_estimats.csv` | secondary | TideCluster's per-array calls, merged from the kitehor tables below: top periodicity peaks, founder and strongest period with their identities, multiplicity, HOR status and confidence tiers, subrepeat candidates, SSR fields. **TAB-delimited** despite the name. The report renders from it; `tra_table.tsv` is a renamed subset. Also read by `tc_per_tra_consensus.py` and the profile plots. | kept |
| `prefix_kite/kitehor.rescored.peaks.tsv` | secondary | Every candidate period of every array, rescored (median tile identity `identity_med`, coverage, spatial and phase evidence). Used for the founder choice; source of `tra_peaks.tsv`. | kept |
| `prefix_kite/profile_plots/` | secondary | Per-TRC periodicity profile heatmaps. | kept |
| `prefix_kite/kitehor.kite.tsv`, `kitehor.kite.peaks.tsv` | intermediate | Raw kite periodicity peaks. | kept |
| `prefix_kite/kitehor.verdicts.tsv`, `kitehor.tandem_validate.tsv` | intermediate | kitehor's own per-array verdicts and the check of nested-repeat candidates; feed the subrepeat columns (TideCluster makes its own founder and HOR calls). | kept |
| `prefix_kite/kitehor.ssr.tsv`, `kitehor.ssr.regions.tsv` | intermediate | SSR content per array and the individual SSR regions; feed the SSR columns. | kept |
| `prefix_kite/kitehor.periodogram` | intermediate | The raw periodogram bundle the heatmaps were rendered from; usually the single largest file in the run. | **removed** |
| `prefix_kite/_*longext*` | intermediate | Intermediates of the selective long-period re-search. | **removed** |

### Superfamilies

| Output | Level | Description | `--cleanup` |
|---|---|---|---|
| `prefix_trc_superfamilies.csv` | primary | TRC-to-superfamily assignments (`Superfamily,TRC,fallback`). Always written under this name; header only when no superfamilies are found. | kept |
| `prefix_trc_superfamilies.manifest.json` | secondary | Declares the superfamily artefacts (CSV/HTML basenames, CSV column schema, whether any were found), so downstream tools key on a stated contract rather than guessed file names. | kept |
| `dotplots/` | secondary | One dot plot per superfamily (`superfamily_001.png`, …). This directory is **not** prefixed. | kept |

`tc_per_tra_consensus.py` additionally writes `prefix_per_tra_consensus/`.

## Comparative analysis

Files in the output directory of `tc_comparative_analysis.R` (`-o`), plus the HTML report of
`tc_summarize_comparative_analysis.R`.

| Output | Level | Description |
|---|---|---|
| report HTML (`-o` of `tc_summarize_comparative_analysis.R`) | primary | Interactive report of the comparative analysis. |
| `trc_satellite_families.tsv` | primary | One row per satellite family across samples (see below). |
| `ssrs_groups.tsv` | primary | SSR TRCs grouped by motif across samples. |
| `trc_similarity_tarean.tsv` | primary | Pairwise similarity of TRCs with a TAREAN monomer (see below). |
| `gff3/{sample}_tc_annotated.gff3` | primary | Each sample's GFF3 with `Satellite_family` and `ssrs_type` attributes. |
| `annotation_report.txt` | secondary | Counts of families without, with single and with conflicting annotations, and of annotation mappings. |
| `trc_graph.graphml`, `trc_graph_updated.graphml`, `trc_graph_with_annotations.graphml`, `trc_graph*.rds` | secondary | Similarity graph of TRCs (GraphML opens in Cytoscape or Gephi; `.rds` for R). |
| `mmseqs2_results.tsv`, `mmseqs2_results.rds` | intermediate | All-against-all search between TRC consensus sequences; edges that did not pass the thresholds are kept here for inspection. The `.rds` is reused if present in the output directory. |

### `trc_satellite_families.tsv`

| Column Type               | Column Name                | Description                                                                               |
|---------------------------|----------------------------|-------------------------------------------------------------------------------------------|
| **Family ID**             | `Satellite_family`         | Unique identifier for each satellite family (ranked by total length)                      |
| **TRC Composition**       | `{sample}_code`            | Comma-separated list of TRC IDs belonging to this family in each sample                   |
| **Length Statistics**     | `{sample}_length`          | Total genomic length (bp) of all TRCs in this family for each sample                      |
| **Detailed Annotations**  | `{sample}_annot`           | Detailed annotation with percentages for each sample (e.g., "Satellite/FabTR-10 (95.3%)") |
| **Prevalent Annotations** | `{sample}_prevalent_annot` | Annotations comprising >50% of the family in each sample                                  |
| **Consensus Annotation**  | `prevalent_annot`          | Combined prevalent annotations across all samples                                         |

Example row:
```
Satellite_family: 1
JI1006: TRC_1
IPIP202077: TRC_1, TRC_365
IPIP200579: TRC_1
JI281: TRC_1
JI1006_length: 18737956
IPIP202077_length: 18130289
IPIP200579_length: 17011299
JI281_length: 15405217
JI1006_annot: Satellite/FabTR_PisTR-B (98.8%)
IPIP202077_annot: Satellite/FabTR_PisTR-B (98.4%)
IPIP200579_annot: Satellite/FabTR_PisTR-B (98.7%)
JI281_annot: Satellite/FabTR_PisTR-B (98.5%)
prevalent_annot: Satellite/FabTR_PisTR-B
```

### `ssrs_groups.tsv`

- Groups SSRs with similar repeat motifs across samples
- Contains TRC IDs and SSR types for each cluster
- Filters SSRs by minimum percentage threshold (default: 10%)

### `trc_similarity_tarean.tsv`

Pairwise similarity of TRCs with a TAREAN monomer, independent of the satellite-family
clustering. One row per unordered pair of TRCs, **within and across samples**, that have any
blastn hit between them. Only an e-value floor (`--similarity_evalue`) is applied, so filter it
downstream as needed.

| Column | Description |
|---|---|
| `spec1`, `spec2` | `sample_code` of each TRC (`spec1` comes first in the input table) |
| `trc_spec1`, `trc_spec2` | TRC IDs |
| `identity` | percent identity over the aligned region (both directions combined) |
| `overlap1_in_2` | fraction (0–1) of TRC 1's monomer covered by alignment to TRC 2 |
| `overlap2_in_1` | the same for TRC 2's monomer in TRC 1 |
| `monomer_length1`, `monomer_length2` | TAREAN monomer length (bp) |

How the table is built:
- **Which TRCs:** each TRC's **best** TAREAN consensus, i.e. the first record of that TRC in
  `<prefix>_consensus_dimer_library.fasta`. TRCs without a TAREAN consensus are absent. So are
  SSR TRCs, whose library entry is a synthetic SSR multimer rather than a TAREAN estimate, and
  TRCs missing from the clustering GFF3.
- **Phase-independent:** satellites are circular, so a consensus can start anywhere. The query
  is the TAREAN dimer, with hit positions folded back onto the monomer, and the target is the
  other monomer repeated. Rotated and reverse-complemented copies of the same satellite therefore
  score 1 / 1.
- **Overlaps are asymmetric** when one monomer contains sequence the other lacks. For example, a
  360 bp monomer made of a 180 bp satellite plus unrelated sequence gives 1.0 one way and ~0.5 the
  other. A true HOR (*k* diverged copies of the same monomer) is covered ~1.0 in **both**
  directions; read the monomer-length ratio to spot it.
