# TideCluster test example

A small, self-contained dataset that runs in about 15 minutes on 2 CPUs and exercises all main
features of TideCluster:

- several tandem-repeat families (TRCs), including related families that form TRC similarity
  groups (superfamilies);
- arrays with higher-order repeat (HOR) structure;
- simple sequence repeats (SSRs);
- annotation against a small repeat library;
- comparison of two genomes (`tc_comparative_analysis.R`).

## Contents

| Path | Description |
|---|---|
| `data/Solanum_lycopersicum_win.fasta.gz` | 30 windows (1.65 Mb) from chromosome 1 of *S. lycopersicum* (GCA_036512215.2, `chr1`) |
| `data/Solanum_pennellii_win.fasta.gz` | 41 windows (1.60 Mb) from chromosome 1 of *S. pennellii* (GCA_001406875.2, `chrch01`) |
| `data/*_win.bed` | source coordinates of each window |
| `data/solanum_custom_library_v4.fasta` | *Solanum* custom repeat library (44 sequences) |
| `run_example.sh` | runs both genomes and the comparison, then checks the result |
| `summarize_example.py` | counts the features found and compares them with `expected_features.tsv` |
| `expected_features.tsv` | feature counts obtained with TideCluster 1.22.6 |

Each window is one tandem-repeat array found by TideCluster on chromosome 1, extended by 10 kb on
both sides (overlapping windows merged). Windows with 45S rDNA intergenic-spacer arrays were left
out of the *S. lycopersicum* input because their all-against-all similarity search dominates the
run time.

## Running

```bash
conda activate tidecluster          # any environment with TideCluster on PATH
cd TideCluster/example
./run_example.sh                    # writes ./output; CPU=4 ./run_example.sh to use 4 CPUs
```

The script runs:

```bash
TideCluster.py run_all -c 2 -pr tc -f data/<sample>.fasta.gz --long \
    -l data/solanum_custom_library_v4.fasta --kite_rescore_max_period 15000 -M 10000
tc_comparative_analysis.R -i comparative_input.tsv -c 2 -o results --coverage_mode min \
    --min_coverage 0.2 --min_identity 70 --lowcomplexity_mask 0 --deterministic
tc_summarize_comparative_analysis.R -i results -o trc_comparative_report.html
```

`-M 10000` lowers the minimum total array length a TRC needs for TAREAN consensus reconstruction
from 50,000 bp to 10,000 bp. With only about 1.6 Mb per input, the default would leave most TRCs
without a consensus, and TRCs without a consensus cannot be placed into similarity groups. For
whole genomes, keep the default. `--deterministic` makes the comparative tables reproducible.

## Expected result

At the end, `run_example.sh` prints the feature counts and the line
`check against expected_features.tsv: OK, all counts as expected`
(the script then exits 0; it exits 1 if any count differs).

| Feature | *S. lycopersicum* | *S. pennellii* |
|---|---|---|
| tandem-repeat arrays (TRAs) | 34 | 65 |
| TRCs | 16 | 21 |
| TRCs with TAREAN consensus | 10 | 12 |
| SSR TRCs | 2 | 3 |
| TRC similarity groups (superfamilies) | 2 (5 TRCs) | 2 (5 TRCs) |
| arrays with periodicity analysis | 34 | 63 |
| arrays with HOR structure (multiplicity ≥ 2) | 19 | 34 |
| TRCs annotated by the library (any hit / ≥ 50% coverage) | 6 / 4 | 5 / 5 |

Comparative analysis: 26 cross-genome groups, 7 of them shared by both genomes.

Run time with `CPU=2`: about 15 min (10.5 min *S. lycopersicum*, 4 min *S. pennellii*, under
1 min for the comparison). TideCluster 1.22.4 and 1.22.6 give identical output files apart from
the version string; other versions, or other versions of the external tools, may change the
counts.

## Where to look in the output

- `output/<sample>/tc_index.html`: the HTML report of each genome (TRC table, arrays with their
  periods and HOR structure, superfamilies, one page per TRC);
- `output/comparative/trc_comparative_report.html`: the cross-genome comparison;
- [docs/outputs.md](../docs/outputs.md): every output file and its content.
