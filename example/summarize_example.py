#!/usr/bin/env python3
"""Summarise the features found by the TideCluster test example.

Usage: summarize_example.py OUTDIR [EXPECTED_TSV]

Reads OUTDIR/<sample>/ (TideCluster run_all output) and OUTDIR/comparative/results/ and prints one
row per sample plus a comparative summary line. With EXPECTED_TSV (expected_features.tsv), the
counts are compared with the expected ones (the TideCluster version column is ignored); exits 1 if
any count differs.
"""
import csv, json, os, sys

out = sys.argv[1]
exp = sys.argv[2] if len(sys.argv) > 2 else None
samples = sorted(d for d in os.listdir(out)
                 if os.path.isfile(os.path.join(out, d, 'tc_pipeline_stats.json')))
lines = ['\t'.join(['sample', 'TideCluster', 'TRAs', 'TRCs', 'TRCs_with_TAREAN_consensus', 'SSR_TRCs',
                    'TRC_groups', 'TRCs_in_groups', 'kite_arrays', 'HOR_arrays_mult_ge2',
                    'annotated_TRCs_any_hit', 'annotated_TRCs_cov_ge_0.5'])]
for s in samples:
    d = os.path.join(out, s)
    st = json.load(open(os.path.join(d, 'tc_pipeline_stats.json')))
    sf = list(csv.DictReader(open(os.path.join(d, 'tc_trc_superfamilies.csv'))))
    kite = list(csv.DictReader(open(os.path.join(d, 'tc_kite', 'monomer_size_top3_estimats.csv')),
                               delimiter='\t'))
    hor = 0
    for r in kite:
        try:
            hor += float(r['multiplicity']) >= 2
        except (KeyError, ValueError):
            pass
    ann_any = ann_conf = 0
    p = os.path.join(d, 'tc_annotation.tsv')
    if os.path.exists(p):
        for r in list(csv.reader(open(p), delimiter='\t'))[1:]:
            if len(r) < 3 or not r[0]:
                continue
            ann_any += 1
            try:
                ann_conf += float(r[2]) >= 0.5
            except ValueError:
                pass
    lines.append('\t'.join(str(x) for x in [
        s, st.get('tidecluster_version'), st.get('n_tras'), st.get('n_trcs_total'),
        st.get('n_trcs_above_threshold'), st.get('n_ssrs'), len({r['Superfamily'] for r in sf}), len(sf),
        len(kite), hor, ann_any, ann_conf]))
cp = os.path.join(out, 'comparative', 'results', 'trc_satellite_families.tsv')
if os.path.exists(cp):
    rows = list(csv.DictReader(open(cp), delimiter='\t'))
    gen = [c for c in rows[0] if c in samples]
    shared = sum(1 for r in rows if sum(1 for g in gen if r[g].strip()) >= 2)
    lines.append(f'# comparative: {len(rows)} cross-genome groups, {shared} shared by both genomes')
print('\n'.join(lines))

if exp:
    def strip_version(ls):
        return [l if l.startswith('#') else '\t'.join(c for i, c in enumerate(l.split('\t')) if i != 1)
                for l in ls]
    want = [l.rstrip('\n') for l in open(exp) if l.strip()]
    ok = strip_version(lines) == strip_version(want)
    print('# check against ' + os.path.basename(exp) + ': ' +
          ('OK, all counts as expected' if ok else 'DIFFERENT (compare the table above with the expected file)'))
    sys.exit(0 if ok else 1)
