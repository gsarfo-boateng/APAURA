#!/usr/bin/env bash
# Run after the full existing integration suite, which generates these fixtures.
set -euo pipefail
cd "$(dirname "$0")/.."
OUT="${1:?Provide a new output directory}"
mkdir -p "$OUT"
OUT="$(cd "$OUT" && pwd)"
apaura() {
    if [[ -n "${APAURA_NATIVE_EXECUTABLE:-}" ]]; then "$APAURA_NATIVE_EXECUTABLE" "$@";
    else java -jar target/APAURA.jar "$@"; fi
}
for MODE in run-direct run-isoquant run-3seq; do
    SAMPLES=examples/samples.tsv
    if [[ "$MODE" == run-isoquant ]]; then SAMPLES=examples/isoquant/samples.tsv; fi
    apaura "$MODE" --samples "$SAMPLES" --gtf examples/mini.gtf \
        --control control --case treated --cluster-distance 0 --min-gene-reads 10 \
        --min-site-reads 5 --min-pau .01 --gene-test dm-permutation --out "$OUT/$MODE"
done
apaura run-direct --samples examples/architecture/samples.tsv --gtf examples/architecture/architecture.gtf \
    --control control --case treated --cluster-distance 0 --min-gene-reads 10 --min-site-reads 5 \
    --min-pau .01 --gene-test dm-permutation --out "$OUT/architecture"
cat > "$OUT/sc_samples.tsv" <<'SAMPLES'
sample_id	condition
C1	control
C2	control
T1	treated
T2	treated
SAMPLES
python3 - "$OUT" <<'PY'
import csv,sys
from pathlib import Path
out=Path(sys.argv[1]); sites=list(csv.DictReader(open('tests/sc_synthetic/sites.tsv'),delimiter='\t'))
with open(out/'sc_counts.tsv','w') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['sample_id','group','site_id','count'])
    for sample in ('C1','C2','T1','T2'):
        for group in ('ALL','ALT'):
            for site in sites:
                is_first=site['site_id'].endswith('PAS1')
                hi=(is_first==(sample.startswith('C'))) if group=='ALL' else is_first
                w.writerow([sample,group,site['site_id'],90 if hi else 10])
PY
apaura sc compare --sites tests/sc_synthetic/sites.tsv --samples "$OUT/sc_samples.tsv" \
    --counts "$OUT/sc_counts.tsv" --control control --treated treated --min-sample-count 1 \
    --min-condition-count 2 --out "$OUT/sc_replicated"
python3 - "$OUT" <<'PY'
import csv, math, sys
from pathlib import Path
out=Path(sys.argv[1])
def rows(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
for mode in ('run-direct','run-isoquant','run-3seq'):
    root=out/mode
    g=next(r for r in rows(root/'apa.tsv') if r['gene_id']=='GENE1')
    assert math.isclose(float(g['pvalue']),1/3,abs_tol=1e-8),(mode,g)
    assert g['changed_mechanisms']=='none' and g['apa_direction']=='shortening',(mode,g)
    assert math.isclose(float(g['effect_size']),.55,abs_tol=1e-8),(mode,g)
    assert all(float(r['fdr'])>=float(r['pvalue']) for r in rows(root/'apa_sites.tsv') if r['pvalue']!='NA')
    d=rows(root/'details/exchangeable_dm_statistics.tsv')
    assert {r['level'] for r in d}=={'gene','site','mechanism'}
    assert all(r['status']=='limited_permutation_resolution' for r in d if r['pvalue']!='NA'),d
for fname in ('apa.tsv','apa_events.tsv','apa_sites.tsv'):
    assert (out/'run-direct'/fname).read_bytes()==(out/'run-isoquant'/fname).read_bytes(),fname
arch=rows(out/'architecture/details/exchangeable_dm_statistics.tsv')
assert {'TUTR','ALE','IPA'}.issubset({r['hypothesis_id'] for r in arch if r['level']=='mechanism'})
for r in rows(out/'architecture/apa.tsv'):assert r['changed_mechanisms']=='none',r
sc=rows(out/'sc_replicated/details/all_results.tsv')
assert len(sc)==4,sc
for r in sc:
    assert r['distribution_test']=='SAMPLE_LABEL_PERMUTATION_JS_RESOLUTION_LIMITED',r
    assert float(r['distribution_pvalue'])>=1/3-1e-6,r
    assert r['qvalue']=='NA',r
for r in rows(out/'sc_replicated/details/apaura_usage.tsv'):
    assert r['formal_support']=='no' and r['evidence_status']=='limited_permutation_resolution',r
for r in rows(out/'sc_replicated/apa.tsv'):assert r['fdr']=='NA' and r['changed_mechanisms']=='not_tested',r
for r in rows(out/'sc_replicated/details/condition_x_group_interactions.tsv'):assert r['qvalue']=='NA',r
print('PASS: exchangeable raw-count gene/site/mechanism paths; direct/isoquant equivalence; replicated SC resolution and diagnostic-only interactions')
PY
