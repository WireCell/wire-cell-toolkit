#!/usr/bin/env bats

bats_load_library wct-bats.sh

@test "spng tdm configs detsim" {
    cd_tmp file

    local cfgdir=$(srcdir spng)/cfg
    # make sure we find it via relative path
    local cfile=spng/test-detsim.jsonnet
    local ifile=$cfgdir/$cfile
    local ofile=test-detsim.json
    run_idempotently -s $ifile -t $ofile -- \
                     wcsonnet -o $ofile -P $cfgdir \
                     -A input=depos.npz \
                     -A output=frames-anode%d.npz \
                     $cfile
    file_larger_than $ofile 0

}

# ROI rebaselining is per TPC (tpc.rebaseline_views): PDHD rebaselines the
# induction views U, V and not W; on the "bad" APA (pdhd_badAPA1, TPC 0) V
# acts as collection, so U and W are rebaselined and V is not.  Both SPNG
# graphs (crossview test-spng-tpc and ROI-uniter adc-to-spng) must use
# SPNGMaskRebaseliner with that selection.
@test "spng rebaseline views per tpc" {
    cd_tmp file
    local cfgdir=$(srcdir spng)/cfg
    for det in pdhd pdhd_badAPA1 ; do
        for tpc in 0 3 ; do
            wcsonnet -o tst-$det-$tpc.json -P $cfgdir \
                     -A input=x.npz -A output=y.npz -A tpcid=$tpc -A detname=$det \
                     spng/test-spng-tpc.jsonnet
            wcsonnet -o a2s-$det-$tpc.json -P $cfgdir \
                     -A input=x.npz -A model_file=m.ts -A tpcid=$tpc -A detname=$det \
                     spng/adc-to-spng.jsonnet
        done
    done
    run python3 - <<'PYEOF'
import json
def nodes(fn, typ):
    return [c for c in json.load(open(fn)) if c.get("type") == typ]
want = {("pdhd", 0): [0, 1], ("pdhd", 3): [0, 1],
        ("pdhd_badAPA1", 0): [0, 2], ("pdhd_badAPA1", 3): [0, 1]}
rows = {0: [0, 800], 1: [800, 1600], 2: [1600, 2560]}
for (det, tpc), views in want.items():
    for fn in (f"tst-{det}-{tpc}.json", f"a2s-{det}-{tpc}.json"):
        assert not nodes(fn, "SPNGRebaseliner"), fn + ": legacy rebaseliner"
    mr = nodes(f"tst-{det}-{tpc}.json", "SPNGMaskRebaseliner")
    got = sorted(int(c["name"][-1]) for c in mr if c["data"]["enabled"])
    assert len(mr) == 3 and got == views, (det, tpc, got)
    (cat,) = nodes(f"a2s-{det}-{tpc}.json", "SPNGMaskRebaseliner")
    assert cat["data"]["enabled"] and cat["data"]["rows"] == [rows[v] for v in views], (det, tpc, cat["data"])
print("ok")
PYEOF
    echo "$output"
    [ "$status" -eq 0 ]
}
