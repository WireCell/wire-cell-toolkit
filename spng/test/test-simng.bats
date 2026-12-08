#!/usr/bin/env bats

# Run the simng libtorch simulation in a full wire-cell job.

bats_load_library wct-bats.sh

run_simng () {
    local strategy="$1" ; shift
    local ext="pkl"
    if [ "$strategy" = "gen" ] ; then
        ext="npz"
    fi
    local depos="$(resolve_file test/data/muon-depos.npz)"
    local cfg="$(relative_path test-simng.jsonnet)"
    local name="simng-${strategy}"
    local log="$name.log"
    local out="$name.$ext"
    # "command" bypasses wct-bats.sh's wire-cell() which needs a waf build.
    run_idempotently -s $cfg -s $depos -t $log -t $out -- \
        command wire-cell -l $log -L debug \
            -A name=pdhd -A anodeid=3 -A input=$depos -A output=$out \
            -A strategy=$strategy $cfg
    [[ -s "$out" ]]
}

@test "simng dense pdhd anode 3" {
    cd_tmp
    run_simng dense
}

@test "simng block pdhd anode 3" {
    cd_tmp
    run_simng block
}

@test "gen reference pdhd anode 3" {
    cd_tmp
    run_simng gen
}

# simng (via SPNGSimMergeFaces + SPNGSimFrame + SPNGTdmToFrame) and gen
# write ADC frame files of the same layout; without noise and fluctuation the
# dense strategy reproduces gen's ADC to within float rounding (1 ADC).
@test "simng dense frame reproduces gen adc" {
    cd_tmp
    local depos="$(resolve_file test/data/muon-depos.npz)"
    local cfg="$(relative_path test-simng.jsonnet)"
    for strategy in gen dense ; do
        command wire-cell -l adc-$strategy.log -L info \
            -A name=pdhd -A anodeid=3 -A input=$depos -A output=adc-$strategy.npz \
            -A strategy=$strategy -A noise=no $cfg
        [[ -s adc-$strategy.npz ]]
    done
    run python3 - <<'PYEOF'
import numpy as np
def load(fn):
    f = np.load(fn)
    k = [x for x in f.files if x.startswith('frame')][0]
    i = k.split('_')[-1]
    return f[k], f['channels_*_' + i]
g, gc = load('adc-gen.npz')
d, dc = load('adc-dense.npz')
assert sorted(gc) == sorted(dc), "channel sets differ"
row = {c: r for r, c in enumerate(dc)}
diff = np.abs(np.array([d[row[c]] for c in gc]) - g)
print("max |adc diff|", diff.max(), "nonzero", (diff > 0).sum())
assert diff.max() <= 1
assert (diff > 0).mean() < 1e-5
PYEOF
    echo "$output"
    [ "$status" -eq 0 ]
}
