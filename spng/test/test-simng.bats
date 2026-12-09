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
    run_idempotently -s $cfg -s $depos -t $log -t $out -- \
        wire-cell -l $log -L debug \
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
        wire-cell -l adc-$strategy.log -L info \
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

# All PDHD anodes in one simng tensor set with batched dense convolution
# (simng.batched_sim): the frame holds every channel, and batched (nbatch 6)
# and unbatched (nbatch 0) ADC agree to float rounding (1 ADC).
@test "simng dense batched all anodes" {
    cd_tmp
    local depos="$(resolve_file test/data/muon-depos.npz)"
    local cfg="$(relative_path test-simng.jsonnet)"
    for nb in 0 6 ; do
        wire-cell -l batch-$nb.log -L info \
            -A name=pdhd -A anodeid=all -A input=$depos -A output=batch-$nb.npz \
            -A strategy=dense -A noise=no -A nbatch=$nb $cfg
        [[ -s batch-$nb.npz ]]
    done
    run python3 - <<'PYEOF'
import numpy as np
def load(fn):
    f = np.load(fn)
    k = [x for x in f.files if x.startswith('frame')][0]
    i = k.split('_')[-1]
    c = f['channels_*_' + i]
    o = np.argsort(c)
    return f[k][o].astype(int), c[o]
a, ac = load('batch-0.npz')
b, bc = load('batch-6.npz')
assert len(ac) == 10240, len(ac)
assert np.array_equal(ac, bc)
d = np.abs(a - b)
print("max |adc diff|", d.max(), "nonzero", (d > 0).sum())
assert d.max() <= 1
assert (d > 0).mean() < 1e-5
PYEOF
    echo "$output"
    [ "$status" -eq 0 ]
}
