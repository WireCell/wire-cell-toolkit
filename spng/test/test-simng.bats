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
