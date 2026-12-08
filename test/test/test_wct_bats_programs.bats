#!/usr/bin/env bats

# The wct-bats.sh program wrappers must work with a Waf build and without
# one (CMake build or install, programs found on PATH).

bats_load_library wct-bats.sh

@test "wct-bats wire-cell wrapper runs wire-cell" {
    cd_tmp
    run wire-cell --help
    echo "$output"
    [ "$status" -eq 0 ]
    [[ "$output" == *"wire-cell"* ]]
}

@test "wct-bats version wrapper reports a version" {
    run version
    echo "$output"
    [ "$status" -eq 0 ]
    [ -n "$output" ]
}
