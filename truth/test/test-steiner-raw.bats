#!/usr/bin/env bats

# pr_ml doc 87 realdata O282 test 2 (O293): steiner_truth --steiner-raw undoes a per-cluster, per-face T0 correction exactly
# (truth/test/steiner_raw_check.py).

bats_load_library wct-bats.sh

@test "truth steiner_truth steiner_to_raw undoes a per-face T0 correction" {
    run python3 "$BATS_TEST_DIRNAME/steiner_raw_check.py"
    echo "$output"
    [ "$status" -eq 0 ]
    [[ "$output" != *FAIL* ]]
}
