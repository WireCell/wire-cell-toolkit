# What the particle network is asked

`ParticleNet.h` (pr_ml doc 123) turns the pieces of an event, their values, the values of the track fit and the rows of possible parents into the arrays that the file of the first particle network wants. The network hangs pieces on each other; `TorchTensorSetService` asks it. Pure functions, not called by any component yet.

- `first_input` makes the thirteen arrays, in 32 bits as in training. The file scales all values itself.
- `start_values` works out the twelve values per piece that depend on the found start of its interaction.

**The order of roundings matters in two of the twelve.** How far a line, or a trunk's axis, misses the start is a small difference of two large squares. In 32 bits the order of the roundings changes it by up to .005 in the logarithm, and that moves an answer of the network by up to .002. The networks were trained with torch, so its order is repeated: a length has one rounding per term (fused multiply-add), a product of two vectors has every term rounded. The code says so explicitly and does not depend on what a compiler may fuse. `doctest_particle_net.cxx` holds three ends of lines from stored events against torch's numbers and fails if the order changes.

```
build/clus/wcdoctest-clus -tc="particle net*"
# against the Python programs, from image points to the network's answers: page d123_PORT_G_RESULT_r1.md in pr_ml doc 123
```
