# BB144 quantum memory experiments

[中文说明](README.zh.md)

Independent replication of [Shang, Logical-Space Theory of Ordered-Statistics Decoding for Quantum LDPC Codes](https://arxiv.org/abs/2610.24503) and a separate study of BP history and OSD budgets. All samples are independently simulated for the [[144,12,12]] BB code with independent X faults and perfect syndrome measurements. E and E2 are approximations based on the paper's public description. The archive contains no author-supplied data or code.

## Run from the repository root

Use Python 3.9+ with the standard library. The optional native experiments need GCC or Clang with C++17 and __uint128_t plus a POSIX shell on Linux, macOS or WSL. Set CXX to the path of a compiler to override c++.

    python3 run.py test
    python3 run.py reproduce
    python3 run.py test --cpp
    python3 run.py bp
    python3 run.py bp --all

The first command runs Python checks. The second rebuilds and compares all four replication CSV files. The third compiles and tests the native simulator on 5,000 samples. The last two commands run the main BP experiments or the extended suite with timings. Each experiment writes into its own rerun/ directory, leaving the reference data in results/ untouched. A repeated run replaces its generated outputs.

For GitHub, keep .github/workflows/bb144.yml at the repository root on the default branch. Under Actions, select BB144 experiments and Run workflow. Select smoke for a quick check, replication for the fixed-order study, bp for the native study, bp-all for all native controls and timings, or all for both studies. Non-smoke runs attach generated results as bb144-results.

## Verify the results

- [Fixed ordering](replication/results/main.csv) uses 10 independent batches of 5,000 test samples. B and C have 5,663 and 1,778 logical failures respectively. Both lists miss the true class on 822 samples. C alone succeeds 3,921 times and B alone succeeds 36 times. The final aggregate row already includes every batch.
- [Simulated data](replication/results/simulated.csv) contains 2,000 training records and 50,000 test records. Keep hexadecimal fields as strings, with bit 0 at the right. Seeds and the train/test split are included. [Candidate lists](replication/results/lists.csv) use file order to resolve ties.
- [Heuristics](replication/results/heuristics.csv) uses the first test batch only. E uses minimum-weight anchors and a global distance order. E2 uses proportional quotas with largest-remainder allocation and capacity limits.
- [BP results](bp_osd/results/basis.csv) record failures on fallback shots separately from common BP errors. For total logical failures add bp_wrong to errors_fallback once per row. The CS41 prefix corresponds to list A in the fixed-order comparison. Floating-point results and timings may vary by platform.
