# When does breaking one link improve network connectivity?

Replication material for the manuscript by Pilwon Kim (UNIST). Release 2.0, 29 December 2026. Correspondence to pwkim@unist.ac.kr. All observations are numerical. The code and recorded arrays are supplied to check the methods and results of this study.

## Short reproduction from recorded runs

Extract the ZIP into a writable directory. From the directory containing this README, the following commands check the original files, create a Python environment, repeat the paired analyses and rebuild the five figures. Use Linux and Python 3.12. The archive includes no compiled libraries.

```bash
sha256sum -c SHA256SUMS
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
bash replay.sh logs
```

The logs mode reads the supplied simulation records. It checks all local signs and pair-time identities, recomputes statistical summaries from trajectories and creates figures/Figure_1.pdf through Figure_5.pdf. It rewrites summaries in place. Check the original hashes before rerunning. Use a separate extraction to keep a reference. No network access or external data is required once the dependencies are installed. End-to-end integration is optional and substantially more expensive.

## Numerical replay

Use GNU C++17 and Bash on Linux for the compiled solvers. Run from a second extraction. For the recorded Linux x86 native AVX-512 optimization settings use

```bash
WORKERS=4 ARCH=recorded FAST_ARCH=recorded bash replay.sh all
```

The all mode rebuilds the solvers and replaces every simulation data block in the current experiments, including the large paths. The historical calibration sample in transfer/calibration_raw.csv remains a fixed input. For a shorter solver test use `WORKERS=4 bash local/replay.sh`. For general compiler settings omit ARCH and FAST_ARCH, set CXXFLAGS where indicated in net/README.md and adjust worker count for memory. For long thresholded histories even small floating-point changes can affect later branches. The default logs mode gives the archived comparison without relying on a compiler. Exact-arithmetic mathematical results in the supplement refer to the stated map. They are independent of the platform-specific floating point tests.

## Reading the files

The article uses Q for the probability that two uniform vertices with replacement belong to the same active component. A change in 100 times the time average of Q is in percentage points. The mean size experienced by one vertex is N times the time average. C protects neighbors throughout a gap. H reviews with the multiplier two and switches to acceleration below the half-angle. Replayed actions A and C at a single decision differ from entire policies. Counts of openings include repeats. Start labels are part of the random seed together with graph size. Each new paired estimate uses whole starts for resampling.

| Article material | Files and interpretation |
| --- | --- |
| Section 3, S1 | local/predict.py calculates the sufficient test before simulation. local/validated.csv holds 4,891 separate solver comparisons against the predictions. These are designed grid points with shared initial data. The extra 1,440 perturbations in stress.csv concentrate on the sign change. |
| Figure 1, S2 | local/repeat.py and repeat.cpp compute a scalar prediction and a direct hybrid integration. repeat.csv holds 770 cases with the integer number of failures n and cumulative absent time E. The three-site trace is evaluated in plot.py. |
| Figure 2, Table 1, S3 | trip/raw and trip/bands contain the paired integer records. decisions.csv gives the complete indicator and per-decision differences. The effects.csv families full and age refer to sums over the observation interval. The complete family refers to averages over 1,433 decisions followed for 18,000 time units. See trip/README.md for the array schema and sensitivity controls. |
| Figure 3, Table 2, S4 | net/ contains 24 discovery and 64 validation starts per graph. Validation endpoints are reused inside the bracket files. Use bracket_24.csv for the common simultaneous family. The code -1 for angular weight always means uncapped recovery. |
| Testing the forecasts | transfer/ contains fixed historical block scores, dated internal protocols, forecasts and follow-up checks. It reads net/ as a sibling directory. The digests check protocol identity and do not establish external registration. |
| Alternate routes | extra/ tests four linked cycles. access/ is exploratory and reuses the same draws. confirm/ uses 96 new starts and a fixed random control for Figure 4. three/ tests three linked cycles on independent starts. These modules also need the source files in net/. |
| Smooth stochastic law | hazard/ contains six trajectories for each of 32 starts. Exponential thresholds are shared by edge and opening order. Its slow control checks sensitivity to the high connectivity under the primary constant rate. |
| Larger paths, S5 | bench/raw contains 136 archived trajectories on 68 matched draws. The H2 filename indicates H with review multiplier 2. The new analysis uses the last six blocks of each run. The count of positive paired changes is 66. |
| Figure 5, S6 | sensor/ contains all graph tests of velocity sensing. Read its README for the policies, pilot and confirmation split and interval families. noise_v/, lag_noise/ and retry_noise/ cover measurement noise for the three local rules. |
| Plots | plot.py uses only analytical expressions and the supplied data. Graph drawings mark inactive edges schematically. All figures in the article are vector PDF files. |

The clock experiment holds the empirical deadline pools fixed when computing uncertainty. The experiment with forced deadlines is a diagnostic with access to future information. Only the two endpoint reachability filters in the modular comparison inspect global connectivity to make decisions. Neither the simulation horizons nor the number of starts should be taken to imply a positive infinite-size or joint long-time limit.

The required information for a data repository citation (creator, title, version and date) is in CITATION.cff. The archive does not assign a DOI.
