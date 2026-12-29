# Inferring disconnection and testing a local decision

Use bash replay.sh logs to check the recorded histories. Use WORKERS=5 bash replay.sh all on a fresh extraction with Linux, GNU C++17 and the root Python requirements to reintegrate these arms. The builders instrument ../net/graph.cpp and use ../net/speed.py. Script generation is deterministic. The first solver compiles separate entries for 64 and 128 sites. The later builders also generate the Python entry points extended.py, persistent.py and confirmed.py. The full mode needs sibling net/ and confirm/. No outside files or network requests are needed. The flags for the recorded runs use native double-precision SIMD on x86 with AVX-512. Other platforms can produce changed switch histories. Each C++ build uses its own shared object name.

## Study sequence and frozen inputs

These files document internal planning, without public preregistration. They distinguish prior inspection, pilot, confirmation and additional tests. The graph is a chain of four cycles of length 16 unless otherwise indicated. Every paired run uses the same initial conditions. The score is computed before switches. A link is always observed with the other active connections at that time. All motion is simulated from the original fresh network at time zero.

| Records | Interpretation |
| --- | --- |
| plan.md, audit, audit_lag | Earlier exploratory 96 starts shared with confirm/. Calibration of the time comparison and verification of the old code. |
| primary, addendum.md, extra | First 192 fresh draws and additional threshold designs using those same draws. |
| pilot | Five time comparison rules on the 96 previous starts. The short rule was chosen using the highest mean Q in this subset. |
| confirm_plan.md, final | 512 fresh draws under seven policies. The random control probabilities are fixed from pilot. Pilot draws never enter the confirmation measure. |
| transfer, general | Five stress graphs. Only 64 distinct starts per graph. Two policies in general share the same labels and initial states as the four in transfer. |
| large_plan.md, large | Separate 256 fresh starts for eight 16-cycles at N=128. No recalibration. |

## Simulation columns

Files ending in _blocks.csv give the graph, seed, policy, block number from 1, Q and counts of opening, review or check, issued acceleration command and cap. Each block lasts 20,000 time units. Use blocks 5–10 for the article score. Files ending in _reviews.csv give the graph, seed, policy, time tick (0.4 units), edge (zero based), signed phase difference x, signed post-switch relative velocity v at the current tick, endpoint separation label sep, phase condition eligible, command act, gap age in ticks and the number of connected ordered pairs. Extended runs also record the velocity 100 ticks earlier (v40), v160 when available and retry index repeat when relevant. An unused column or an unavailable earlier measurement contains zero. Assess availability from age. Policy C has no reviews. The simulator checks every reachability label against the alternate route in the potential cycle. Relative velocity is evaluated directly from the two endpoint equations. The controller input can be observed at the endpoints. It never contains a graph index, a population size or a target score.

- C, H, O and S denote protection, phase only, actual reachability and one speed reading. S passes when phase eligible and |v| > 1e-5. Y is called yoked in files. Its randomized decision depends on check number, with probabilities matched in the pilot. No realized counts were forced.
- D2 is one, R is short. D2 compares two velocities 40 units apart with a tolerance of 0.10 times current speed in magnitude. R allows three further checks. tight, wait and strict refer to 0.02 with no retry, 0.10 with ten retries and 0.02 with ten retries, respectively.
- Preliminary comparisons low and high move the speed floor to 1e-6 and 1e-4. phase imposes a lower bound of 0.09 on the original phase test. product requires |x v| above 0.09 h/P. lag40 and lag160 use the same speed floor and a looser fractional change threshold 0.5. rand thins commands using the earlier rate of 183/1023. All keep the original phase test and clock.

## Summaries

analyze.py checks every clock-eligible action against its stated inputs (with randomized controls analyzed from recorded realizations), conservation of record counts and continuity of the stored delayed value at retries. It produces paired effects.csv, fractions.csv, the exact single-reading agreement test, diagnostic counts and the common-history table states.csv. Bootstraps use 30,000 whole initial states with replacement per family. pairing.py uses the same observation records to estimate classification rates at the same oracle states, preserve dependence of events from one trajectory, generate Fig. 5 comparisons and quantify paired differences (gaps.csv). The operating curves use |x|, |v| or a swept fractional change q conditional on the fixed speed floor. The companion verification verify_local.py implements the actual R predicate using no reachability labels, checks retries, summarizes later commands separately from initial eligibility, and analyzes the additional group at N=128. No interval describes all families simultaneously.

Phase, earlier velocity and time availability are exact in these records. See ../noise_v, ../lag_noise and ../retry_noise for independent measurement-error analyses. The scripts archive every review used in these tables, including the transient. They do not store every individual phase at every tick.

Notation in the internal design notes, diagnostic columns and verification output uses L for D2 (two readings and no retry). The article calls this rule D2 to distinguish it from the exposure-limited path L in the separate return-time experiment.
