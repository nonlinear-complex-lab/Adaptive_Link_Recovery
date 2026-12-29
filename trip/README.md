# Decision-level timing interventions in the adaptive oscillator chain

## Reproduction

From this directory, use `bash replay.sh` to reconstruct the numerical tables from the recorded arrays. The default mode needs Python 3.12, NumPy, pandas and SciPy. The distributed runs used NumPy 2.3.5, pandas 2.2.3 and SciPy 1.17.0. Run from a fresh copy when changing settings. Files are rewritten in place.

To repeat all integrations on a compatible Linux AVX-512 host, use `ARCH=recorded WORKERS=3 bash replay.sh all`. The recorded build uses GNU C++17, vectorized native optimization and assertions. Omitting ARCH requests portable optimization. The program records all quantities needed for direct integer checks of the policy attribution. Compilers and floating-point options can change the outcome of threshold comparisons. Portable regeneration can yield different individual trajectories. Run one build for both the full and age-capped branches.

- paired.cpp integrates protected H at multiplier 2 and the comparator C. It stores the state just before each eligible acceleration in ascending order of tick and contact. It replays all relevant continuations and aborts unless the integer score at each decision matches the adjacent continuation exactly. It also checks every imposed first closure.
- bands.cpp uses the same kinetics, including the same parent trajectory, to measure contributions during the first 18,000 time units after each decision. It also computes the reversed intervention. analyze.py checks parent scores, event identities, focal closures and endpoint equalities against the full replay.
- run.py draws frequencies and phases using default_rng([39281, N, label]), with 32 labels 277000–277031 at each of N=64 and 128. The starting states are new. The phase step is 0.4. Duration is 200,000 and scoring is over [80,000,200,000). No parameter varies with size. Events at the terminal tick affect no interval.
- original.cpp is a copy of the archived small-chain simulator. verify.py tests policy H and C connectivity scores and the H acceleration sequence against that separate implementation. original_check.csv contains the differences in percentage points and the action-sequence match indicator.
- analyze.py computes all comparisons and confidence intervals. The machine-readable tables use more digits than are appropriate for interpretation. The model and the interventions are specified in the article and its supplement.

## What is held fixed?

For each start, K counts occasions when H would issue acceleration under the half-angle rule. Each such occasion j includes the entire history up to its decision, including any earlier decisions at the same tick. We compare scores from worlds sharing that prefix. Commands that are already active elsewhere finish according to the same rules as in the original model. No new acceleration is issued after the jth decision, although newly opened contacts receive and transmit protection under the ordinary rules. This fallback means the numerical kernels can omit clock records in continuations. They are needed only in the H parent. Incoming A always overrides C, including after a previous decision at the same tick.

| World | Command issued at j | First closure of this source |
| --- | --- | --- |
| C or V(j−1) | C | Natural, denoted tC |
| A or V(j) | A | Natural, denoted tA |
| W | A until closure | Fixed at tC |
| L | A until min(tA,tC), C thereafter while the source remains open | Fixed at tC |
| Z | C | Fixed at tA |

A fixed deadline acts on this source only until its first closure. It may keep the contact off through earlier crossings or close it below the ordinary angular threshold. Forced closure resets fatigue, retaining the actual phase without resetting it. Afterward the ordinary law applies, including all subsequent switches of this contact. If the assigned closure never occurs within the run the source stays open. Neighboring trajectories are free to respond. The interventions use future information only in analysis. The controls are artificial timing interventions and are not proposed as implementable local policies. A forced deadline can change the duration of the source command, the phase at reconnection and the entire subsequent trajectory.

L limits the exposure to acceleration when W would prolong it past tA. It switches to C for any remaining forced wait in those cases. If tC is earlier than tA the exposed time is necessarily shortened, so L and W are identical. Z is available for the age-capped experiment only. It changes the first deadline under C to the one observed with A.

## Estimands and statistical units

The full primary quantities are sums over all K decisions in each chain. Integrated connected ordered-pair counts are integers before normalization. Each row of chains.csv reports the full H and C scores as 100 times mean connection probability and their difference in percentage points. Each entry in the following list is a **sum of differences** rather than a score of a policy that pins every deadline.

- gain = sum(A−C) = H minus continuous protection, exactly.
- route = sum(A−W), rest = sum(W−C), so gain = route + rest.
- limited = sum(A−L), rest_limited = sum(L−C).
- dose = sum(L−W) = route − limited. This compares command rules while keeping the deadline fixed.

The first_ and late_ prefixes split each summand's observation interval at age 18,000 **after the decision** (not after the opening), retaining the original denominator and its intersection with the scoring interval. The prefix of each policy up to the decision is common. For decisions before 62,000 the first component contributes zero. Right-truncated comparisons enter the first component only when their entire difference is within age 18,000. All decisions before the beginning of the scoring window still contribute to the total. Grouping by opening count or realized closure order is descriptive, conditional on outcomes, and not a new randomized experiment.

The complete family averages over individual eligible decisions from ticks 0 through 455,000 inclusive (physical times 0 through 182,000) with full 18,000 follow-up. The scored family restricts these decisions to times 80,000 through 182,000. Both use a ratio of total scores to total decision counts; larger chains and chains with more decisions naturally contribute more. Their denominator within a decision covers only its own 18,000 follow-up. These event-weighted estimands do not telescope to the full policy gain. Each ev_ prefix denotes such a per-decision comparison. The reverse contrast is Z−C, extra is A−Z. Averaging A−W and Z−C gives the mean of two ordered timing interventions. Averaging W−C and A−Z gives the corresponding mean for action. Their sum is A−C. The interaction is (A−W)−(Z−C).

Each bootstrap replicate resamples 32 whole initial states with replacement within each size. All pairs, decisions and arms of the same state remain together. There are 30,000 replicates and the random seed is 271022. effects.csv reports the arithmetic estimate, pointwise percentile endpoints lo and hi, and simultaneous limits simlo and simhi. Each family uses its own 95th percentile of the maximum absolute centered bootstrap shift divided by the marginal bootstrap standard deviation. Counts and direction-specific summaries are descriptive. The families are exploratory and do not account for choices across designs. Intervals are approximate.

## File layout

- raw/N_label_dt.npz contains summary (H and C integrated counts, K, route, rest, dose, gain, conversion from counts to pp) and rows (decision states and scores). The first 20 columns of decisions.csv give these rows. Ticks and contacts are recorded directly, with contacts one-based. tC, tA and tW are first closure ticks, −1 for no closure. thit is the first ordinary threshold crossing under W before or at its assigned closure. xW and xL are the angles at the imposed return (zero placeholders when no closure). hitW and hitL give the corresponding threshold indicators. nC, nA, nW, nL count neighboring openings after the decision through the focal first closure tick inclusive, or through the end if censored. They include repeated openings and may include both neighbors. Durations delayA, delayC and delayL cap at the terminal time.
- bands/N_label_dt.npz contains the same parent integer score in summary[0]. Its rows store the decision index, tick, site, angle, four follow-up scores, four scores clipped to the original scoring window, three closure times and first W crossing, four neighboring-opening counts, first neighboring opening time and site, its return tick and simultaneous-opening indicator, four switch counts, then the score, switch count, return angle and threshold flag in Z. Scores here use only the part after the decision. They cut off at the terminal time if necessary. Use the complete flag for a common follow-up denominator. Where two neighbors open for the first time simultaneously, the lower contact index is selected for order counts and the tie is marked.
- counts.csv summarizes natural opening multiplicity, exposure differences, deadlines and phase below threshold. The delay variables use the full paths, while Z is the short replay.
- order.csv conditions on neighboring openings up to source recovery within a complete follow-up. first_side and first_source denote strict closure order when both are observed. evt_tie counts simultaneous first openings of two neighbors, while tie counts simultaneous returns of the source and the selected first neighbor. any_unique_first excludes simultaneous initial neighbor openings. isolated requires exactly three contact changes on the entire path in A (one adjacent opening and both returns), a single source return in C and no other switch in either branch during follow-up. This strong condition is for diagnosis only.

event_details.csv reports restricted mean remaining times (durations truncated at 18,000), ordered closure comparison counts, neighboring openings through first return up to this cap, and the number of forced closures below threshold in W and Z. The eligible_starts family in effects.csv gives a sensitivity check weighting each start with at least one complete opportunity equally, averaging complete follow-ups within each such start first.
