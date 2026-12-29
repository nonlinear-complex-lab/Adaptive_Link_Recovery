# Prospective sign forecast on unseen graph ensembles
Frozen 2026-12-29 KST, before inspecting any new path, junction or bypass output. This is a within-project precommitment, not registration with an external registry.

Observables and controls
------------------------
Let G denote 100 times the difference of the final-window ensemble mean Q under H and C. Use crossover controls with a common P=18,000 cap only. Evaluate N=64 paths, three-arm trees and a one-loop bypass graph on the fixed grid 0, 1/4, 1/2, 3/4, 1. Matched H/C starts within each graph and grid value. No parameter is fit on the new runs. The working comparison is an ensemble mean at fixed lambda. An individual trajectory need not have this sign. The previous manuscript's Figure 4a reports old, pooled N=64/128 path effects of -2.21 pp (scheduled) and +4.91 pp (angular). They are separate from the target runs.

Primary benchmark
-----------------
Predict G0(lambda) = -2.21 + 7.12 lambda in pp. This is the endpoint secant prediction for an affine influence of the guard weight. Its zero is 2.21/7.12 = 0.310393..., predicting -,-,+,+,+. This is a falsifiable approximation, not a consequence of the dynamical equations. Its numerical endpoints come from prior work, not the new path results.

Kinematic alternative
---------------------
For the mixed guard (1-lambda)t/D + lambda |x|/h with h=pi/2 the normalized angular distance lies in [0,2]. The earliest allowed return is D max(0,(1-2lambda)/(1-lambda)) for lambda<1, rounded up to the simulation grid. The maximum advance compared to D as a fraction of D is r=min(1,lambda/(1-lambda)), r(1)=1. Use G1(lambda) = -2.21+7.12 r, hence zero 2.21/(7.12+2.21) = 0.23687..., predicting -,+,+,+,+. The envelope is exact for guard eligibility. Assuming its fractional relief is realized in linear proportion by the policy gain is a deliberately strong extrapolation. At lambda=1/4 the two forecasts disagree. Do not select either model based on outcomes.

Reporting
---------
Use all starts in each capped graph cell. For both predictions report bias and sign relative to sample means, and sign verdicts (supported, contradicted or unresolved) from paired uncertainty intervals simultaneous across all 15 cells. Use a matched-label nonparametric bootstrap of complete starts with 30,000 draws at fixed seed 277486 and a common max-standardized-absolute-deviation critical value. Also report pointwise t-intervals. Provide a nonparametric grid bracket between adjacent sign-changing means (descriptive only; don't infer continuity). Report all cells and do not discard unresolved cells from the denominator. Check if N=64 path results duplicate the previous grid endpoints before interpreting as external validation. Neither scheme implies a unique transition, a phase transition, or a prediction for independent time and size limits.
