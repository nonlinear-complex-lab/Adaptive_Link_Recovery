# What the mixed guard alone excludes

Assume 0 ≤ λ ≤ 1, common cap P, angular threshold h = π/2 and deadline 0 < D ≤ P. Let a gap recover on the first tick n with

    (1−λ)n Δt/D + λ |x_n|/h ≥ 1,

or at the cap if earlier. Since circular distance satisfies 0 ≤ |x|/h ≤ 2, define

    L(D) = D max(0,(1−2λ)/(1−λ)),
    U(D) = min(P,D/(1−λ)),

taking L=0 and U=P at λ=1. The lifetime belongs to [L(D),U(D)] in continuous time. This follows by substituting the largest and smallest permitted angle, respectively. For discrete time with D and P in ticks, replace both bounds by ceilings in ticks and enforce a minimum of one tick. The inequalities concern the mathematical guard and can be rounded outward for floating-point tolerance.

Consider three internally connected blocks X,Y,Z of sizes a,b,c with only the two bridges XY and YZ between them. A decision triggers XY's opening while YZ is still open in both branches, with the same age s and the same assigned D. Throughout the remaining horizon T suppose that C leaves XY active, the only subsequent bridge events are closures, and the split copy has YZ and XY closure times A and B relative to this opening. Write C for the YZ closure time in the protected copy. Truncate all three at T. Let D_B be the deadline assigned to XY in the split copy. Put

    A_lo = min(T, max(0,L(D)−s)),
    C_hi = min(T, max(0,U(D)−s)),
    B_lo = min(T,L(D_B)).

Using the pair-time balance, gain is impossible whenever

    (a+b)c C_hi ≤ bc A_lo + ac max(A_lo,B_lo) + ab B_lo.

Indeed the right side bounds below all disconnected cross-block pair-times in the split copy, and the left side bounds above the corresponding cost under protection. This is a one-sided pre-event exclusion if the deadlines are assigned before release and the specified event pattern is secured. It needs no forecast of actual angular velocities. Otherwise its use is conditional on that pattern.

For continuous time, a complete episode, and λ < 1/2, the original bridge can save at most 2λ D/(1−λ) and the new one costs at least (1−2λ)D_B/(1−λ). A necessary condition for strict improvement is therefore

    λ > ρ D_B / [2 (D + ρ D_B)],  ρ = ab / [(a+b)c].

The same necessary condition extends trivially to λ ≥ 1/2. In particular equal block sizes and equal deadlines exclude improvement for λ ≤ 1/6. The continuous bound uses the largest possible difference between the two branches, not the advance of one branch relative to its D. The stronger clipped inequality above applies to finite step size or early truncation.

With a random new deadline the per-event inequality conditions on D_B. A deterministic probability bound follows by taking the cumulative probability of the deadlines short enough to escape exclusion in a specified ensemble where the isolated-episode assumptions hold. Conditioning on eligibility, survival or event pattern can change the law of the deadline. The exclusion does not control signs for recurrent openings, alternative routes, or the full H-versus-C policy comparison, where the empirical forecasts in protocol.md are evaluated.
