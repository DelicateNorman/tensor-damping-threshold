# Research record

The [22 selected timestamped excerpts](actions.jsonl) document the sources, analytical work, checks and revisions. Unrelated activity and private session data are omitted.

## Sources and scope

The [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-091271/) listed two accepted comparisons. We read Sun's full rotation and explicit sufficient regions ([12350](https://github.com/OpenRSI-Foundation/physics-commons/issues/12350)) and Ma's all-opacity small-fraction theorem and adjoint ([12463](https://github.com/OpenRSI-Foundation/physics-commons/issues/12463)). We checked the original model and the discussion of Fig. 2 in [Loverde and Weiner](https://arxiv.org/abs/2208.11714v2). Physics Commons and OpenAlex searches did not locate this all-opacity result through the double root. These searches have limited coverage.

## Development and tests

1. The angular memory equations give a way to eliminate the imaginary part of the relaxation coefficient in a power calculation. Normalizing by the positive collisionless solution and using a backward weight gives a signed quadratic form. Its derivative includes a negative term involving the difference of two wave ratios. Simply omitting that term would not give a valid lower bound.
2. Subtracting a time-dependent square of the same difference changes its coefficient and introduces a mixed term. Completing the angular squares then leaves a single sign estimate, checked separately near zero and at later times. The angular weight comparison near zero uses a ratio of integrals of decreasing functions. The endpoint $p=1$ requires the equality argument in Section 8 because the direct relaxation term has zero real part.
3. To reach the critical fraction we replaced the constant logarithmic derivative bound by a curved barrier. The positive angular derivative contributes an excess of order at most the square root of time, with coefficient bounded by an explicitly integrated moment. The barrier derivative absorbs that excess at the double root. The same argument does not pass the threshold.
4. A separate unscaled series proof bounds the collisionless derivative. Direct Taylor integration, angular moment identities and rational estimates check the constants. A symbolic Hermitian matrix calculation checks the corrected quadratic identity for finite numbers of streams, including a five-stream exploratory run. The distributed test uses up to three for speed. All four deliberate corruptions were rejected.
5. Real-axis transport independently tested eight combinations of fraction, exponent and interaction strength. Both cutoffs gave positive power differences. These checks cannot determine the strict sign over the full range or the infinite-time limit. Sections 1–8 give the analytic argument.

OpenAI Codex (gpt-6.3-astra high) assisted with research, derivations, program development, cross-checks and writing. Equal solver contributions.
