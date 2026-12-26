# Scope and checks

## Interpretation and status

- The equations describe the ordinary weak-field radial pulsation problem with an assigned first adiabatic exponent. Equation (49) of arXiv:1309.0495v3 gives the radial equation. Density is normalized to the mean and pressure is scaled to give P′=−ρm/r². Compositional stratification and density discontinuities are allowed. There is no common barotrope, nonradial stability requirement, central pressure cap or claim about relativistic stars.
- The point-core uniform-envelope comparison has historical precedent. Prasad, MNRAS 108 (1948), 414–416, treats the case in which the envelope has twice the point mass. Section 12 checks this ratio directly and uses a different inertia for the series certificate.
- Searches for fundamental radial pulsation bounds, inertia, homogeneous envelopes, central concentration and density profiles did not identify an eventual uniqueness theorem for this capped class. The negative search is limited and cannot exclude other prior work.

## Analytic checks

- The mean-density convention gives m′=3ρr², moment ratio p=5∫ρr⁴ and normalized pressure without a factor three. The true quotient reduces to a comparison with uniform density in the original mass field after averaging dilated eigenfunctions in squared norm.
- Direct monotonicity of the derivative contribution to the local energy is not required. The weighted dilation integral has a positive derivative by the auxiliary flux bound. The proof also covers the singular comparison by its regular Frobenius branch.
- The core scale is a=(μ/C)^(1/3). The actual saturated radius differs by O(a³). A tangent bound for the mass distribution, the inner suppression estimate and a ground-state identity control contributions from mass off that scale. The annulus parameter is fixed until the lower limit is taken. The strict inequality β<1/2 makes the core value negligible in the final energy estimate.
- Holding C fixed instead gives a different expansion near p=1. The example with C=2 has the same total mass, radius and inertia for both profiles. It disproves a uniform extension across all feasible pairs. It does not disprove eventual uniqueness at any fixed p.

## Computation

The rational certificate checks all trial and denominator conditions before using the stated estimates. The numerical two-region element calculation uses 1400 and 2800 elements per region for the four half-inertia examples. Mesh refinement and direct test of the finite reversal are secondary checks. The singular endpoint certificate matches two positive expansions at 9/10 and uses interval bounds on both omitted tails.

An independent calculation used 100-digit matrix arithmetic on larger power bases and agreed with the reported benchmark figures. A separate review of the analytic reductions, capacity estimate, opposite order of limits and executable checks found no outstanding inconsistency. This is an internal audit. No external review or exact finite-cap classification is claimed.
