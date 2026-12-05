# sondage 0.17.0

Changes since 0.15.0, the previous CRAN release.

## New features

* New `balanced_wr()` draws balanced samples with replacement with the cube
  method of Rubin and Chauvet (2026). The Hansen-Hurwitz estimates of the
  balancing totals are reproduced up to the landing, which relaxes the
  columns of `aux` from the last, and without `strata` the hits sum to `n`.
  Each unit first
  receives the whole part of its expected hits, a departure from the paper
  that lowers the variance when the variable of interest is roughly
  proportional to size. `strata` keeps the number of hits in each stratum
  whose expected hits sum to a whole number, through the stratified cube
  scheme of `balanced_wor()` run with replacement. A stratum without a
  whole sum receives the whole number below or above it, and the total
  then varies. The design has no joint expected hits, so
  `joint_expected_hits()` and `sampling_cov()` stop with an error of class
  `sondage_error_no_joint`.

* New `sample_balance()` measures how well a sample is balanced. It compares
  the design-weighted estimate of each auxiliary total with the true total,
  and measures spatial balance by the local balance measure of Prentius and
  Grafström (2024) or the Voronoi measure of Stevens and Olsen (2004). It
  takes a design object, with any number of replicates, or `pik` with a
  sample. The variables need not be those the sampler used, so designs can
  be compared on one frame.

* New `spread_neighbors()` returns the nearest sampled neighbors of each
  sampled unit on the spreading variables, with every unit tied at the
  `k`-th distance, for local-neighborhood variance estimators of spatially
  balanced samples.

* Cube designs, from `balanced_wor()` and `balanced_wr()`, record their
  landing in `$balance`: the columns of `aux` that `condition_aux` kept, the
  constraints the landing moved without enforcing, for each replicate, and
  the number of units the landing decided. Draws are unchanged.

* `equal_prob_wor(method = "srs")` accepts `prn`. The sample is the `n`
  units with the smallest permanent random numbers, so samples drawn with
  the same PRNs are nested in `n`. The design stays simple random
  sampling when the PRNs are independent uniform draws. `method_spec("srs", dispatcher = "equal_prob_wor")$supports_prn`
  is now `TRUE`.

* `joint_inclusion_prob()` and `joint_expected_hits()` accept a numeric
  vector of inclusion probabilities or expected hits with `method`, and
  optionally `sample`, the units whose submatrix is wanted, in the order
  they should appear. No design object is needed.

* `joint_expected_hits()` computes Chromy's joint expected hits exactly,
  from the closed form of the randomized procedure (Chauvet, 2021), instead
  of by Monte Carlo. No built-in method simulates its joint expected hits
  any more, so an `nsim` given to one is an error, in
  `joint_expected_hits()` and through `sampling_cov()`. It is still passed
  to a registered `joint_fn` that declares it.

* `joint_inclusion_prob()` and `sampling_cov()` are exact for
  `method = "brewer"` with three draws or more on a small frame, where the
  law of the draws is enumerated. With `m` units of `0 < pik < 1` and `n`
  draws among them, the rule is
  `m * sum(choose(m, 0:(n - 1))) <= 20 * 2^20`, which holds for every `n`
  when `m` is at most 20 and up to `m` of 347 for three draws. It is
  stated in `?method_spec`. The high-entropy approximation used before
  can give `pi_kl > pi_k pi_l` for a pair of units with large `pik` where
  the design has the opposite sign, and a Sen-Yates-Grundy estimate could
  then be negative. Larger frames keep the approximation, and the help
  now states this property of it.

* `joint_inclusion_prob()` and `sampling_cov()` are exact for
  `method = "brewer"` when at most two draws remain after the units with
  `pik = 1`. With one draw no two of the other units occur together. The joint probabilities of Brewer's two-unit procedure have a
  closed form and equal those of Sampford's method at `n = 2` (Brewer,
  1975). The high-entropy approximation used before was off by up to 710%
  on a pair of a six-unit frame.

* `balanced_wor()` and `balanced_wr()` take `strata` as a character vector
  or a factor, as well as positive integers. The labels only group the
  units, unused factor levels are dropped, a missing value is an error,
  and warnings and conditions name the strata as given. Integer codes
  give the same draws as before.

* `method_spec()` returns `replacement`, `"wor"` or `"wr"`, for every
  method. Whether a unit can be selected more than once is then read from
  one field, whatever the `type`: a balanced method has `"wor"` through
  `balanced_wor()` and `"wr"` through `balanced_wr()`.

* `method_spec()` returns two new declarations. `joint_probabilities` says
  how the joint quantities are computed (`"exact"`, `"approximate"`,
  `"simulated"` or `"none"`), and `joint_zeros` whether a pair can have a
  zero joint quantity beyond the zeros the sample size forces (`"none"`,
  `"possible"` or `"unknown"`). `register_method()` takes both as
  arguments. `variance_family` gains `"systematic"`, `"balanced"`,
  `"spatial"` and `"pmr"`.

* Every condition signaled from R inherits from `sondage_error` or
  `sondage_warning`, and from `sondage_condition`. Fourteen carry a
  specific class with fields, listed in `?sondage_conditions`. Messages
  are unchanged, except where R's own error, a base function's warning or
  a message from the compiled code reached the caller before: an unknown
  argument to `equal_prob_wor()`, `equal_prob_wr()`, `unequal_prob_wor()`
  or `unequal_prob_wr()`, a `method` that is not one name in the joint
  generics, an infinite index in `sample_balance()`, a `NULL` spread in
  `spread_neighbors()`, too few positive sizes in `inclusion_prob()`, and
  an empty vector in `expected_hits()`, which returned `numeric(0)`.

## Bug fixes

* The high-entropy joint probabilities, used by `"brewer"`, `"sps"`,
  `"pareto"` and the cube and by `he_jip()` and `hajek_jip()`, no longer
  take a unit with `pik >= 1 - eps` as certain when at most one draw is
  left to the units below 1. Two such units never occur together, and
  `pi_12` was `1e-7` instead of 0 on `c(1e-7, 1 - 1e-7)`.

* `sampling_cov()` uses a `joint_inclusion_prob()` or
  `joint_expected_hits()` method that the caller defines for a subclass
  inside a function or `local()`. It used the built-in joint before.

* `inclusion_prob()` and `expected_hits()` return a whole number when the
  chance of a unit is one in exact arithmetic, such as a unit whose size
  puts it exactly at the certainty threshold. The value could come out a
  few rounding units away, more on a long frame, and `balanced_wor()` and
  `balanced_wr()` then refused it as a value next to a whole number. The
  sum of the sizes is now compensated, and a result within rounding of 1
  (for `inclusion_prob()`) or of a whole number of at least one (for
  `expected_hits()`) is set to it. `expected_hits()` of a design does the
  same. Other values can change in their last digit.

* `joint_inclusion_prob()` for `method = "sampford"` keeps the digits of a
  rare pair in a design of more than half of the units. Such a design is
  computed on its complement, and the pair was recovered by a subtraction
  that left an absolute error near 1e-16. With
  `pik = c(1e-9, 0.5, 0.5, 1 - 5e-10, 1 - 5e-10)` the pair of the first two
  units was 5.55e-17 where the design gives 1.50e-18, and at `2^-40` it was
  exactly 0, which `sampling_cov(weighted = TRUE)` reported as `NA`. A
  pair below 1e-3 is now a sum of positive terms. Every pair of a small
  unit also carried a relative error of about `.Machine$double.eps / pik`,
  1.3e-8 for a unit at 1e-8. Pairs above 1e-3 move by rounding at most.

* `joint_inclusion_prob()` for `method = "sampford"` keeps the chance that
  a unit near 1 is left out. When as many units as the sample size were
  within about 1e-12 of 1 and `sum(pik)` was exactly whole, each came out
  with probability exactly 1 and `sampling_cov()` gave it a variance of 0,
  where the design leaves it out with probability `1 - pik`. A frame whose
  sum leaves a residue and whose large units are drawn in every sample
  still has 1 on the diagonal, as the design realizes.

* `joint_inclusion_prob()` with `sampled_only = TRUE` or `sample`, and
  `he_jip()` with `sample_idx`, agree with the full matrix at the pole of
  the high-entropy coefficients. The full matrix replaced a denominator
  within 1e-15 of 0 and the submatrix did not, so with
  `pik = c(0.75, b, b, b)`, `b = 0.25 - 2^-54`, the pairs of the first unit
  were 0.25 in one and 0 in the other.

* `balanced_wor(method = "lpm2")` keeps its sample size at a large `eps`.
  Each value set to 0 or 1 within `eps` moves up to `eps` of mass, and the
  last unit was drawn on what had accumulated, so at `eps = 1e-6` and
  N = 40,000 about 2 draws in 50 stopped with a size error. The last unit
  now goes to the nearer of 0 and 1, as in `scps`. Seeded draws at the
  default `eps` are unchanged. A spatial draw that still misses its size
  stops with `sondage_error_invalid_sample` and a message that names
  `eps`, for a single draw and for `nrep > 1`.

* `sampling_cov()` for `method = "chromy"` or `"systematic_mr"` centers on
  the expected hits the design realizes. Both draws split each expected
  hit into a whole and a fractional part, and hits of `c(1, 1e-15)` are
  always drawn as `c(1, 0)`. The covariance of that constant had entries
  of 2.2e-15 and a variance of -1e-30.

* The check that `sum(pik)` or `sum(hits)` is a whole number no longer
  depends on the platform. It used `sum()`, which accumulates in a 64-bit
  double on macOS arm64, where 100,000 values of 0.7 miss 70,000 by 1.3e-7
  and the frame was refused. The sum is now compensated.

* The stratum sums of `balanced_wor()` and `balanced_wr()` with `strata`
  are compensated in the same way, as are those of registered balanced
  methods. On macOS arm64, two strata of 30,000 units at 0.1 missed 3,000
  each by more than the tolerance, so the draw warned that the stratum
  sizes were not whole and returned a design with `fixed_size = FALSE`.
  The bounds on the take of a stratum without a whole sum also came from
  an uncompensated sum, so a stratum summing just above 3,000 could be
  held to 2,999 or 3,000 instead of 3,000 or 3,001.

* `equal_prob_wor()` and `equal_prob_wr()` refuse a size that rounds to 0
  for a fixed-size method. `n = 1e-9` is within the whole-number tolerance
  of 0 and returned an empty sample.

* Finite expected hits whose sum is not, such as `c(1e308, 1e308)`, are
  refused with `sondage_error_invalid_hits` by `unequal_prob_wr()`,
  `balanced_wr()` and `joint_expected_hits()`. They stopped with a base R
  error.

* `unequal_prob_wor(method = "cps")` meets inclusion probabilities near 0
  or 1 on their own scale, to a relative error of 1e-6. A `pik` below about
  5e-11 was drawn with probability near 5e-11, 4,854 times a target of
  1e-14, without a warning, so its `1 / pik` weight was off by that factor.
  An exclusion probability `1 - pik` below about 7e-11 was held there the
  same way. Joint inclusion probabilities follow the corrected design,
  pairs of two such units included when more than half the frame is
  drawn, to a relative error near 1e-14 down to `pik` of 1e-100. On
  frames with no `pik` within 1e-3 of 0 or 1, seeded samples were the same
  as before in every case checked.

* `balanced_wor()` and `balanced_wr()` refuse a boundary tolerance `eps`
  above 1e-6, before any random number is drawn. The cube, `lpm2` and
  `scps` set a working value within `eps` of 0 or 1 to that value, which
  moves a unit's inclusion probability or expected hit by up to `eps`. At
  `eps = 0.1` the first unit of a four-unit frame was off by 14 standard
  errors in `balanced_wr()`, and by 7.6 and 23 in the cube and `lpm2` of
  `balanced_wor()`. Draws at the default `eps` are unchanged.

* `balanced_wor(method = "cube")` with `strata` no longer returns a sample
  whose stratum takes differ from the design's. A large `eps` sets values
  within `eps` of a whole number to that number, which moves the balancing
  totals, and a stratum could get the wrong take with the total right. A
  cube draw whose size or stratum takes moved is now refused with
  `sondage_error_invalid_sample`, which names `eps`, in `balanced_wr()` as
  well. A stratum whose sum is whole is checked even when other strata are
  not, and a stratum whose sum is not whole must get its floor or its
  ceiling, given in the condition's `expected` and `expected_max`. Draws at
  the default `eps` are unchanged.

* `balanced_wor(method = "cube")` keeps auxiliary totals at any scale of
  `aux`. The flight treated a pivot below an absolute 1e-12 as zero, so a
  column whose `aux / pik` values were near 1e-14 held its total in about
  two thirds of draws, and `condition_aux = TRUE` lost columns near 1e-175
  or 1e200. Columns on ordinary scales give the same draws as before.

* `balanced_wor()` with `method = "lpm2"` or `"scps"` works at any scale of
  `spread`. Squared distances overflowed for coordinates near 1e155 and
  underflowed near 1e-170, so every unit tied. Ordinary coordinates give the
  same draws as before. A column that is constant, at any value, changes
  no draw. A frame in which the smallest and the largest difference between
  two values of a column are more than about 2^1000 apart is refused, since
  their squares fit no single scale.

* The cube flight of `balanced_wor()` no longer stalls on balancing columns
  constant in `aux / pik` within groups, such as `pik * (strata == h)` or a
  0/1 dummy with equal `pik`. About 1% of draws at `N = 2000` failed with
  "did not converge after 4000000 iterations". Draws that completed before
  are unchanged.

* `joint_inclusion_prob()` and `sampling_cov()` refuse a cube design of
  random size, drawn with strata whose `pik` do not sum to whole numbers,
  with `sondage_error_no_joint`. They returned the high-entropy matrix of a
  fixed-size design, whose covariance summed to 0 while the size varied.

* `unequal_prob_wor(method = "brewer")` takes its last draw in proportion
  to the `pik` left, the step its exact joints with two draws assume. It
  evaluated `pik * (m - pik) / (m - pik)`, and when the sum had rounded
  away a unit smaller than its last bit, `m - pik` was 0 for a large unit,
  which then had weight 0. `c(rep(1 - 2^-40, 2), 2^-55)` drew unit 3, of
  probability 2.8e-17, in every one of 20,000 samples. Seeded draws on
  ordinary frames are unchanged.

* `joint_inclusion_prob()` for `method = "cps"` keeps the digits of a pair
  of two units with small `pik` in a design of at most half of the units.
  Aires' identity cancels there by the absolute gap of the odds, so such a
  pair lost about `.Machine$double.eps / pik` of its value: 2.6e-4 for
  units near 1e-8 of a skewed frame of 5,000 units, all digits at 1e-14,
  and 0 for units 1 and 2 of `c(1e-20, 2e-20, 0.5, 0.6, 0.9)`. Pairs of
  two units below 1e-3 are now computed from positive terms, as they were
  in a design of more than half of the units, and agree with an
  enumeration of the law to 1e-13. Units with odds below 1.4e-14 were
  also taken as tied and shared the value of their smallest pair.

* `joint_inclusion_prob()` for `method = "systematic"` builds the arcs as
  the draw does, with `pik` scaled to sum to the whole number of draws.
  Pairs the draw never selects together got a positive joint probability
  of the size of the rounding of `sum(pik)`, 5e-11 for units 1 and 3 of
  `c(0.2, 0.3, 0.5 + 5e-11)` and about 1e-15 for the first and last units of
  ordinary frames, so `sampling_cov(weighted = TRUE)` missed those
  structural zeros.

* Systematic joints, of `method = "systematic"` (equal and unequal
  probability) and of `systematic_mr`, are exactly 0 for every pair the
  design never selects together. Pairs whose arcs abut in the intended
  design got a few 1e-16 on frames such as `c(0.2, 0.4, 0.6, 0.8)` or
  `rep(1/3, 6)`, so `sampling_cov(weighted = TRUE)` returned about -1e15
  where it documents `NA`. An overlap of two arcs is now returned as 0
  when it is within the rounding of the probabilities stored between the
  two units, half an ulp of their sum when `sum(pik)` is exactly whole. A
  true overlap within that bound is returned as 0 too, since the stored
  values cannot tell it from an intended zero: `2^-53` between units 1 and
  4 of `c(0.375, 0.625 - 2^-53, 0.375, 0.375, 0.25 + 2^-53)`. A larger
  overlap is kept whatever the length of the frame. The draw and
  the joints share arcs built with compensated sums. A plain running sum let
  the last arc drift from its expected length by 3e-10 at N = 10,000 and
  2.3e-7 at N = 100,000, in the draw and in the joints. Seeded draws are
  unchanged except where the start falls within that drift.

* `joint_inclusion_prob()` for `method = "sampford"` stays within
  `max(0, pik_i + pik_j - 1)` and `min(pik_i, pik_j)` when `sum(pik)` misses
  a whole number by less than the tolerance. The closed forms for equal
  `pik` and for designs that leave one unit out went outside by the size of
  the residue, -8e-12 for units 2 and 3 of `c(1 - 1e-12, 1 - 1e-11, 2e-12)`
  and one or two ulps on ordinary frames.

* The high-entropy joint approximation (`brewer` where it is not exact,
  `sps`, `pareto`, `cube` and `he_jip()`) no longer returns a joint
  probability below `pik_i + pik_j - 1`, which no design can have. It gave
  0.488 for units 1 and 4 of `c(0.9, 0.8, 0.7, 0.6)`, below 0.5. Such pairs
  appear at high sampling fractions, up to 4.5% of pairs at `n / N` from 0.7
  to 0.85 in a sweep of random frames, and are raised to the bound. On those
  frames approximate variances change by up to 9%. Each raised entry is
  closer to the joint probability of any design with these `pik`. The
  marginal defect warning reads the approximation before this step, on
  both routes.

* `hajek_jip()` no longer returns a joint probability below
  `pik_i + pik_j - 1`. Its formula falls below that bound when
  `sum(pik * (1 - pik)) < pik_i * pik_j`, as on skewed frames with a small
  `n`: 0.7875 for units 1 and 2 of `c(0.9, 0.9, 0.1, 0.1)`, below 0.8, and
  gaps up to 0.014 on 0.3% to 1% of lognormal frames with `n` from 2 to 5.
  Such pairs are raised to the bound.

* The CPS calibration warning reports how far the realized first-order
  inclusion probabilities are from `pik`. It gave the error of the unit
  furthest from its own tolerance as that bound, 7.48e-17 on a frame whose
  largest error is 5.16e-8 on another unit. Both units are now given. The
  warning is raised from R with class `sondage_warning_cps_calibration`
  and fields, and a design with one draw (or one unit left out) is
  checked too, where a target such as 5e-17 next to units at
  `1 - 2^-53` is out of reach. Draws and joint probabilities are
  unchanged: the odds the calibration returns are now checked against
  the tolerance before they are used.

* `unequal_prob_wor(method = "cps")` and `joint_inclusion_prob()` refuse a
  `pik` below about 5e-309 in a design that selects more than half of the
  units, with class `sondage_error_invalid_pik`. Such a design is drawn
  through its complement, where the unit has odds of about `1 / pik`, and
  odds beyond the largest double put the unit in every sample:
  `c(1e-310, 1e-310, rep(5/6, 6))` returned units 1 and 2 in each draw,
  with a calibration warning, and a joint probability of 0.357 for the
  pair. The refusal comes before any random number is drawn.

* `joint_inclusion_prob()`, `joint_expected_hits()` and `sampling_cov()`
  refuse a `pik =` or `hits =` in `...` for a registered method, as they do
  for the built-in ones. The argument replaced the design's marginals in
  the method's `joint_fn`, and `sampling_cov()` then mixed the two vectors.

* `joint_inclusion_prob()` refuses a design of a registered balanced
  method whose strata, with sums that are not whole, made its size random,
  with `sondage_error_no_joint`, as for the built-in cube. It returned the
  joint matrix of the fixed-size design. A method registered with
  `fixed_size = FALSE` keeps its `joint_fn`. Such a design records
  `sum(pik)` in `$n`, as the cube does, not the rounded size.

* Three array indexes in the compiled code are formed in 64-bit
  arithmetic: the first entry of the CPS table, the balancing matrices of
  the cube, and the spread of `scps`. Their `int` products overflow once a
  table holds more than 2^31 entries, as a CPS design with `N = 65602` and
  `n = 32801` does, which is undefined behavior.

* `register_method()` checks that `sample_fn` and `joint_fn` accept the
  arguments the dispatchers pass by name, or `...`, and that they have an
  argument for the marginals, which are passed first and without a name.
  A wrong signature failed at draw time with R's "unused argument". The joint generics
  refuse a `joint_fn` result whose diagonal is not `pik` (without
  replacement) or falls below the expected hits (with replacement).

* A design whose method was unregistered, or registered again under
  another type, gets `sondage_error_unknown_method` from the joint
  generics, with a message that says so. It got "not implemented" with
  `sondage_error_no_joint`, and a method registered again as WR received
  the old WOR design.

* The print header shows a sample size in full: `n=1234567`, not
  `n=1.23457e+06`.

* `joint_inclusion_prob()` for `method = "sampford"` no longer stops on
  large designs with "Sampford joint probabilities exceed the
  floating-point range of this platform". The coefficients of its
  polynomials grow like `2^(N / 2)` for a balanced design, and left the
  range near `N = 34000` with `n = 17000`, and near `N = 2000` with
  `n = 1000` where `long double` is a 64-bit double, as on arm64 macOS.
  They are now kept with a power-of-2 exponent per degree. Designs that
  worked give the same values, bit for bit.

* `unequal_prob_wr(method = "chromy")` no longer drops a fractional part of
  expected hits at or below 1e-9. A unit with expected hits of 5e-10 was
  never selected, and one with 2 + 5e-10 always received 2 hits.

## Other changes

* The type of a balanced method without replacement is `"balanced_wor"`,
  beside `"balanced_wr"` of `balanced_wr()`. `register_method()` documents
  `type = "balanced_wor"`, and `method_spec()` reports it for `cube`,
  `lpm2`, `scps` and registered methods. `type = "balanced"`, the former
  name, is still accepted by `register_method()` and registers the same
  type. Code that tests `method_spec()$type == "balanced"` must test
  `"balanced_wor"`.

* `joint_inclusion_prob()` returns, for the exact joints of `cps`,
  `sampford`, `systematic` and `brewer` where it is exact, the first-order
  inclusion probabilities the design realizes on the diagonal, where it
  returned `pik`. `sampling_cov()` centers on that diagonal. A draw meets
  `pik` to the calibration tolerance of 1e-9 for `cps`, and to about the
  residue of `sum(pik)` for the three others, so the two differ by that
  much: 5e-10 on `c(0.2, 0.4, 0.6, 0.8)` with `cps`, nothing beyond
  rounding with the others when the sum is exactly whole. The pairs were
  already those of the drawn design, so the matrix mixed two designs. The
  pairs of each row now sum to `(n - 1)` times its diagonal, the row to `n`
  times it, and the covariance rows to zero, where they missed by 5.16e-8 on a frame whose calibration warns,
  and `rep(1 - 2e-12, 2)`, which always draws both units, has a covariance
  of exactly 0 where it had 2e-12. The stored `pik` and `inclusion_prob()`
  are unchanged, and so are the approximate joints, which keep `pik` on
  the diagonal. In a design of more than half of the units, the `cps` and
  `sampford` pairs are mapped back from the complement with the realized
  probabilities too, and move by up to the same tolerance.

* A whole-number argument (`N`, `n`, `nrep`, `k`, `nsim`) must be within
  `sqrt(.Machine$double.eps)` of a whole number, relative to its size. An
  absolute 1e-4 let `equal_prob_wor(10, 2.00005)` draw 2 units and
  `nrep = 2.00009` give 2 replicates, while `sum(pik)` is refused about
  1e-10 from a whole number. The tolerance never exceeds 1e-5, so
  `expected_hits(1, 100000000.5)` is refused, where 0.15.0 took it as 1e8.

* An abbreviated `method`, `type` or `probabilities`, such as
  `method = "sys"`, still selects its choice but warns with class
  `sondage_warning_partial_match`. Abbreviations are deprecated and will be
  refused in a future version. `register_method()` refuses a name that is
  the start of a built-in name, since registered names are looked up first
  and such a name took over the calls that abbreviated the built-in one.

* `joint_inclusion_prob()`, and `sampling_cov()` through it, refuse an
  `eps` that the method does not use. Only the high-entropy methods
  (`brewer`, `sps`, `pareto`, `cube`) and registered methods whose
  `joint_fn` takes `eps` read it. `sampling_cov(cps_design, eps = 0.2)` was
  accepted and did nothing, while the with-replacement route refused it.

* `expected_hits()` refuses a fractional `n`. Every with-replacement
  sampler requires expected hits whose sum is whole, so a fractional `n`
  gave hits that none of them could draw from. (The realized size of a
  stratified `balanced_wr()` design can still vary around that sum, when
  the strata are not whole.) It treats a negative size as zero with a warning, as
  `inclusion_prob()` does, where it refused it.

* `equal_prob_wor()` with `"srs"` or `"systematic"`, and `equal_prob_wr()`,
  refuse `n = 0`, as the other dispatchers do for a fixed-size design.
  `"bernoulli"` keeps an expected size of 0, as `"poisson"` does.

* `he_jip()` and `hajek_jip()` take the units as `sample`, the name the
  numeric route of the joint generics, `sample_balance()` and
  `spread_neighbors()` use. `sample_idx` keeps working, since the
  dispatchers pass it to a `joint_fn`.

* `method_spec("cube")` now needs `dispatcher = "balanced_wor"` or
  `"balanced_wr"`, as `"srs"` and `"systematic"` do.

* Seven built-in `variance_family` labels change. Both systematic designs
  become `"systematic"`, `chromy` and `systematic_mr` become `"pmr"`, the
  cube `"balanced"`, and `lpm2` and `scps` `"spatial"`.

* `balanced_wor()` checks that a fixed-size registered method given
  `strata` selects `round(sum(pik))` units in each stratum, not only the
  right total. Every invalid sample returned by a registered method
  signals `sondage_error_invalid_sample`.

* Registered methods: a sample containing a unit whose `pik` or `hits` is
  exactly 0 is refused. A WOR or balanced sample that leaves out a unit
  whose `pik` is exactly 1 is refused for a method declared
  `probabilities = "exact"`, and signals `sondage_warning_certainty_missed`
  for one declared `"approximate"`.

* `joint_inclusion_prob(sampled_only = TRUE)` gives the high-entropy
  marginal defect warning on the same designs as the full matrix. The row
  sums are computed in O(N log N) time without forming the N x N matrix.

* Designs without joint quantities (`balanced_wr()`, `lpm2`, `scps`, and
  registered methods without `joint_fn`) get `sondage_error_no_joint` on
  frames above 10,000 units too, not the dense-size error, which suggested
  a smaller query.

## Speed

* `balanced_wor(method = "scps")` finds its distance cutoff through a k-d
  tree. One draw on a 2-D continuous spread at `N = 50000` takes 0.12 s
  instead of 9.6 s. Samples drawn with `prn` are unchanged. Seeded draws
  without `prn` differ from earlier versions, from the same design.

# sondage 0.15.0

Changes since 0.9.1, the previous CRAN release.

## New features

* `unequal_prob_wr()` gains `method = "systematic_mr"`, systematic PPS with
  minimum replacement. A unit larger than the sampling interval is hit once
  per interval it spans, where `unequal_prob_wor(method = "systematic")`
  takes it once, with certainty. Each unit receives the whole part of its
  expected hits or one more, and when every expected hit is below 1 the two
  methods draw the same units from the same seed. `joint_expected_hits()` is
  exact for it.

* `balanced_wor()` gains `prn` for sample coordination with permanent
  random numbers, supported by `method = "scps"` (Grafström & Matei, 2018).
  Units are then visited in row order, so the sample depends only on `pik`,
  `spread`, `prn` and the row order. Drawing a second survey with `1 - prn`
  coordinates the two negatively.

* `register_method()` accepts `supports_prn = TRUE` for `type = "balanced"`.
  Such methods receive `prn` when the caller supplies it.

* `inclusion_prob()` accepts a fractional `n`, the expected size of a
  random-size design, from 0 up to the number of units with positive size.
  Fixed-size samplers still require probabilities that sum to a whole
  number. A value near a whole number is no longer rounded to it, so
  `inclusion_prob(x, 6.99995)` now sums to 6.99995, not 7.

## Bug fixes

* `joint_inclusion_prob()` and `sampling_cov()` return correct joint
  inclusion probabilities for `method = "sampford"`. With moderate
  populations and samples of about a third to a half of the eligible units,
  cancellation gave wrong values inside the valid bounds, without a warning.
  Queries in that range are also much faster, 1.5 s instead of 6 minutes for
  `N = 1000, n = 500`.

* `joint_inclusion_prob()` and `sampling_cov()` return exact joint inclusion
  probabilities for `method = "cps"` when inclusion probabilities are nearly
  equal. Aires' formula was applied to the target probabilities, which
  calibration meets only to 1e-9, and dividing that residue by the small gap
  between two units' odds gave errors up to 4e-5. Rows then missed the
  fixed-size identity and the covariance had a negative eigenvalue.
  Probabilities within about 2e-7 of each other also got the SRS matrix.
  Close pairs are now computed without subtraction, which also makes them
  fast: `N = 800` with nearly equal probabilities takes 0.06 s instead of
  12.5 s.

* `balanced_wor(method = "cube", condition_aux = TRUE)` keeps the balancing
  equations of `aux`. Conditioning centered the raw columns, which changed
  the constraints when `pik` varies: in a design that balances exactly, 18%
  of draws lost balance. It also dropped a constant column, which is a real
  constraint under unequal `pik`, and any column whose spread fell below
  `qr_tol`, so `1e-8 * aux` lost its constraint. Columns are now centered
  and scaled in the `aux / pik` space the cube balances, within each stratum
  when `strata` is given, and a column is dropped only when its spread is
  small relative to its own size. A column constant within strata, such as
  a region dummy, is now dropped as redundant instead of costing the exact
  balance of the other columns.

* `balanced_wor()` with `strata` treats a stratum sum a small distance from a
  whole number as random-size, with the documented warning. The check
  accepted any sum within 1e-4 of a whole number, so a stratum summing to
  5e-5 was taken as fixed-size and a batch of draws could fail. It now uses
  the floating-point tolerance of the `sum(pik)` check.

* A sample size above `.Machine$integer.max`, from `sum(hits)` or from `N` or
  `n` in the equal-probability functions, is refused with an error. It used
  to become `NA` with a coercion warning and reach the compiled code.

* `balanced_wor(method = "scps")` no longer fails with "SCPS maximal weights
  are numerically infeasible" when `sum(pik)` misses an integer by a residue
  the input check accepts. At 1e-11 every draw failed, and residues of a few
  ulps, as `inclusion_prob()` can return, made some draws fail. Draws that
  succeeded before are unchanged.

* `unequal_prob_wor(method = "cps")` now draws a single unit, or all but one
  unit, from the exact design. Calibration did not converge when two units
  had inclusion probabilities near 0.5, so it warned after 500 iterations and
  the realized probabilities missed their targets by up to 7e-3. One draw has
  a closed form, odds proportional to `pik`, which is now used. Samples of
  every other size are unchanged.

* `inclusion_prob()` returns the correct probabilities when the positive
  sizes span 1e200 or more. Once the large units were certain, the small
  ones could get `NaN`, all be made certain so that the probabilities summed
  to more than `n`, or be treated as zero-size: `c(1e-300, 1e-300, 1e10)`
  with `n = 2` gave `1 1 1` instead of `0.5 0.5 1`. Inputs with a smaller
  span give the same results as before, bit for bit.

* `joint_inclusion_prob()` with `method = "cps"` no longer reads uninitialized
  memory when every unit below certainty is so close to 1 that the
  probabilities still sum to their count within the input tolerance. Its
  pair values could exceed the marginal probabilities.

* The high-entropy and Hajek approximations, in `he_jip()`, `hajek_jip()` and
  `joint_inclusion_prob()`, give a pair of near-certainty units the smaller
  of their two probabilities. The value used to depend on the unit order and
  could exceed that bound.

* Arguments passed through `...` now reach a registered `sample_fn` or
  `joint_fn` unchanged. A name such as `q` or `m` could be read as one of
  the package's internal arguments, which gave `joint_fn` a wrong value
  without an error or stopped with a confusing message.

* A balanced method registered as fixed-size now receives a whole `n` when
  non-integer stratum sums make the draw random-size. A floating-point
  residue in `sum(pik)` could give `n = 2.9999999999999991`, which
  `seq_len(n)` truncates to 2.

* `unequal_prob_wor()`, `unequal_prob_wr()` and `balanced_wor()` now stop
  with an error when called with an argument named `n`. These functions take
  the sample size from `sum(pik)` or `sum(hits)`, and R partially matched
  `n = 2` to `nrep`, so the call silently returned two replicates of the
  full sample size.

## Other changes

* `unequal_prob_wr()` requires `sum(hits)` to be a whole number of at least
  1 to floating-point accuracy, as `unequal_prob_wor()` already does for
  `sum(pik)`. It used to accept sums up to 1e-4 away from a whole number
  and round them, so `c(1e-6, 1e-6)` gave an empty sample with `n = 0`.
  Methods registered with `type = "wr"` get the same check.

* `he_jip()` and `hajek_jip()` name the rows and columns of their result
  after `names(pik)`, and label a submatrix of unnamed `pik` with the
  indices in `sample_idx`, as `joint_inclusion_prob()` does. They now
  refuse a result above 10,000 rows, the limit of `joint_inclusion_prob()`,
  and point to `sample_idx`. An argument named `sampled_only`, which they
  used to ignore, is now an error.

* `unequal_prob_wor()` returns `$sample` in ascending unit order for
  `method = "brewer"`, and for `method = "cps"` when some `pik` equal 1, as
  the other built-in without-replacement methods already did. The selected
  units and the random number stream are unchanged.

## Speed

* CPS calibration is about 2.5 times faster and needs O(n) workspace
  instead of O(Nn). Sampford draws that use the non-rejective fallback get
  the same speed-up. This change leaves samples and CPS joint inclusion
  probabilities unchanged, bit for bit.

* `balanced_wor(method = "lpm2")` finds nearest neighbors with a k-d tree
  when `spread` has at most eight columns. A draw from 100,000 units with
  two spreading variables takes 0.06 s instead of 4 s, and one from 50,000
  units with six takes 0.3 s instead of 6.5 s. Samples are unchanged
  unless `spread` has tied distances, as with grid coordinates, duplicated
  points or a 0/1 variable. A seed can then give a different sample of the
  same design.

* `balanced_wor(method = "cube")` computes the direction of each step by
  Gaussian elimination and back substitution instead of a full Gauss-Jordan
  reduction. Draws are about 1.15 times faster with 15 to 30 balancing
  variables and 1.4 times faster with 100. The direction is computed with
  different rounding, so a seed can in rare cases give a different sample.
  None of 600 seeded test draws changed.

* `balanced_wor(method = "scps")` is faster when many units are equally
  distant from the unit being decided, as with a 0/1 burden indicator in
  `spread`. A draw from 17,000 units takes about a tenth of the time. The
  weights those units receive are unchanged, but a seed can give a different
  sample of the same design when many units are tied, because the order in
  which decided units leave the pool changes.

# sondage 0.9.1

* Allocated the `long double` scratch buffers used by the exact Sampford
  joint inclusion probabilities with `R_allocLD()` instead of `R_alloc()`.
  `R_alloc()` guarantees only the alignment required by `double`, so on
  platforms where `long double` needs 16-byte alignment the accesses were
  undefined behavior, as reported by CRAN's gcc-UBSan check. Computed
  values are unchanged.

# sondage 0.9.0

Initial CRAN release.

## Sampling

Five dispatchers, 16 built-in methods:

* `equal_prob_wor(N, n, method=)`:  `"srs"`, `"systematic"`, `"bernoulli"`.
* `equal_prob_wr(N, n, method=)`:  `"srs"`.
* `unequal_prob_wor(pik, method=)`:  `"cps"` (conditional Poisson /
  maximum entropy), `"sampford"` (exact fixed-size PPS with exact joint
  inclusion probabilities), `"brewer"`, `"systematic"`, `"poisson"`, `"sps"`
  (sequential Poisson), `"pareto"`.
* `unequal_prob_wr(hits, method=)`:  `"chromy"` (minimum replacement),
  `"multinomial"`.
* `balanced_wor(pik, aux, strata, spread, bounds, method=)`: `"cube"`
  with optional stratification, and optional linear inequality
  constraints on the realized sample (`bounds = list(B, lower, upper)`,
  Tripet & Tillé 2026). Inequality bounds enable controlled selection in
  the sense of Goodman & Kish: category counts, possibly overlapping (e.g. the
  margins of a two-way control table), are kept within the integers
  adjacent to their expectations while `E(s) = pik` holds exactly.
  They also support controlled matrix rounding and minimum group sizes.
  `"lpm2"` (local pivotal method 2 of Grafström, Lundström & Schelin,
  2012) draws spatially balanced, well-spread samples on the
  coordinates in `spread`. `"scps"` implements Grafström's (2012)
  maximal-weight spatially correlated Poisson sampling. Its C core
  uses weighted quickselect rather than sorting all remaining units at
  every step, for expected O(N^2 d) time and O(N) workspace.

All sampling functions return S3 design objects with class
`c(prob_class, {wor|wr}, "sondage_sample")` (balanced designs
additionally carry `"balanced"`).

## Design queries

* `inclusion_prob()`: first-order inclusion probabilities (from size
  measures, or extracted from a WOR design).
* `expected_hits()`: expected number of selections (WR analogue).
* `joint_inclusion_prob()`:  exact for `cps`, `sampford`, `systematic`, `poisson`,
  `srs`, `bernoulli`; high-entropy approximation for `brewer`, `sps`,
  `pareto`, `cube`. Not available for `lpm2` or `scps`: well-spread designs are
  deliberately low-entropy, so no tractable approximation applies.
  Their `method_spec()` metadata reports `variance_family = "unsupported"`
  rather than suggesting a high-entropy PPS variance treatment.
* `joint_expected_hits()`: exact analytic for `multinomial` / `srs`,
  simulation-based for `chromy`.
* `sampling_cov()`: sampling covariance. `weighted = TRUE` returns
  Sen-Yates-Grundy check quantities.

## Extensibility

* `register_method()` / `unregister_method()` / `registered_methods()` /
  `is_registered_method()` / `method_spec()` register custom
  unequal-probability and balanced methods that flow through the
  existing dispatchers and generics. Balanced methods (`type =
  "balanced"`) dispatch through `balanced_wor()` and opt into
  stratification with `supports_strata = TRUE` or spatial spreading
  with `supports_spread = TRUE` (well-spread designs such as the
  local pivotal method, SCPS, or the local cube receive the
  coordinate matrix passed to `balanced_wor(spread = )`), the same
  way WOR/WR methods opt into permanent random numbers with
  `supports_prn`. Spread-only methods can declare
  `supports_aux = FALSE` so that passing `aux` errors instead of
  being silently ignored.
* `register_method()` now rejects an already registered custom name instead
  of silently replacing its implementation. Deliberate replacements require
  an explicit call to `unregister_method()` first.
* Registered methods can declare a `variance_family` (`"srs"`,
  `"pps_brewer"`, `"poisson"`, `"wr"`, `"unsupported"`) describing
  the design-based variance treatment downstream packages should
  apply, and `method_spec()` reports it for built-in and registered
  methods.
* Registered methods declare where they sit in the first-order
  probability taxonomy with `probabilities`: `"exact"` (realized
  inclusion probabilities, or expected hits for `"wr"`, equal the
  `pik` or `hits` handed to the method), `"approximate"` (honored to a
  documented approximation, as Pareto and sequential Poisson order
  sampling do), or `"unknown"` (the default: `pik` is a selection
  weight only, so design weights `1/pik` would be biased). The
  default is deliberately strict. Downstream packages may refuse to
  draw with an `"unknown"` method, while sampling through sondage
  itself is never affected. `method_spec()` reports the tier for
  every method: built-ins are `"exact"` except `"sps"` and
  `"pareto"`, which report `"approximate"`.
* Custom WR callback contracts are documented with `hits`, consistently
  with the values actually passed to `sample_fn` and `joint_fn`. Validation
  errors now distinguish joint expected hits from joint inclusion
  probabilities.
* Capability arguments in `register_method()` now default to `NULL`, meaning
  unspecified. Explicit capabilities are type-specific: WOR/WR methods may
  declare `supports_prn`, while balanced methods may declare `supports_aux`,
  `supports_strata`, and `supports_spread`. Supplying an irrelevant capability
  now errors instead of being silently normalized.
* `method_spec()` also returns `sample_fn` and `joint_fn`, the
  implementation functions of a registered method (`NULL` for
  built-ins). Downstream packages use them to fingerprint the
  implementation a saved design was executed with.
* `method_spec()` now identifies the public `dispatcher` for every method.
  Shared built-in names such as `"srs"` and `"systematic"` require an explicit
  dispatcher instead of silently selecting one variant.
* `he_jip()` (Brewer & Donadio 2003 high-entropy approximation) and
  `hajek_jip()` (Hajek 1964) are exported and can be passed directly
  as `joint_fn` to `register_method()`.

## Other features

* Batch sampling via `nrep` for Monte Carlo simulations. Fixed-size
  designs return a matrix, and random-size designs return a list.
* Permanent random numbers (`prn`) for sample coordination (Bernoulli,
  Poisson, SPS, Pareto).
* C implementations for all built-in sampling algorithms.
* Vignette "Extending sondage with Custom Methods".
