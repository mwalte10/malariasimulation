test_that('set_hrp2_parameters overrides only the supplied values', {
  parameters <- get_parameters()
  updated <- set_hrp2_parameters(parameters, hrp2_scale = 40)
  expect_equal(updated$hrp2_scale, 40)

  unchanged <- set_hrp2_parameters(parameters)
  expect_equal(unchanged$hrp2_scale, parameters$hrp2_scale)
})

# There is no longer an hrp2_asymptomatic_prob parameter, and no test for its
# absence: HRP2 is assumed to be present whenever parasite density is above
# the limit of LM detection, and to start declining once the asymptomatic
# infection is no longer LM detectable, so there is nothing left for a
# separate asymptomatic probability to scale.

test_that('update_hrp2 marks new infections hrp2 positive', {
  timestep <- 10
  population <- 6
  parameters <- set_hrp2_parameters(get_parameters(list(human_population = population)))

  variables <- list(
    birth = individual::IntegerVariable$new(rep(0, population)),
    id = individual::DoubleVariable$new(rep(1, population)),
    hrp2 = mock_integer(rep(0, population)),
    hrp2_origin = mock_integer(rep(0, population)),
    detect_u = mock_double(rep(1, population))
  )
  renderer <- mock_render(timestep)

  to_D <- individual::Bitset$new(population)$insert(c(1, 2))
  treated <- individual::Bitset$new(population)$insert(c(3))
  to_A <- individual::Bitset$new(population)$insert(c(4))

  mockery::stub(update_hrp2, 'stats::runif', mockery::mock(0))

  update_hrp2(variables, parameters, to_D, treated, to_A)

  # the detection draw is stored for the asymptomatic infection
  expect_bitset_update(variables$detect_u$queue_update_mock(), 0, c(4))

  # asymptomatic (to_A) are marked hrp2 positive with origin 2, then
  # untreated (to_D) and treated (Tr) with origin 1
  expect_bitset_update(variables$hrp2$queue_update_mock(), 1, c(4), call = 1)
  expect_bitset_update(variables$hrp2$queue_update_mock(), 1, c(1, 2, 3), call = 2)
  expect_bitset_update(variables$hrp2_origin$queue_update_mock(), 2, c(4), call = 1)
  expect_bitset_update(variables$hrp2_origin$queue_update_mock(), 1, c(1, 2, 3), call = 2)
})

test_that('render_new_clinical_infections counts treated and untreated clinical infections', {
  timestep <- 10
  population <- 6
  parameters <- get_parameters(list(human_population = population))
  variables <- list(birth = individual::IntegerVariable$new(rep(0, population)))
  renderer <- mock_render(timestep)

  # asymptomatic infections never reach this renderer, so they cannot be
  # counted towards the treated/untreated totals
  render_new_clinical_infections(
    variables,
    renderer,
    parameters,
    timestep,
    to_D = individual::Bitset$new(population)$insert(c(1, 2)),
    treated = individual::Bitset$new(population)$insert(c(3))
  )

  mockery::expect_args(renderer$render_mock(), 1, 'n_untreated_infections', 2, timestep)
  mockery::expect_args(renderer$render_mock(), 2, 'n_treated_infections', 1, timestep)
})

test_that('update_hrp2 does not update hrp2 status when no clinical infections occurred', {
  timestep <- 10
  population <- 6
  parameters <- set_hrp2_parameters(get_parameters(list(human_population = population)))

  variables <- list(
    birth = individual::IntegerVariable$new(rep(0, population)),
    hrp2 = mock_integer(rep(0, population))
  )
  renderer <- mock_render(timestep)

  to_D <- individual::Bitset$new(population)
  treated <- individual::Bitset$new(population)
  to_A <- individual::Bitset$new(population)

  update_hrp2(variables, parameters, to_D, treated, to_A)

  mockery::expect_called(variables$hrp2$queue_update_mock(), 0)
})

test_that('update_hrp2 marks new asymptomatic infections hrp2 positive without counting them as treated/untreated', {
  timestep <- 10
  population <- 4
  parameters <- set_hrp2_parameters(get_parameters(list(human_population = population)))

  variables <- list(
    birth = individual::IntegerVariable$new(rep(0, population)),
    id = individual::DoubleVariable$new(rep(1, population)),
    hrp2 = mock_integer(rep(0, population)),
    hrp2_origin = mock_integer(rep(0, population)),
    detect_u = mock_double(rep(1, population))
  )
  renderer <- mock_render(timestep)

  to_D <- individual::Bitset$new(population)
  treated <- individual::Bitset$new(population)
  to_A <- individual::Bitset$new(population)$insert(c(2, 4))

  mockery::stub(update_hrp2, 'stats::runif', mockery::mock(c(0, 0)))

  update_hrp2(variables, parameters, to_D, treated, to_A)

  expect_bitset_update(variables$hrp2$queue_update_mock(), 1, c(2, 4))
  expect_bitset_update(variables$hrp2_origin$queue_update_mock(), 2, c(2, 4))
  mockery::expect_called(variables$hrp2$queue_update_mock(), 1)
})

test_that('lm_detection_probability is probability_of_detection for falciparum', {
  parameters <- get_parameters()
  detection_mock <- mockery::mock(c(.8, .6, .4))
  mockery::stub(lm_detection_probability, 'probability_of_detection', detection_mock)

  result <- lm_detection_probability(c(100, 200, 300), c(1, 2, 3), parameters)

  mockery::expect_args(detection_mock, 1, c(100, 200, 300), c(1, 2, 3), parameters)
  expect_equal(result, c(.8, .6, .4))
})

test_that('lm_detection_probability matches probability_of_detection exactly (falciparum, unmocked)', {
  parameters <- get_parameters()
  expect_equal(lm_detection_probability(c(100, 2000), c(0, 5), parameters),
               probability_of_detection(c(100, 2000), c(0, 5), parameters))
})

test_that('hrp2 is falciparum only: set_hrp2_parameters rejects a vivax parameter set', {
  expect_error(
    set_hrp2_parameters(get_parameters(parasite = "vivax"), hrp2_scale = 40),
    "falciparum"
  )
  expect_silent(set_hrp2_parameters(get_parameters(), hrp2_scale = 40))
})

test_that('hrp2 is falciparum only: no hrp2 processes or outputs for a vivax parameter set', {
  pf <- set_hrp2_parameters(get_parameters(list(human_population = 20)))
  pf <- set_equilibrium(pf, init_EIR = 5)
  pv <- get_parameters(parasite = "vivax", overrides = list(human_population = 20))
  pv <- set_equilibrium(pv, init_EIR = 5)

  expect_true('n_hrp2_positive' %in% names(run_simulation(5, pf)))
  expect_false('n_hrp2_positive' %in% names(run_simulation(5, pv)))
})

test_that('render_new_clinical_infections renders counts for a vivax parameter set, with no hrp2 state', {
  population <- 3
  parameters <- get_parameters(parasite = "vivax", overrides = list(human_population = population))
  renderer <- individual::Render$new(timesteps = 5)
  variables <- list(
    birth = individual::IntegerVariable$new(rep(-20 * 365, population)),
    hrp2 = mock_integer(rep(0, population)),
    hrp2_origin = mock_integer(rep(0, population)),
    detect_u = mock_double(rep(0.5, population))
  )

  render_new_clinical_infections(
    variables, renderer, parameters, timestep = 1,
    to_D = individual::Bitset$new(population)$insert(1),
    treated = individual::Bitset$new(population)$insert(2)
  )

  # the new-infection counts are not hrp2 specific, so they are still rendered
  expect_equal(renderer$to_dataframe()$n_untreated_infections[[1]], 1)
  expect_equal(renderer$to_dataframe()$n_treated_infections[[1]], 1)
  mockery::expect_called(variables$hrp2$queue_update_mock(), 0)
  mockery::expect_called(variables$hrp2_origin$queue_update_mock(), 0)
  mockery::expect_called(variables$detect_u$queue_update_mock(), 0)
})

test_that('update_hrp2 marks every new asymptomatic infection hrp2 positive, LM-detectable or not', {
  timestep <- 10
  population <- 3
  parameters <- set_hrp2_parameters(get_parameters(list(human_population = population)))

  variables <- list(
    birth = individual::IntegerVariable$new(rep(-20 * 365, population)),
    id = individual::DoubleVariable$new(c(1, 50, 100)),
    hrp2 = mock_integer(rep(0, population)),
    hrp2_origin = mock_integer(rep(0, population)),
    detect_u = mock_double(rep(1, population))
  )
  renderer <- mock_render(timestep)

  to_D <- individual::Bitset$new(population)
  treated <- individual::Bitset$new(population)
  to_A <- individual::Bitset$new(population)$insert(c(1, 2, 3))

  # draws at or above any LM detection probability for individuals 2 and 3
  mockery::stub(update_hrp2, 'stats::runif', mockery::mock(c(0, .999, 1)))

  update_hrp2(variables, parameters, to_D, treated, to_A)

  expect_bitset_update(variables$detect_u$queue_update_mock(), c(0, .999, 1), c(1, 2, 3))
  expect_bitset_update(variables$hrp2$queue_update_mock(), 1, c(1, 2, 3))
  expect_bitset_update(variables$hrp2_origin$queue_update_mock(), 2, c(1, 2, 3))
})

test_that('render_new_clinical_infections renders age-stratified counts when configured', {
  timestep <- 10
  population <- 4
  parameters <- get_parameters(list(human_population = population))
  # age bands for these counts are their own parameter, independent of hrp2
  parameters <- set_epi_outputs(parameters, new_clinical_infections = c(0, 1825, 100 * 365))

  variables <- list(birth = individual::IntegerVariable$new(-c(1, 20, 40, 60) * 365))
  renderer <- mock_render(timestep)

  render_new_clinical_infections(
    variables,
    renderer,
    parameters,
    timestep,
    to_D = individual::Bitset$new(population)$insert(1),
    treated = individual::Bitset$new(population)$insert(3)
  )

  render_names <- vapply(
    mockery::mock_args(renderer$render_mock()),
    function(args) args[[1]],
    character(1)
  )
  expect_in(
    c(
      'n_untreated_infections_0_1824',
      'n_treated_infections_0_1824',
      'n_untreated_infections_1825_36499',
      'n_treated_infections_1825_36499'
    ),
    render_names
  )
})

test_that('hrp2 age bands no longer drive the clinical infection counts', {
  parameters <- set_hrp2_parameters(get_parameters(list(human_population = 20)))
  parameters <- set_epi_outputs(parameters, hrp2 = c(0, 1825))
  parameters <- set_equilibrium(parameters, init_EIR = 5)
  output <- run_simulation(5, parameters)

  expect_true('n_hrp2_positive_0_1824' %in% names(output))
  expect_false('n_untreated_infections_0_1824' %in% names(output))
})

test_that('create_hrp2_clearance_process clears hrp2-positive individuals in S or U only', {
  timestep <- 30
  population <- 5
  parameters <- set_hrp2_parameters(get_parameters(list(human_population = population)))
  parameters <- set_hrp2_parameters(parameters, hrp2_scale = 20)

  # individual 1: hrp2 negative, S (ignored)
  # individual 2: hrp2 positive, S (eligible)
  # individual 3: hrp2 positive, U (eligible: U is always LM negative)
  # individual 4: hrp2 positive, D (clinical - stays positive)
  # individual 5: hrp2 positive, Tr (clinical - stays positive)
  variables <- list(
    hrp2 = mock_integer(c(0, 1, 1, 1, 1)),
    hrp2_origin = mock_integer(c(0, 1, 2, 1, 1)),
    state = individual::CategoricalVariable$new(
      c('S', 'A', 'D', 'U', 'Tr'),
      c('S', 'S', 'U', 'D', 'Tr')
    )
  )

  process <- create_hrp2_clearance_process(variables, parameters)

  cleared_mock <- mockery::mock(c(2))
  testthat::local_mocked_bindings(bernoulli_multi_p = cleared_mock, .package = "malariasimulation")

  process(timestep)

  expected_p <- rate_to_prob(1 / 20)
  mockery::expect_args(cleared_mock, 1, rep(expected_p, 2))

  # stubbed to return local position 2 of (2, 3) -> individual 3
  expect_bitset_update(variables$hrp2$queue_update_mock(), 0, c(3))
  mockery::expect_called(variables$hrp2_origin$queue_update_mock(), 0)
})

test_that('create_hrp2_clearance_process holds hrp2 in A when LM detectable and clears it otherwise', {
  timestep <- 30
  population <- 5
  parameters <- set_hrp2_parameters(get_parameters(list(human_population = population)))
  parameters <- set_hrp2_parameters(parameters, hrp2_scale = 20)

  # individuals 1-3 and 5 in A; 4 in D (untouched)
  # 1: detect_u 0.1 < 0.5 -> hrp2 on, origin asymptomatic (2)
  # 2: detect_u 0.9 > 0.5, currently hrp2 positive -> LM negative, starts to decay
  # 3: detect_u 0.3 < 0.5, currently hrp2 positive from a clinical infection -> stays on, origin 2
  # 5: detect_u 0.8 > 0.5, hrp2 already cleared -> stays negative (no top-up while LM negative)
  variables <- list(
    hrp2 = mock_integer(c(0, 1, 1, 1, 0)),
    hrp2_origin = mock_integer(c(0, 2, 1, 1, 0)),
    detect_u = individual::DoubleVariable$new(c(0.1, 0.9, 0.3, 0.05, 0.8)),
    birth = individual::IntegerVariable$new(rep(-365, population)),
    id = individual::DoubleVariable$new(rep(0, population)),
    state = individual::CategoricalVariable$new(
      c('S', 'A', 'D', 'U', 'Tr'),
      c('A', 'A', 'A', 'D', 'A')
    )
  )

  prob_mock <- mockery::mock(rep(0.5, 4))
  testthat::local_mocked_bindings(lm_detection_probability = prob_mock, .package = "malariasimulation")
  cleared_mock <- mockery::mock(c(1))
  testthat::local_mocked_bindings(bernoulli_multi_p = cleared_mock, .package = "malariasimulation")

  process <- create_hrp2_clearance_process(variables, parameters)
  process(timestep)

  mockery::expect_called(prob_mock, 1)
  expect_bitset_update(variables$hrp2$queue_update_mock(), 1, c(1, 3), call = 1)
  expect_bitset_update(variables$hrp2_origin$queue_update_mock(), 2, c(1, 3))
  # only individual 2 (hrp2 positive, LM negative in A) is at risk of clearance
  mockery::expect_args(cleared_mock, 1, rate_to_prob(1 / 20))
  expect_bitset_update(variables$hrp2$queue_update_mock(), 0, c(2), call = 2)
  mockery::expect_called(variables$hrp2$queue_update_mock(), 2)
})

test_that('create_hrp2_clearance_process does nothing when no one is hrp2 positive or in A', {
  timestep <- 30
  population <- 3
  parameters <- set_hrp2_parameters(get_parameters(list(human_population = population)))

  variables <- list(
    hrp2 = mock_integer(rep(0, population)),
    state = individual::CategoricalVariable$new(
      c('S', 'A', 'D', 'U', 'Tr'),
      c('S', 'U', 'S')
    )
  )
  process <- create_hrp2_clearance_process(variables, parameters)
  process(timestep)

  mockery::expect_called(variables$hrp2$queue_update_mock(), 0)
})

test_that('create_hrp2_clearance_process does nothing when hrp2-positive individuals are all clinical', {
  timestep <- 30
  population <- 2
  parameters <- set_hrp2_parameters(get_parameters(list(human_population = population)))

  variables <- list(
    hrp2 = mock_integer(c(1, 1)),
    state = individual::CategoricalVariable$new(
      c('S', 'A', 'D', 'U', 'Tr'),
      c('D', 'Tr')
    )
  )
  process <- create_hrp2_clearance_process(variables, parameters)
  process(timestep)

  mockery::expect_called(variables$hrp2$queue_update_mock(), 0)
})

# Multi-timestep checks on real variables: everyone in A, no transmission and
# no state changes, so nothing redraws detect_u and each individual keeps the
# value given here for the whole run. LM detectability is checked every
# timestep against that fixed draw, so detect_u = 1 means the individual is
# never LM detectable on any timestep of the run (detect_u < p_detect fails
# for any p_detect <= 1) and detect_u = 0 means always LM detectable on every
# timestep (p_detect > 0). Neither refers to a single timestep: in a full
# simulation a new infection redraws detect_u, and p_detect itself changes
# with age and detection immunity.
hrp2_test_population <- function(n, hrp2, detect_u, state = 'A') {
  list(
    hrp2 = individual::IntegerVariable$new(rep_len(hrp2, n)),
    hrp2_origin = individual::IntegerVariable$new(rep(2, n)),
    detect_u = individual::DoubleVariable$new(rep_len(detect_u, n)),
    birth = individual::IntegerVariable$new(rep(-3 * 365, n)),
    id = individual::DoubleVariable$new(rep(0, n)),
    state = individual::CategoricalVariable$new(c('S', 'A', 'D', 'U', 'Tr'), rep_len(state, n))
  )
}
run_hrp2_steps <- function(variables, parameters, steps) {
  process <- create_hrp2_clearance_process(variables, parameters)
  for (t in seq_len(steps)) {
    process(t)
    for (v in variables) v$.update()
  }
  variables
}

test_that('hrp2 is never reset to 0 in A: LM-negative people in A only lose it by clearance', {
  n <- 50
  parameters <- set_hrp2_parameters(get_parameters(list(human_population = n)))

  slow <- run_hrp2_steps(hrp2_test_population(n, 1, 1), set_hrp2_parameters(parameters, hrp2_scale = 1e9), 30)
  expect_equal(slow$hrp2$get_index_of(1)$size(), n)

  fast <- run_hrp2_steps(hrp2_test_population(n, 1, 1), set_hrp2_parameters(parameters, hrp2_scale = 1e-6), 1)
  expect_equal(fast$hrp2$get_index_of(1)$size(), 0)
})

test_that('hrp2 clears in LM-negative A at rate 1/hrp2_scale', {
  set.seed(42)
  n <- 20000
  scale <- 10
  parameters <- set_hrp2_parameters(get_parameters(list(human_population = n)), hrp2_scale = scale)
  variables <- hrp2_test_population(n, 1, 1)
  process <- create_hrp2_clearance_process(variables, parameters)
  share <- numeric(30)
  for (t in 1:30) {
    process(t)
    for (v in variables) v$.update()
    share[t] <- variables$hrp2$get_index_of(1)$size() / n
  }
  expected <- exp(-(1:30) / scale)
  expect_lt(max(abs(share - expected)), 0.02)
  ci <- stats::qbinom(c(0.005, 0.995), n, expected[10]) / n
  expect_gte(share[10], ci[1])
  expect_lte(share[10], ci[2])
})

test_that('hrp2 is set in A on LM-detectable days, even after clearing', {
  n <- 10
  parameters <- set_hrp2_parameters(get_parameters(list(human_population = n)), hrp2_scale = 1e-6)
  variables <- run_hrp2_steps(hrp2_test_population(n, 0, 0), parameters, 1)
  expect_equal(variables$hrp2$get_index_of(1)$size(), n)
  expect_equal(variables$hrp2_origin$get_index_of(2)$size(), n)
})

test_that('leftover hrp2 is kept when someone in S is reinfected into A, whatever their LM status', {
  population <- 2
  parameters <- set_hrp2_parameters(get_parameters(list(human_population = population)))
  # the clearance process runs first and may queue hrp2 = 0 for people still in S
  variables <- hrp2_test_population(population, 1, c(0, 1), state = 'S')
  process <- create_hrp2_clearance_process(
    variables, set_hrp2_parameters(parameters, hrp2_scale = 1e-6))
  process(1)
  # then both are reinfected into A (asymptomatic) on the same timestep
  to_A <- individual::Bitset$new(population)$insert(c(1, 2))
  update_hrp2(
    variables, parameters,
    individual::Bitset$new(population), individual::Bitset$new(population), to_A)
  for (v in variables) v$.update()
  expect_equal(variables$hrp2$get_values(), c(1, 1))
  expect_equal(variables$hrp2_origin$get_values(), c(2, 2))
})

test_that('create_hrp2_renderer_process renders the total hrp2 positive count', {
  timestep <- 5
  variables <- list(
    hrp2 = individual::IntegerVariable$new(c(0, 1, 1, 0))
  )
  renderer <- mock_render(timestep)
  process <- create_hrp2_renderer_process(renderer, variables)
  process(timestep)

  mockery::expect_args(
    renderer$render_mock(),
    1,
    'n_hrp2_positive',
    2,
    timestep
  )
})

test_that('create_hrp2_age_renderer_process renders age-stratified hrp2 positive counts', {
  timestep <- 5
  parameters <- get_parameters(list(human_population = 4))
  parameters <- set_epi_outputs(parameters, hrp2 = c(0, 1825, 100 * 365))

  variables <- list(
    birth = individual::IntegerVariable$new(-c(1, 20, 40, 60) * 365),
    hrp2 = individual::IntegerVariable$new(c(1, 0, 1, 1))
  )
  renderer <- mock_render(timestep)
  process <- create_hrp2_age_renderer_process(variables, parameters, renderer)
  process(timestep)

  mockery::expect_args(
    renderer$render_mock(),
    1,
    'n_hrp2_positive_0_1824',
    1,
    timestep
  )
  mockery::expect_args(
    renderer$render_mock(),
    2,
    'n_hrp2_positive_1825_36499',
    2,
    timestep
  )
})
