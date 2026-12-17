test_that('set_hrp2_parameters overrides only the supplied values', {
  parameters <- get_parameters()
  updated <- set_hrp2_parameters(
    parameters,
    hrp2_scale = 40,
    hrp2_asymptomatic_prob = 0.6
  )
  expect_equal(updated$hrp2_scale, 40)
  expect_equal(updated$hrp2_asymptomatic_prob, 0.6)

  unchanged <- set_hrp2_parameters(parameters)
  expect_equal(unchanged$hrp2_scale, parameters$hrp2_scale)
  expect_equal(unchanged$hrp2_asymptomatic_prob, parameters$hrp2_asymptomatic_prob)
})

test_that('update_hrp2_and_render_infections renders counts and marks new infections hrp2 positive', {
  timestep <- 10
  population <- 6
  parameters <- get_parameters(list(human_population = population))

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

  # force the asymptomatic infection to be lm-detectable, hence hrp2 positive
  mockery::stub(update_hrp2_and_render_infections, 'stats::runif', mockery::mock(0))

  update_hrp2_and_render_infections(
    variables,
    renderer,
    parameters,
    timestep,
    to_D,
    treated,
    to_A
  )

  # asymptomatic infections are marked hrp2 positive but are not counted
  # towards the treated/untreated infection totals
  mockery::expect_args(
    renderer$render_mock(),
    1,
    'n_untreated_infections',
    2,
    timestep
  )
  mockery::expect_args(
    renderer$render_mock(),
    2,
    'n_treated_infections',
    1,
    timestep
  )

  # the detection draw is stored for the asymptomatic infection
  expect_bitset_update(variables$detect_u$queue_update_mock(), 0, c(4))

  # asymptomatic (to_A) are marked hrp2 positive with origin 2, then
  # untreated (to_D) and treated (Tr) with origin 1
  expect_bitset_update(variables$hrp2$queue_update_mock(), 1, c(4), call = 1)
  expect_bitset_update(variables$hrp2$queue_update_mock(), 1, c(1, 2, 3), call = 2)
  expect_bitset_update(variables$hrp2_origin$queue_update_mock(), 2, c(4), call = 1)
  expect_bitset_update(variables$hrp2_origin$queue_update_mock(), 1, c(1, 2, 3), call = 2)
})

test_that('update_hrp2_and_render_infections does not update hrp2 status when no clinical infections occurred', {
  timestep <- 10
  population <- 6
  parameters <- get_parameters(list(human_population = population))

  variables <- list(
    birth = individual::IntegerVariable$new(rep(0, population)),
    hrp2 = mock_integer(rep(0, population))
  )
  renderer <- mock_render(timestep)

  to_D <- individual::Bitset$new(population)
  treated <- individual::Bitset$new(population)
  to_A <- individual::Bitset$new(population)

  update_hrp2_and_render_infections(
    variables,
    renderer,
    parameters,
    timestep,
    to_D,
    treated,
    to_A
  )

  mockery::expect_called(variables$hrp2$queue_update_mock(), 0)
})

test_that('update_hrp2_and_render_infections marks new asymptomatic infections hrp2 positive without counting them as treated/untreated', {
  timestep <- 10
  population <- 4
  parameters <- get_parameters(list(human_population = population))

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

  # force both asymptomatic infections to be lm-detectable, hence hrp2 positive
  mockery::stub(update_hrp2_and_render_infections, 'stats::runif', mockery::mock(c(0, 0)))

  update_hrp2_and_render_infections(
    variables,
    renderer,
    parameters,
    timestep,
    to_D,
    treated,
    to_A
  )

  mockery::expect_args(renderer$render_mock(), 1, 'n_untreated_infections', 0, timestep)
  mockery::expect_args(renderer$render_mock(), 2, 'n_treated_infections', 0, timestep)

  expect_bitset_update(variables$hrp2$queue_update_mock(), 1, c(2, 4))
  expect_bitset_update(variables$hrp2_origin$queue_update_mock(), 2, c(2, 4))
  mockery::expect_called(variables$hrp2$queue_update_mock(), 1)
})

test_that('hrp2_asymptomatic_probability scales lm detection probability by hrp2_asymptomatic_prob (falciparum)', {
  parameters <- get_parameters()
  parameters <- set_hrp2_parameters(parameters, hrp2_asymptomatic_prob = 0.5)

  detection_mock <- mockery::mock(c(.8, .6, .4))
  mockery::stub(hrp2_asymptomatic_probability, 'probability_of_detection', detection_mock)

  result <- hrp2_asymptomatic_probability(c(100, 200, 300), c(1, 2, 3), parameters)

  mockery::expect_args(detection_mock, 1, c(100, 200, 300), c(1, 2, 3), parameters)
  expect_equal(result, c(.8, .6, .4) * 0.5)
})

test_that('hrp2_asymptomatic_probability assumes vivax asymptomatic infections are always lm-detectable', {
  parameters <- get_parameters(parasite = "vivax")
  parameters <- set_hrp2_parameters(parameters, hrp2_asymptomatic_prob = 0.5)

  result <- hrp2_asymptomatic_probability(c(100, 200), NULL, parameters)

  expect_equal(result, c(0.5, 0.5))
})

test_that('update_hrp2_and_render_infections scales the asymptomatic hrp2 probability by lm detectability (falciparum)', {
  timestep <- 10
  population <- 3
  parameters <- get_parameters(list(human_population = population))
  parameters <- set_hrp2_parameters(parameters, hrp2_asymptomatic_prob = 0.5)

  variables <- list(
    birth = individual::IntegerVariable$new(rep(0, population)),
    id = individual::DoubleVariable$new(c(1, 2, 3)),
    hrp2 = mock_integer(rep(0, population)),
    hrp2_origin = mock_integer(rep(0, population)),
    detect_u = mock_double(rep(1, population))
  )
  renderer <- mock_render(timestep)

  to_D <- individual::Bitset$new(population)
  treated <- individual::Bitset$new(population)
  to_A <- individual::Bitset$new(population)$insert(c(1, 2, 3))

  probability_mock <- mockery::mock(c(.4, .3, .2))
  mockery::stub(update_hrp2_and_render_infections, 'hrp2_asymptomatic_probability', probability_mock)
  # draws below the probability for individuals 1 and 3 only
  mockery::stub(update_hrp2_and_render_infections, 'stats::runif', mockery::mock(c(.1, .5, .1)))

  update_hrp2_and_render_infections(
    variables,
    renderer,
    parameters,
    timestep,
    to_D,
    treated,
    to_A
  )

  mockery::expect_args(
    probability_mock,
    1,
    get_age(variables$birth$get_values(to_A), timestep),
    variables$id$get_values(to_A),
    parameters
  )
  expect_bitset_update(variables$detect_u$queue_update_mock(), c(.1, .5, .1), c(1, 2, 3))
  expect_bitset_update(variables$hrp2$queue_update_mock(), 1, c(1, 3))
})

test_that('update_hrp2_and_render_infections assumes vivax asymptomatic infections are always lm-detectable', {
  timestep <- 10
  population <- 2
  parameters <- get_parameters(parasite = "vivax", overrides = list(human_population = population))
  parameters <- set_hrp2_parameters(parameters, hrp2_asymptomatic_prob = 0.5)

  variables <- list(
    birth = individual::IntegerVariable$new(rep(0, population)),
    hrp2 = mock_integer(rep(0, population)),
    hrp2_origin = mock_integer(rep(0, population)),
    detect_u = mock_double(rep(1, population))
  )
  renderer <- mock_render(timestep)

  to_D <- individual::Bitset$new(population)
  treated <- individual::Bitset$new(population)
  to_A <- individual::Bitset$new(population)$insert(c(1, 2))

  # probability is 0.5 for both (lm detection = 1 for vivax), so only the
  # first draw selects
  mockery::stub(update_hrp2_and_render_infections, 'stats::runif', mockery::mock(c(.4, .6)))

  update_hrp2_and_render_infections(
    variables,
    renderer,
    parameters,
    timestep,
    to_D,
    treated,
    to_A
  )

  expect_bitset_update(variables$hrp2$queue_update_mock(), 1, c(1))
})

test_that('update_hrp2_and_render_infections renders age-stratified counts when configured', {
  timestep <- 10
  population <- 4
  parameters <- get_parameters(list(human_population = population))
  parameters <- set_epi_outputs(parameters, hrp2 = c(0, 1825, 100 * 365))

  variables <- list(
    birth = individual::IntegerVariable$new(-c(1, 20, 40, 60) * 365),
    hrp2 = mock_integer(rep(0, population)),
    hrp2_origin = mock_integer(rep(0, population))
  )
  renderer <- mock_render(timestep)

  to_D <- individual::Bitset$new(population)$insert(1)
  treated <- individual::Bitset$new(population)$insert(3)
  to_A <- individual::Bitset$new(population)

  update_hrp2_and_render_infections(
    variables,
    renderer,
    parameters,
    timestep,
    to_D,
    treated,
    to_A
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

test_that('create_hrp2_clearance_process clears hrp2-positive individuals in S or U only', {
  timestep <- 30
  population <- 5
  parameters <- get_parameters(list(human_population = population))
  parameters <- set_hrp2_parameters(parameters, hrp2_scale = 20)

  # individual 1: hrp2 negative, S (ignored)
  # individual 2: hrp2 positive, S (eligible)
  # individual 3: hrp2 positive, U (eligible: clearance starts at A -> U)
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

test_that('create_hrp2_clearance_process ties hrp2 in A to current lm detectability', {
  timestep <- 30
  population <- 4
  parameters <- get_parameters(list(human_population = population))

  # individuals 1-3 in A; 4 in D (untouched)
  # 1: detect_u 0.1 < 0.5 -> hrp2 on, origin asymptomatic (2)
  # 2: detect_u 0.9 > 0.5, currently hrp2 positive -> hrp2 off
  # 3: detect_u 0.3 < 0.5, currently hrp2 positive from a clinical infection -> stays on, origin 2
  variables <- list(
    hrp2 = mock_integer(c(0, 1, 1, 1)),
    hrp2_origin = mock_integer(c(0, 2, 1, 1)),
    detect_u = individual::DoubleVariable$new(c(0.1, 0.9, 0.3, 0.05)),
    birth = individual::IntegerVariable$new(rep(-365, population)),
    id = individual::DoubleVariable$new(rep(0, population)),
    state = individual::CategoricalVariable$new(
      c('S', 'A', 'D', 'U', 'Tr'),
      c('A', 'A', 'A', 'D')
    )
  )

  prob_mock <- mockery::mock(rep(0.5, 3))
  testthat::local_mocked_bindings(hrp2_asymptomatic_probability = prob_mock, .package = "malariasimulation")

  process <- create_hrp2_clearance_process(variables, parameters)
  process(timestep)

  mockery::expect_called(prob_mock, 1)
  expect_bitset_update(variables$hrp2$queue_update_mock(), 1, c(1, 3), call = 1)
  expect_bitset_update(variables$hrp2$queue_update_mock(), 0, c(2), call = 2)
  expect_bitset_update(variables$hrp2_origin$queue_update_mock(), 2, c(1, 3))
  # nobody hrp2-positive is in S or U, so no clearance
  mockery::expect_called(variables$hrp2$queue_update_mock(), 2)
})

test_that('create_hrp2_clearance_process does nothing when no one is hrp2 positive or in A', {
  timestep <- 30
  population <- 3
  parameters <- get_parameters(list(human_population = population))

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
  parameters <- get_parameters(list(human_population = population))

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
