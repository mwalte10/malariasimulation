#' @title Parameterise HRP2 antigen persistence
#' @description
#' Sets the mean duration of HRP2 positivity once an infection stops being
#' detectable by light microscopy (in A below the LM threshold, A -> U, or
#' Tr -> S) (an exponential/constant-hazard clearance process, matching how
#' infections are cleared elsewhere in the model - e.g. dd/da/du/dt, see
#' \code{\link{get_parameters}}). Every new clinical or asymptomatic
#' infection is HRP2 positive, so hrp2_scale is the only HRP2 parameter. See
#' \code{\link{get_parameters}} for details and the current (placeholder)
#' default.
#'
#' HRP2 is a P. falciparum antigen and HRP2-detecting RDTs are not used for
#' P. vivax, so this function only accepts a falciparum parameter set and the
#' HRP2 processes and outputs are only added for falciparum (see
#' \code{\link{run_simulation}}).
#'
#' There is no longer an hrp2_asymptomatic_prob parameter. It scaled the
#' probability that an asymptomatic infection was HRP2 positive, which is no
#' longer needed: HRP2 is assumed to be present whenever parasite density is
#' above the limit of LM detection, and to start declining once the
#' asymptomatic infection is no longer LM detectable.
#' @param parameters model parameters
#' @param hrp2_scale mean duration of HRP2 positivity after an infection
#' stops being detectable by light microscopy, in timesteps (the same rate
#' is used for everyone); default = NULL (leave unchanged)
#' @export
set_hrp2_parameters <- function(
    parameters,
    hrp2_scale = NULL
) {
  if (parameters$parasite != "falciparum") {
    stop("HRP2 is a P. falciparum antigen: set_hrp2_parameters() requires a falciparum parameter set")
  }
  if (!is.null(hrp2_scale)) {
    parameters$hrp2_scale <- hrp2_scale
  }
  parameters
}

#' @title Render new clinical infection counts and update HRP2 status
#' @description
#' Renders the number of new clinical infections this timestep, split into
#' treated and untreated, and marks new clinical infections as HRP2
#' positive (hrp2_origin = 1). Every new asymptomatic (patent, non-clinical)
#' infection (to_A) is also marked HRP2 positive (hrp2_origin = 2), whether
#' or not it is detectable by light microscopy (LM). Each to_A individual
#' also gets a new LM detectability draw (detect_u), used for LM detection
#' and for the daily HRP2 production check in A. Only to_D/treated are
#' counted towards n_treated_infections/n_untreated_infections: to_A never
#' contributes to those counts, only to HRP2 positivity.
#'
#' After onset, HRP2 is assumed to be present whenever parasite density is
#' above the limit of LM detection, so an individual in A is held HRP2
#' positive on days the infection is LM detectable and otherwise clears at
#' rate 1/hrp2_scale, as in U and S - see
#' create_hrp2_clearance_process().
#' @param variables a list of all of the model variables
#' @param renderer model render object
#' @param parameters model parameters
#' @param timestep current timestep
#' @param to_D bitset of humans newly moving to state D (untreated clinical)
#' @param treated bitset of humans newly moving to state Tr (treated clinical)
#' @param to_A bitset of humans newly moving to state A (asymptomatic, patent)
#' @noRd
update_hrp2_and_render_infections <- function(
    variables,
    renderer,
    parameters,
    timestep,
    to_D,
    treated,
    to_A
) {
  renderer$render('n_untreated_infections', to_D$size(), timestep)
  renderer$render('n_treated_infections', treated$size(), timestep)

  incidence_renderer(
    variables$birth,
    renderer,
    to_D,
    'untreated_infections_',
    parameters$hrp2_rendering_min_ages,
    parameters$hrp2_rendering_max_ages,
    timestep
  )
  incidence_renderer(
    variables$birth,
    renderer,
    treated,
    'treated_infections_',
    parameters$hrp2_rendering_min_ages,
    parameters$hrp2_rendering_max_ages,
    timestep
  )

  # HRP2 is a p.f antigen, so nothing below runs for a vivax parameter set.
  # The new-infection counts rendered above are not HRP2 specific and are
  # still rendered for both parasites.
  if (parameters$parasite != "falciparum") {
    return(invisible())
  }

  # One LM detectability draw per new asymptomatic infection, read back by
  # LM detection when rendering and by the daily HRP2 check in A
  # (create_hrp2_clearance_process()).
  if (to_A$size() > 0) {
    variables$detect_u$queue_update(stats::runif(to_A$size()), to_A)
  }

  # hrp2_origin: what set HRP2 most recently, clinical (1) or asymptomatic (2)
  new_hrp2_clinical <- to_D$copy()$or(treated)
  if (to_A$size() > 0) {
    variables$hrp2$queue_update(1, to_A)
    variables$hrp2_origin$queue_update(2, to_A)
  }
  if (new_hrp2_clinical$size() > 0) {
    variables$hrp2$queue_update(1, new_hrp2_clinical)
    variables$hrp2_origin$queue_update(1, new_hrp2_clinical)
  }
}

#' @title HRP2 status update and clearance process
#' @description
#' Each timestep:
#' \enumerate{
#'   \item Individuals in A (asymptomatic, patent) who are currently
#'   detectable by light microscopy (LM), detect_u < P(LM detection | current
#'   age and detection immunity), are set HRP2 positive: HRP2 is assumed to
#'   be present whenever parasite density is above the limit of LM
#'   detection. detect_u is the same draw used for LM detection, so
#'   every LM-detectable individual in A is HRP2 positive. This applies
#'   whatever set HRP2 (clinical or asymptomatic infection), and these
#'   individuals are recorded as asymptomatic origin (hrp2_origin = 2).
#'   Individuals in A who are not LM detectable are not changed directly:
#'   every new A infection starts HRP2 positive, and HRP2 is never reset to
#'   0 in A, only cleared (see below).
#'   \item HRP2-positive individuals who are not LM detectable (in A below the
#'   detection threshold, in U (subpatent) or in S (cleared)) clear HRP2 with
#'   a constant per-timestep hazard of 1/hrp2_scale, the same
#'   exponential/memoryless convention used for clearing infections
#'   elsewhere in the model (e.g. progression_rates = 1/dd, 1/da, 1/du, 1/dt).
#'   Clearance therefore starts when an infection becomes LM negative: while
#'   still in A, on moving from A to U if LM positive until then, or on
#'   moving from Tr to S. An individual in A whose HRP2 has cleared and who
#'   becomes LM detectable again is switched back on, because density is
#'   again above the limit of LM detection.
#'   Clearance is drawn on start-of-timestep values, so nobody is switched on
#'   and cleared on the same timestep.
#'   \item Individuals in D or Tr (clinical) stay HRP2 positive.
#' }
#' This process runs before the infection outcome process, so HRP2 set by a
#' new infection on the same timestep takes precedence.
#' @param variables a list of all of the model variables
#' @param parameters model parameters
#' @noRd
create_hrp2_clearance_process <- function(variables, parameters) {
  function(timestep) {
    asym <- variables$state$get_index_of('A')
    if (asym$size() > 0) {
      p_detect <- lm_detection_probability(
        get_age(variables$birth$get_values(asym), timestep),
        variables$id$get_values(asym),
        parameters
      )
      detected <- variables$detect_u$get_values(asym) < p_detect
      on <- bitset_at(asym, which(detected))
      lm_negative_A <- bitset_at(asym, which(!detected))
      if (on$size() > 0) {
        variables$hrp2$queue_update(1, on)
        variables$hrp2_origin$queue_update(2, on)
      }
    } else {
      lm_negative_A <- asym
    }

    positive <- variables$hrp2$get_index_of(1)
    if (positive$size() == 0) {
      return()
    }
    # decay starts once LM negative: A below the LM threshold, U, or S
    clearing <- variables$state$get_index_of(c('S', 'U'))$or(lm_negative_A)$and(positive)
    if (clearing$size() == 0) {
      return()
    }
    p_clear <- rate_to_prob(1 / parameters$hrp2_scale)
    cleared <- bitset_at(
      clearing,
      bernoulli_multi_p(rep(p_clear, clearing$size()))
    )
    if (cleared$size() > 0) {
      variables$hrp2$queue_update(0, cleared)
    }
  }
}

#' @title Render the total number of HRP2 positive humans
#' @param renderer model render object
#' @param variables a list of all of the model variables
#' @noRd
create_hrp2_renderer_process <- function(renderer, variables) {
  function(timestep) {
    renderer$render(
      'n_hrp2_positive',
      variables$hrp2$get_index_of(1)$size(),
      timestep
    )
  }
}

#' @title Render the number of HRP2 positive humans by age band
#' @param variables a list of all of the model variables
#' @param parameters model parameters
#' @param renderer model render object
#' @noRd
create_hrp2_age_renderer_process <- function(variables, parameters, renderer) {
  function(timestep) {
    positive <- variables$hrp2$get_index_of(1)
    for (i in seq_along(parameters$hrp2_rendering_min_ages)) {
      lower <- parameters$hrp2_rendering_min_ages[[i]]
      upper <- parameters$hrp2_rendering_max_ages[[i]]
      in_age <- in_age_range(variables$birth, timestep, lower, upper)
      renderer$render(
        paste0('n_hrp2_positive_', lower, '_', upper),
        positive$copy()$and(in_age)$size(),
        timestep
      )
    }
  }
}

#' @title Probability that an asymptomatic infection is detectable by light microscopy
#' @description
#' Used for the daily HRP2 check in A, which runs for falciparum only, so
#' LM detectability always depends on age and detection immunity (id).
#' @param age age of each individual, in timesteps
#' @param id detection immunity of each individual
#' @param parameters model parameters
#' @noRd
lm_detection_probability <- function(age, id, parameters) {
  probability_of_detection(age, id, parameters)
}
