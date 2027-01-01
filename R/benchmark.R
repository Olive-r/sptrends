#' Benchmark statistical methods across known-truth simulation scenarios
#'
#' Coordinates reproducible Monte Carlo experiments without tying the
#' benchmark to sptrends implementations. Each method is an ordinary function,
#' so methods from other packages can be evaluated under exactly the same
#' simulated realisations and truth fields.
#'
#' **Function type:** **Benchmarking function** -- coordinates simulation,
#' method execution, scoring and timing; it is not an inferential workflow.
#'
#' @section Typical use:
#' Define named scenarios, define package or external method wrappers, and run
#' the same methods on every generated realisation. Built-in scoring is
#' available for prewhitening, trend tests, slopes, FDR and FWER. A custom
#' evaluator supports arbitrary result structures without changing the Monte
#' Carlo engine.
#'
#' @section Methodological details:
#' **Paired method comparison**
#'
#' A replicate seed is generated once and shared by every method within that
#' replicate. Consequently, method differences are paired within identical
#' data, known truth, prepared input and evaluation domain rather than
#' confounded with different random fields or cell subsets. The returned table
#' retains replicate-level results; uncertainty summaries must be calculated
#' across those independent replicates, not across raster cells.
#'
#' **Statistical assumptions**
#'
#' Performance estimates are conditional on the simulated scenarios and the
#' common evaluation domain. Monte Carlo replicates, not raster cells, are
#' the independent units used to estimate repeated-sampling behaviour.
#'
#' **Computational considerations**
#'
#' Runtime grows with scenarios, replicates and methods. Scenario results are
#' retained at replicate level so expensive experiments can be summarised or
#' plotted without rerunning the methods.
#'
#' `n_cores` shares the replicates among several R processes. Every replicate
#' has its own seeds, one for the simulation and one for the methods, so the
#' results do not depend on the number of cores. Starting the processes takes
#' a few seconds: it pays off in long experiments, not in short ones. Loaded
#' packages and the workspace objects the methods use are sent to them, except
#' rasters, which must come from the scenarios or `evaluation_mask`.
#'
#' `checkpoint_dir` saves each finished scenario. Repeating an interrupted call
#' with the same folder continues from the last one; a folder that holds a
#' different experiment is rejected.
#'
#' **Limitations**
#'
#' Built-in scorers require the documented truth components. Method-specific
#' objects or cluster-level targets require a custom `evaluator`; incompatible
#' method-specific evaluation domains are deliberately rejected.
#'
#' **Quality assurance**
#'
#' Tests cover every supported stage, paired inputs, external simulators,
#' common masks, reproducible seeds, timing, failures, summaries and plots.
#' In an independent full run, 500 replicates were evaluated in each of eight
#' spatiotemporal scenarios. Cell-level MK decisions and directions agreed
#' exactly between sptrends and `Kendall::MannKendall()` for every retained
#' performance metric, while paired seeds, summaries and graphics passed all
#' recorded controls. This validates the benchmark orchestration and scoring;
#' it does not imply that every method compared by future users is equivalent.
#'
#' @param scenarios Named list of argument lists passed to `simulator`.
#' @param methods Named list of functions. Each receives `(input, simulation)`
#'   and returns a transformed raster series for `stage = "prewhitening"`, a
#'   detection object for trend/FDR/FWER stages, a slope
#'   raster/vector for `stage = "slope"`, or an object accepted by `evaluator`.
#' @param n_replicates Positive integer number of realisations per scenario.
#' @param stage One of `"prewhitening"`, `"trend_test"`, `"slope"`, `"fdr"`,
#'   `"fwer"`, or `"custom"`.
#'   `"detection"` is retained as an alias for `"trend_test"`.
#' @param simulator Function used to generate one known-truth realisation. It
#'   must accept the scenario arguments plus `seed`, and return at least
#'   `series`, `true_signal`, `true_direction`, and `true_slope` components
#'   when the corresponding built-in scorer is used.
#' @param prepare Optional function called once per replicate as
#'   `prepare(series, simulation)`. Its result becomes the identical `input`
#'   passed to every method. Use it to compute one common p-value or statistic
#'   map before comparing FDR or FWER methods.
#' @param evaluator Optional scoring function called as
#'   `evaluator(outputs, simulation)`. Required for `stage = "custom"`.
#' @param seed Integer seed that deterministically generates replicate seeds.
#'   The caller's own random state is restored on exit.
#' @param metrics Metrics passed to [compare_detections()] for detection
#'   benchmarks.
#' @param evaluation_mask Optional common mask or a function of `simulation`
#'   returning one. The same mask is applied to every method so all methods
#'   are compared on exactly the same cells.
#' @param n_cores Positive integer number of R processes. Default `1`.
#' @param checkpoint_dir Folder where finished scenarios are saved, so that an
#'   interrupted benchmark can be resumed, or `NULL` (default).
#' @param verbose Logical. If `TRUE`, report method-level progress, elapsed
#'   duration and estimated time remaining across the complete Monte Carlo
#'   experiment. Simulator-level verbosity is disabled automatically when the
#'   simulator exposes a `verbose` argument and the scenario does not override
#'   it.
#'
#' @return A data frame with one row per scenario, replicate and method,
#'   including explicit scenario factors, known-truth composition, elapsed
#'   time and stage-appropriate accuracy metrics. It has classes
#'   `"sptrends_benchmark"` and `"sptrends"`, providing unified
#'   `print()`, `summary()`, and scenario-performance `plot()` methods.
#'   `DomainCells`, `TrueNulls`, `Pi0` and `SignalProportion` describe the
#'   cells actually scored, without those the methods left missing; with a
#'   custom `evaluator`, the cells inside `evaluation_mask`.
#'
#' @examples
#' methods <- list(
#'   MK = function(series, simulation) {
#'     fit <- trend_test(series, method = "MK", report = FALSE,
#'                       verbose = FALSE)
#'     list(significant = fit$stats$p <= 0.05,
#'          direction = fit$stats$S)
#'   }
#' )
#' scenarios <- list(null = list(nrow = 6, ncol = 6, n_time = 8,
#'                               trend_fraction = 0))
#' result <- benchmark_methods(scenarios, methods, n_replicates = 2,
#'                             seed = 1, verbose = FALSE)
#' result
#'
#' @family validation functions
#' @seealso [simulation_design()], [sim_trend_stack()],
#'   [compare_detections()], [benchmark_summary()]
#' @export
benchmark_methods <- function(scenarios, methods, n_replicates = 100L,
                              stage = c("trend_test", "prewhitening", "slope",
                                        "fdr", "fwer", "custom", "detection"),
                              simulator = sim_trend_stack, prepare = NULL,
                              evaluator = NULL,
                              seed = 1L,
                              metrics = c("type_i", "type_ii", "type_iii",
                                          "field_power",
                                          "global_power",
                                          "within_image_power",
                                          "directional_power", "fdr"),
                              evaluation_mask = NULL, n_cores = 1,
                              checkpoint_dir = NULL, verbose = TRUE) {
  finish_timer <- .sptrends_elapsed_timer("benchmark_methods()", verbose)
  on.exit(finish_timer(), add = TRUE)
  stage <- match.arg(stage)
  if (stage == "detection") stage <- "trend_test"
  if (!is.list(scenarios) || length(scenarios) == 0L) {
    stop("'scenarios' must be a non-empty list of argument lists.")
  }
  if (is.null(names(scenarios)) || any(names(scenarios) == "")) {
    stop("'scenarios' must be named.")
  }
  if (!is.list(methods) || length(methods) == 0L ||
      is.null(names(methods)) || any(names(methods) == "") ||
      !all(vapply(methods, is.function, logical(1)))) {
    stop("'methods' must be a non-empty named list of functions.")
  }
  if (length(n_replicates) != 1L || !is.numeric(n_replicates) ||
      is.na(n_replicates) || n_replicates < 1 ||
      n_replicates != floor(n_replicates)) {
    stop("'n_replicates' must be one positive integer.")
  }
  if (stage == "custom" && !is.function(evaluator)) {
    stop("'evaluator' must be supplied for stage = 'custom'.")
  }
  if (!is.null(prepare) && !is.function(prepare)) {
    stop("'prepare' must be NULL or a function.")
  }
  if (!is.numeric(seed) || length(seed) != 1L || is.na(seed) ||
      !is.finite(seed)) {
    stop("'seed' must be one finite numeric value.")
  }
  n_cores <- .validate_positive_integer(n_cores, "n_cores")
  if (!is.null(checkpoint_dir) &&
      (!is.character(checkpoint_dir) || length(checkpoint_dir) != 1L ||
       is.na(checkpoint_dir) || !nzchar(checkpoint_dir))) {
    stop("'checkpoint_dir' must be NULL or the path of one folder.")
  }

  # Validate every scenario before starting potentially expensive
  # simulations. Scenarios are not required to share the same argument
  # names (a null scenario need not set spatial_rho; different
  # spatial_model choices take different parameters) -- without this
  # upfront check, a mismatch between scenarios' own argument names
  # only surfaced as a do.call(rbind, ...) column-mismatch error at
  # the very end, after every scenario/replicate/method combination
  # had already run.
  reserved_scenario_names <- c(
    "Scenario", "Replicate", "Seed", "Elapsed", "Method",
    "DomainCells", "TrueNulls", "Pi0", "SignalProportion"
  )
  for (scenario_name in names(scenarios)) {
    scenario_arguments <- scenarios[[scenario_name]]
    if (!is.list(scenario_arguments)) {
      stop(sprintf("Scenario '%s' is not an argument list.",
                   scenario_name))
    }
    if (length(scenario_arguments) > 0L &&
        (is.null(names(scenario_arguments)) ||
         any(names(scenario_arguments) == "") ||
         anyDuplicated(names(scenario_arguments)))) {
      stop(sprintf("Scenario '%s' must contain uniquely named arguments.",
                   scenario_name))
    }
    overlap_reserved <- intersect(names(scenario_arguments),
                                  reserved_scenario_names)
    if (length(overlap_reserved) > 0L) {
      stop(sprintf("Scenario '%s' uses reserved argument name(s): %s.",
                   scenario_name, paste(overlap_reserved, collapse = ", ")))
    }
  }
  # Common schema for heterogeneous scenario argument lists -- every
  # scenario's own column set gets padded to this shared union later,
  # rather than requiring identical argument names across scenarios.
  scenario_argument_names <- unique(unlist(
    lapply(scenarios, names), use.names = FALSE
  ))

  withr::local_seed(seed)
  replicate_seeds <- sample.int(.Machine$integer.max,
                                length(scenarios) * n_replicates)
  # Separate seeds for the methods, so those that draw random numbers give
  # the same result whatever the number of cores.
  method_seeds <- sample.int(.Machine$integer.max,
                             length(scenarios) * n_replicates)
  settings <- list(
    simulator = simulator, prepare = prepare, methods = methods,
    evaluator = evaluator, stage = stage, metrics = metrics,
    evaluation_mask = evaluation_mask,
    silence_simulator = "verbose" %in% names(formals(simulator)),
    scenario_argument_names = scenario_argument_names)
  tasks <- lapply(seq_along(replicate_seeds), function(index) {
    list(scenario = (index - 1L) %/% n_replicates + 1L,
         replicate = (index - 1L) %% n_replicates + 1L,
         seed = replicate_seeds[[index]],
         method_seed = method_seeds[[index]])
  })
  # One block per scenario. Finished blocks are read from the checkpoint.
  blocks <- split(tasks, vapply(tasks, `[[`, numeric(1), "scenario"))
  checkpoint <- .benchmark_checkpoint(checkpoint_dir, scenarios, settings,
                                      n_replicates, seed)
  rows <- lapply(seq_along(blocks), checkpoint$read)
  pending <- which(vapply(rows, is.null, logical(1)))
  if (verbose && length(pending) < length(blocks)) {
    message(sprintf("%d of %d scenarios read from '%s'.",
                    length(blocks) - length(pending), length(blocks),
                    checkpoint_dir))
  }
  if (length(pending) > 0L) {
    runner <- if (n_cores > 1L) {
      .benchmark_parallel(blocks[pending], scenarios, settings, n_cores,
                          verbose)
    } else {
      .benchmark_sequential(blocks[pending], scenarios, settings, verbose)
    }
    on.exit(runner$close(), add = TRUE)
    for (index in pending) {
      rows[[index]] <- do.call(rbind, runner$run(blocks[[index]]))
      checkpoint$write(index, rows[[index]])
    }
    runner$close()
  }
  result <- do.call(rbind, rows)
  rownames(result) <- NULL
  truth_fields <- c(
    "DomainCells", "TrueNulls", "Pi0", "SignalProportion")
  scenario_fields <- scenario_argument_names
  attr(result, "scenario_fields") <- scenario_fields
  attr(result, "truth_fields") <- truth_fields
  attr(result, "stage") <- stage
  class(result) <- c("sptrends_benchmark", "sptrends", "data.frame")
  result
}

#' Simulate one replicate, run every method on it and score the results
#' @noRd
.benchmark_replicate <- function(task, scenarios, settings,
                                 step = function() NULL) {
  scenario_name <- names(scenarios)[[task$scenario]]
  arguments <- scenarios[[task$scenario]]
  methods <- settings$methods
  simulation_arguments <- utils::modifyList(
    arguments, list(seed = task$seed))
  if (settings$silence_simulator &&
      !"verbose" %in% names(simulation_arguments)) {
    simulation_arguments$verbose <- FALSE
  }
  simulation <- do.call(settings$simulator, simulation_arguments)
  withr::local_seed(task$method_seed)
  shared_input <- if (is.function(settings$prepare)) {
    settings$prepare(simulation$series, simulation)
  } else {
    simulation$series
  }
  outputs <- list()
  timings <- numeric(length(methods))
  names(timings) <- names(methods)
  for (method_name in names(methods)) {
    started <- proc.time()[["elapsed"]]
    outputs[[method_name]] <- methods[[method_name]](
      shared_input, simulation)
    timings[[method_name]] <- proc.time()[["elapsed"]] - started
    step()
  }
  current_mask <- if (is.function(settings$evaluation_mask)) {
    settings$evaluation_mask(simulation)
  } else {
    settings$evaluation_mask
  }
  scores <- .benchmark_score(outputs, simulation, settings$stage,
                             settings$evaluator, settings$metrics,
                             current_mask)
  .validate_benchmark_scores(scores, names(methods))
  scenario_data <- .benchmark_scenario_data(
    arguments, simulation, current_mask, attr(scores, "evaluated"))
  for (missing_name in setdiff(settings$scenario_argument_names,
                               names(scenario_data))) {
    scenario_data[[missing_name]] <- NA
  }
  truth_fields_order <- c("DomainCells", "TrueNulls", "Pi0",
                          "SignalProportion")
  scenario_data <- scenario_data[
    c(settings$scenario_argument_names,
      intersect(truth_fields_order, names(scenario_data)))
  ]
  overlap <- intersect(names(scenario_data), names(scores))
  if (length(overlap) > 0L) {
    stop("Scenario and score columns overlap: ",
         paste(overlap, collapse = ", "), ".")
  }
  do.call(rbind, lapply(names(methods), function(method_name) {
    cbind(
      data.frame(Scenario = scenario_name,
                 Replicate = task$replicate,
                 Seed = task$seed,
                 Elapsed = timings[[method_name]]),
      scenario_data,
      scores[scores$Method == method_name, , drop = FALSE])
  }))
}

#' Run the replicates one after another
#' @noRd
.benchmark_sequential <- function(blocks, scenarios, settings, verbose) {
  progress <- .sptrends_progress(
    sum(lengths(blocks)) * length(settings$methods), "Benchmarking methods",
    verbose)
  settings$simulator <- .warn_once(settings$simulator)
  completed <- 0L
  step <- function() {
    completed <<- completed + 1L
    .sptrends_progress_step(progress, completed)
  }
  list(
    run = function(tasks) {
      lapply(tasks, .benchmark_replicate, scenarios = scenarios,
             settings = settings, step = step)
    },
    close = function() .sptrends_progress_close(progress))
}

#' Share the replicates among several R processes
#' @noRd
.benchmark_parallel <- function(blocks, scenarios, settings, n_cores,
                                verbose) {
  # Rasters cannot travel between processes unless they are packed.
  pack <- function(x) if (inherits(x, "SpatRaster")) terra::wrap(x) else x
  scenarios <- lapply(scenarios, function(arguments) lapply(arguments, pack))
  settings$evaluation_mask <- pack(settings$evaluation_mask)
  helpers <- .benchmark_globals(settings[c(
    "simulator", "prepare", "methods", "evaluator", "evaluation_mask")])

  cluster <- .sptrends_shared_cluster(min(n_cores, max(lengths(blocks))))
  progress <- .sptrends_progress(
    length(blocks), "Benchmarking scenarios", verbose)
  open <- TRUE
  close <- function() {
    if (open) {
      .sptrends_progress_close(progress)
      if (!is.null(cluster)) parallel::stopCluster(cluster)
    }
    open <<- FALSE
  }
  ready <- FALSE
  on.exit(if (!ready) close(), add = TRUE)
  parallel::clusterCall(cluster, .benchmark_start_worker, .libPaths(),
                        rev(.packages()), RNGkind())
  if (length(helpers) > 0L) {
    parallel::clusterExport(cluster, helpers, envir = globalenv())
  }
  ready <- TRUE
  completed <- 0L
  seen <- character()
  run <- function(tasks) {
    results <- parallel::clusterApplyLB(
      cluster, tasks, .benchmark_worker, scenarios = scenarios,
      settings = settings)
    completed <<- completed + 1L
    .sptrends_progress_step(progress, completed)
    messages <- unique(unlist(lapply(results, `[[`, "warnings")))
    for (message in setdiff(messages, seen)) warning(message, call. = FALSE)
    seen <<- union(seen, messages)
    lapply(results, `[[`, "rows")
  }
  list(run = run, close = close)
}

#' Keep each finished scenario on disk, so a benchmark can be resumed
#' @noRd
.benchmark_checkpoint <- function(path, scenarios, settings, n_replicates,
                                  seed) {
  if (is.null(path)) {
    return(list(read = function(index) NULL,
                write = function(index, rows) invisible(NULL)))
  }
  if (!dir.exists(path) && !dir.create(path, recursive = TRUE)) {
    stop("'checkpoint_dir' could not be created: '", path, "'.")
  }
  # What identifies the experiment: a folder is never reused for another one.
  describe <- function(x) {
    if (inherits(x, "SpatRaster")) {
      return(list(terra::values(x), as.vector(terra::ext(x)), terra::crs(x)))
    }
    if (is.function(x)) {
      return(c(deparse(args(x)), deparse(body(x))))
    }
    if (is.list(x)) return(lapply(unclass(x), describe))
    x
  }
  described <- settings[c("simulator", "prepare", "methods", "evaluator",
                          "stage", "metrics", "evaluation_mask")]
  identity <- list(scenarios = lapply(seq_along(scenarios), function(index) {
    describe(scenarios[[index]])
  }), names = names(scenarios), settings = describe(described),
  n_replicates = as.numeric(n_replicates), seed = as.numeric(seed))
  file_name <- function(index) {
    file.path(path, sprintf("scenario_%04d.rds", index))
  }
  key_file <- file.path(path, "benchmark.rds")
  if (!file.exists(key_file)) {
    saveRDS(identity, key_file)
  } else if (!isTRUE(all.equal(readRDS(key_file), identity,
                               tolerance = 0))) {
    stop("'checkpoint_dir' holds a different benchmark: '", path, "'. ",
         "Use another folder.")
  }
  list(
    read = function(index) {
      if (file.exists(file_name(index))) readRDS(file_name(index)) else NULL
    },
    write = function(index, rows) {
      # Written aside first: an interruption never leaves half a file.
      partial <- paste0(file_name(index), ".part")
      saveRDS(rows, partial)
      file.rename(partial, file_name(index))
    })
}

#' Prepare a worker process like the current session
#' @noRd
.benchmark_start_worker <- function(library_paths, packages, kind) {
  .libPaths(library_paths)
  for (package in packages) {
    suppressPackageStartupMessages(
      library(package, character.only = TRUE))
  }
  do.call(RNGkind, as.list(kind))
  NULL
}

#' Run one replicate in a worker process, keeping its warnings
#' @noRd
.benchmark_worker <- function(task, scenarios, settings) {
  unpack <- function(x) {
    if (inherits(x, "PackedSpatRaster")) terra::unwrap(x) else x
  }
  scenarios <- lapply(scenarios, function(arguments) lapply(arguments, unpack))
  settings$evaluation_mask <- unpack(settings$evaluation_mask)
  warnings <- character()
  rows <- withCallingHandlers(
    .benchmark_replicate(task, scenarios, settings),
    warning = function(condition) {
      warnings <<- c(warnings, conditionMessage(condition))
      invokeRestart("muffleWarning")
    })
  list(rows = rows, warnings = unique(warnings))
}

#' Names that a piece of code defines itself: assignments, loop variables and
#' arguments of inner functions
#' @noRd
.benchmark_locals <- function(code) {
  parts <- as.list(code)
  head <- if (is.name(parts[[1L]])) as.character(parts[[1L]]) else ""
  own <- if (head == "function") {
    names(parts[[2L]])
  } else if (head %in% c("<-", "=", "for") && is.name(parts[[2L]])) {
    as.character(parts[[2L]])
  }
  c(own, unlist(lapply(Filter(is.call, parts), .benchmark_locals)))
}

#' Objects of the global environment used by the supplied functions
#' @noRd
.benchmark_globals <- function(functions) {
  found <- character()
  pending <- unlist(functions, recursive = TRUE)
  pending <- Filter(is.function, pending)
  while (length(pending) > 0L) {
    used <- unique(unlist(lapply(pending, function(f) {
      if (is.primitive(f) || isNamespace(environment(f))) {
        return(character())
      }
      code <- as.call(c(as.name("{"), body(f), unname(formals(f))))
      setdiff(all.names(code), c(names(formals(f)), .benchmark_locals(code)))
    })))
    new <- setdiff(used[vapply(used, exists, logical(1),
                               envir = globalenv(), inherits = FALSE)], found)
    found <- c(found, new)
    pending <- Filter(is.function, mget(new, envir = globalenv()))
  }
  rasters <- found[vapply(found, function(name) {
    inherits(get(name, envir = globalenv()), "SpatRaster")
  }, logical(1))]
  if (length(rasters) > 0L) {
    stop("With n_cores > 1, methods cannot use rasters of the workspace: ",
         paste(rasters, collapse = ", "), ". Pass them through the ",
         "scenarios or 'evaluation_mask'.", call. = FALSE)
  }
  found
}

#' Call a simulator repeatedly, showing each different warning only once
#' @noRd
.warn_once <- function(simulator) {
  force(simulator)
  seen <- character()
  repeated <- function(...) {
    withCallingHandlers(
      simulator(...),
      warning = function(condition) {
        message <- conditionMessage(condition)
        if (message %in% seen) invokeRestart("muffleWarning")
        seen <<- c(seen, message)
      })
  }
  repeated
}

#' Retain scenario factors and known-truth composition as columns
#' @noRd
.benchmark_scenario_data <- function(arguments, simulation,
                                     evaluation_mask = NULL,
                                     evaluated = NULL) {
  reserved <- c(
    "Scenario", "Replicate", "Seed", "Elapsed", "Method",
    "DomainCells", "TrueNulls", "Pi0", "SignalProportion")
  if (length(intersect(names(arguments), reserved)) > 0L) {
    stop("Scenario arguments use a reserved benchmark column name.")
  }
  values <- lapply(arguments, function(value) {
    if (inherits(value, "SpatRaster")) {
      return(sprintf("<SpatRaster[%d cells]>", terra::ncell(value)))
    }
    if (is.matrix(value)) {
      return(sprintf("<matrix[%dx%d]>", nrow(value), ncol(value)))
    }
    if (length(value) == 1L && !is.list(value)) return(value)
    if (is.atomic(value) && length(value) <= 4L) {
      return(paste(value, collapse = ","))
    }
    sprintf("<%s[%d]>", class(value)[1L], length(value))
  })
  truth <- if (!is.null(simulation$true_signal)) {
    if (inherits(simulation$true_signal, "SpatRaster")) {
      terra::values(simulation$true_signal, mat = FALSE)
    } else {
      as.vector(simulation$true_signal)
    }
  } else if (!is.null(simulation$true_slope)) {
    if (inherits(simulation$true_slope, "SpatRaster")) {
      terra::values(simulation$true_slope, mat = FALSE) != 0
    } else {
      as.vector(simulation$true_slope) != 0
    }
  } else {
    NULL
  }
  if (is.null(truth)) {
    m <- if (inherits(simulation$series, "SpatRaster")) {
      terra::ncell(simulation$series)
    } else {
      NA_integer_
    }
    m1 <- NA_integer_
  } else {
    valid <- !is.na(truth)
    if (!is.null(evaluation_mask)) {
      mask <- if (inherits(evaluation_mask, "SpatRaster")) {
        terra::values(evaluation_mask, mat = FALSE)
      } else as.vector(evaluation_mask)
      if (length(mask) != length(truth)) {
        stop("'evaluation_mask' and ground truth differ in length.")
      }
      valid <- valid & !is.na(mask) & mask != 0
    }
    m <- sum(valid)
    m1 <- sum(truth[valid] != 0)
  }
  if (!is.null(evaluated)) {
    # Cells actually scored: a method may not return a value in all of them.
    m <- evaluated[["cells"]]
    m1 <- evaluated[["signals"]]
  }
  derived <- list(
    DomainCells = m,
    TrueNulls = if (is.na(m1)) NA_integer_ else m - m1,
    Pi0 = if (is.na(m1) || m == 0L) NA_real_ else (m - m1) / m,
    SignalProportion = if (is.na(m1) || m == 0L) {
      NA_real_
    } else {
      m1 / m
    })
  as.data.frame(c(values, derived), stringsAsFactors = FALSE)
}

#' Validate the method rows returned by a benchmark scorer
#' @noRd
.validate_benchmark_scores <- function(scores, method_names) {
  if (!is.data.frame(scores) || !"Method" %in% names(scores)) {
    stop("A benchmark evaluator must return a data frame with Method.")
  }
  if (anyDuplicated(scores$Method) ||
      !setequal(as.character(scores$Method), method_names)) {
    stop("Benchmark scores must contain exactly one row per method.")
  }
  invisible(TRUE)
}

#' @noRd
.benchmark_score <- function(outputs, simulation, stage, evaluator, metrics,
                             evaluation_mask) {
  if (is.function(evaluator)) return(evaluator(outputs, simulation))
  detection_stages <- c("trend_test", "fdr", "fwer")
  if (stage %in% detection_stages) {
    result <- compare_detections(
      outputs, simulation$true_signal,
      metrics = setdiff(metrics, "fwer"),
      truth_direction = simulation$true_direction,
      evaluation_mask = evaluation_mask, verbose = FALSE)
    attr(result, "evaluated") <- list(
      cells = result$TP[1L] + result$FP[1L] + result$TN[1L] + result$FN[1L],
      signals = result$TP[1L] + result$FN[1L])
    discoveries <- result$TP + result$FP
    result$FalseDiscoveryProportion <- ifelse(
      discoveries == 0, 0, result$FP / discoveries)
    result$AnyFalsePositive <- as.numeric(result$FP > 0)
    return(result)
  }
  if (stage == "prewhitening") {
    return(.benchmark_prewhitening(outputs, simulation, evaluation_mask))
  }
  if (is.null(simulation$true_slope)) {
    stop("stage = 'slope' requires the simulator's output to include ",
         "'true_slope' (missing here -- check your 'simulator' function).")
  }
  truth <- if (inherits(simulation$true_slope, "SpatRaster")) {
    terra::values(simulation$true_slope, mat = FALSE)
  } else as.vector(simulation$true_slope)
  estimates <- lapply(outputs, function(x) {
    if (inherits(x, "SpatRaster")) terra::values(x, mat = FALSE) else as.vector(x)
  })
  domain <- .benchmark_common_domain(
    lapply(estimates, is.finite), truth, evaluation_mask)
  .check_same_grid(c(
    list(simulation$true_slope, evaluation_mask), unname(outputs)))
  rows <- lapply(names(outputs), function(method_name) {
    estimate <- estimates[[method_name]]
    # Nota: no se repite aqui la comprobacion de longitud -- ya la
    # hace .benchmark_common_domain() arriba, para CADA elemento de
    # 'estimates', antes de que este bucle se ejecute siquiera.
    ok <- domain
    error <- estimate[ok] - truth[ok]
    data.frame(
      Method = method_name,
      Bias = mean(error), MAE = mean(abs(error)),
      RMSE = sqrt(mean(error^2)),
      DirectionError = mean(sign(estimate[ok]) != sign(truth[ok])))
  })
  result <- do.call(rbind, rows)
  attr(result, "evaluated") <- list(
    cells = sum(domain), signals = sum(truth[domain] != 0))
  result
}

#' Score transformed series against known temporal structure
#' @noRd
.benchmark_prewhitening <- function(outputs, simulation, evaluation_mask = NULL) {
  if (is.null(simulation$true_slope)) {
    stop("stage = 'prewhitening' requires the simulator's output to ",
         "include 'true_slope' (missing here -- check your 'simulator' ",
         "function).")
  }
  true_slope <- if (inherits(simulation$true_slope, "SpatRaster")) {
    terra::values(simulation$true_slope, mat = FALSE)
  } else as.vector(simulation$true_slope)
  validity <- lapply(outputs, function(output) {
    transformed <- if (is.list(output) && !is.null(output$series)) {
      output$series
    } else output
    if (!inherits(transformed, "SpatRaster")) {
      stop("Prewhitening output must contain a SpatRaster series.")
    }
    values <- terra::values(transformed, mat = TRUE)
    if (nrow(values) != length(true_slope)) {
      stop("Prewhitening output and truth differ in cell count.")
    }
    rowSums(is.finite(values)) == ncol(values)
  })
  domain <- .benchmark_common_domain(validity, true_slope, evaluation_mask)
  .check_same_grid(c(
    list(simulation$true_slope, evaluation_mask),
    lapply(unname(outputs), function(output) {
      if (is.list(output) && !is.null(output$series)) output$series else output
    })))
  rows <- lapply(names(outputs), function(method_name) {
    output <- outputs[[method_name]]
    transformed <- if (is.list(output) && !is.null(output$series)) {
      output$series
    } else {
      output
    }
    # Nota: no se repiten aqui las comprobaciones de "es SpatRaster" ni
    # de "cuenta de celdas" -- el bucle de 'validity' arriba ya las
    # hace, para CADA elemento de 'outputs', antes de que este bucle
    # se ejecute siquiera. Solo se comprueba aqui lo que aun no se
    # habia comprobado: el numero minimo de pasos temporales.
    values <- terra::values(transformed, mat = TRUE)
    if (ncol(values) < 3L) {
      stop(sprintf(
        "Prewhitening output '%s' needs at least three time steps.",
        method_name))
    }
    time <- seq_len(ncol(values))
    centred_time <- time - mean(time)
    denominator <- sum(centred_time^2)
    estimated_slope <- as.vector(values %*% centred_time / denominator)
    residuals <- values - outer(estimated_slope, time)
    lag1 <- vapply(seq_len(nrow(residuals)), function(index) {
      series <- residuals[index, ]
      if (any(!is.finite(series)) || stats::sd(series) == 0) {
        return(NA_real_)
      }
      stats::cor(series[-length(series)], series[-1L])
    }, numeric(1))
    slope_error <- estimated_slope - true_slope
    modified_fraction <- NA_real_
    if (is.list(output) && inherits(output$diagnostics, "SpatRaster") &&
        "Modified" %in% names(output$diagnostics)) {
      modified <- terra::values(
        output$diagnostics$Modified, mat = FALSE)
      modified_fraction <- mean(modified[domain] != 0, na.rm = TRUE)
    }
    data.frame(
      Method = method_name,
      ResidualACF1 = .benchmark_mean(lag1[domain]),
      AbsResidualACF1 = .benchmark_mean(abs(lag1[domain])),
      SlopeBias = .benchmark_mean(slope_error[domain]),
      SlopeMAE = .benchmark_mean(abs(slope_error[domain])),
      SlopeRMSE = sqrt(.benchmark_mean(slope_error[domain]^2)),
      ModifiedFraction = modified_fraction,
      OutputLength = ncol(values))
  })
  result <- do.call(rbind, rows)
  attr(result, "evaluated") <- list(
    cells = sum(domain), signals = sum(true_slope[domain] != 0))
  result
}

#' @noRd
.benchmark_common_domain <- function(validity, truth, evaluation_mask) {
  base <- is.finite(truth)
  if (!is.null(evaluation_mask)) {
    mask <- if (inherits(evaluation_mask, "SpatRaster")) {
      terra::values(evaluation_mask, mat = FALSE)
    } else as.vector(evaluation_mask)
    if (length(mask) != length(truth)) {
      stop("'evaluation_mask' and ground truth differ in length.")
    }
    base <- base & !is.na(mask) & mask != 0
  }
  domains <- lapply(validity, function(ok) {
    if (length(ok) != length(truth)) {
      stop("Method output and ground truth differ in length.")
    }
    ok & base
  })
  if (!all(vapply(domains, identical, logical(1), domains[[1]]))) {
    stop("Methods have different valid evaluation domains. Supply one ",
         "common 'evaluation_mask' excluding cells unavailable to any method.")
  }
  if (!any(domains[[1]])) stop("No valid cells in the evaluation domain.")
  domains[[1]]
}

#' Summarise a method benchmark across Monte Carlo replicates
#'
#' Aggregates the replicate-level output of [benchmark_methods()] while
#' preserving scenarios and methods. For detection-like stages, empirical FDR
#' is the mean false-discovery proportion and empirical FWER is the proportion
#' of replicates containing at least one false positive.
#'
#' **Function type:** **Benchmarking function** -- summarises known-truth
#' experiments; it does not perform statistical inference on user data.
#'
#' @section Typical use:
#' Run [benchmark_methods()] and pass its result directly to this function.
#'
#' @section Methodological details:
#' **Monte Carlo aggregation**
#'
#' Replicates, rather than raster cells, are the independent Monte Carlo units.
#' Therefore FDR and FWER are aggregated across replicate-level false
#' discovery proportions and false-positive indicators, respectively.
#'
#' **Main measures**
#'
#' `measures = "main"` returns five columns. FWER is the proportion of
#' replicates with at least one false positive, kept apart for replicates
#' without any signal (`FWERWithoutSignal`) and with it (`FWERWithSignal`).
#' FDR is the mean proportion of false discoveries; without signal it equals
#' FWER. `GlobalPower` is the proportion of replicates that detect at least
#' one cell with a true trend, and `WithinImagePower` the mean proportion of
#' those cells detected. BH, BKY and BY control FDR, not FWER: a high FWER
#' with signal does not mean that they fail.
#'
#' **Computational considerations**
#'
#' Aggregation operates on the retained benchmark table and does not rerun
#' simulations or methods.
#'
#' **Limitations**
#'
#' Summary precision depends on the number of independent replicates and the
#' range of scenarios evaluated. It does not generalise beyond those designs.
#'
#' **Quality assurance**
#'
#' Tests verify grouping, scenario retention, means, standard deviations,
#' empirical FDR and FWER, CSV output and invalid input handling. The retained
#' external validation also verifies the summaries against 4,000 paired MK
#' replicates and 33 independent simulation-cycle controls.
#'
#' @param x Replicate-level result returned by [benchmark_methods()].
#' @param path Character or `NULL`. If supplied, the summary is written as a
#'   CSV file at this path.
#' @param verbose Logical. If `TRUE`, reports progress, elapsed time and the
#'   estimated time remaining while scenario-method groups are summarised.
#' @param measures `"all"` (default) for the mean and standard deviation of
#'   every metric, or `"main"` for FWER with and without signal, FDR, global
#'   power and within-image power.
#'
#' @return A data frame with one row per scenario and method, retained
#'   scenario factors, the number of
#'   replicates, means and standard deviations of numerical metrics, and
#'   `EmpiricalFDR`/`EmpiricalFWER` when detection metrics are present. With
#'   `measures = "main"`, the five columns described above.
#'
#' @examples
#' x <- structure(
#'   data.frame(Scenario = rep("null", 2), Replicate = 1:2,
#'              Method = rep("method", 2), TP = 0, FP = c(1, 0), FN = 0,
#'              FalseDiscoveryProportion = c(1, 0),
#'              AnyFalsePositive = c(1, 0)),
#'   class = c("sptrends_benchmark", "data.frame"))
#' benchmark_summary(x, verbose = FALSE)
#' benchmark_summary(x, verbose = FALSE, measures = "main")
#'
#' @family validation functions
#' @seealso [benchmark_methods()], [compare_detections()]
#' @export
benchmark_summary <- function(x, path = NULL, verbose = TRUE,
                              measures = c("all", "main")) {
  measures <- match.arg(measures)
  finish_timer <- .sptrends_elapsed_timer("benchmark_summary()", verbose)
  on.exit(finish_timer(), add = TRUE)
  if (!inherits(x, "sptrends_benchmark") || !is.data.frame(x)) {
    stop("'x' must be a result returned by benchmark_methods().")
  }
  required <- c("Scenario", "Method", "Replicate")
  if (!all(required %in% names(x))) {
    stop("Benchmark result lacks Scenario, Method, or Replicate columns.")
  }
  main_columns <- c("TP", "FP", "FN", "FalseDiscoveryProportion")
  if (measures == "main" && !all(main_columns %in% names(x))) {
    stop("measures = 'main' requires a trend, FDR or FWER benchmark.")
  }
  scenario_fields <- attr(x, "scenario_fields")
  scenario_fields <- intersect(scenario_fields, names(x))
  group_names <- c("Scenario", scenario_fields, "Method")
  groups <- unique(x[, group_names, drop = FALSE])
  progress <- .sptrends_progress(
    nrow(groups), "Summarising benchmark groups", verbose)
  on.exit(.sptrends_progress_close(progress), add = TRUE)
  rows <- lapply(seq_len(nrow(groups)), function(index) {
    selected <- x$Scenario == groups$Scenario[index] &
      x$Method == groups$Method[index]
    subset <- x[selected, , drop = FALSE]
    numeric_names <- names(subset)[vapply(subset, is.numeric, logical(1))]
    numeric_names <- setdiff(
      numeric_names, c("Replicate", "Seed", scenario_fields))
    row <- groups[index, , drop = FALSE]
    row$n_replicates <- nrow(subset)
    if (measures == "main") {
      .sptrends_progress_step(progress, index)
      return(cbind(row, .benchmark_main_measures(subset)))
    }
    for (name in numeric_names) {
      row[[paste0(name, "_mean")]] <- .benchmark_mean(subset[[name]])
      row[[paste0(name, "_sd")]] <- .benchmark_sd(subset[[name]])
    }
    if ("FalseDiscoveryProportion" %in% names(subset)) {
      row$EmpiricalFDR <- mean(subset$FalseDiscoveryProportion)
    }
    if ("AnyFalsePositive" %in% names(subset)) {
      row$EmpiricalFWER <- mean(subset$AnyFalsePositive)
    }
    .sptrends_progress_step(progress, index)
    row
  })
  .sptrends_progress_close(progress)
  result <- do.call(rbind, rows)
  rownames(result) <- NULL
  class(result) <- c("sptrends_benchmark_summary", "data.frame")
  if (!is.null(path)) utils::write.csv(result, path, row.names = FALSE)
  result
}

#' Error rates and power of one method in one scenario
#' @noRd
.benchmark_main_measures <- function(x) {
  # A replicate without signal has no power to measure, and its FWER answers
  # a different question, so both kinds are kept apart.
  signal <- x$TP + x$FN > 0
  rate <- function(values) if (length(values)) mean(values) else NA_real_
  data.frame(
    FWERWithoutSignal = rate(x$FP[!signal] > 0),
    FWERWithSignal = rate(x$FP[signal] > 0),
    FDR = mean(x$FalseDiscoveryProportion),
    GlobalPower = rate(x$TP[signal] > 0),
    WithinImagePower = rate((x$TP / (x$TP + x$FN))[signal]))
}

#' @noRd
.benchmark_mean <- function(x) {
  if (all(is.na(x))) return(NA_real_)
  mean(x, na.rm = TRUE)
}

#' @noRd
.benchmark_sd <- function(x) {
  if (sum(!is.na(x)) < 2L) return(NA_real_)
  stats::sd(x, na.rm = TRUE)
}
