# Diagnostics for leave-one-group-out trait models: how well does a model
# predict a group (family, crop, site, year, ...) it was not trained on?
#
# Reads two finished enspec-plsr runs on the same training file (nothing is
# refitted):
#  - `unseen_dir`: resampling.outer.type = "leave_one_group_out";
#  - `seen_dir`:   the matching run with random splits, where the group is
#                  usually also in training.
# Generalized from the BioSCape leave-one-family-out diagnostics (2026-12-16).

#' One row per trait x held-out group
#'
#' @param seen_dir,unseen_dir enspec-plsr run folders.
#' @param groups Data frame with columns `sample_id` and `group`.
#' @param traits Trait names; default is every trait in the random-split run.
#' @return A data frame with
#'   `nrmse_seen`, `nrmse_unseen`: RMSE / range of the trait over all samples, %;
#'   `error_ratio`: RMSE unseen / RMSE seen, both per spectrum on the group's samples;
#'   `bias_sd`: mean(predicted - observed), group unseen, in SDs of the trait
#'   over all samples.
#'   Within-group NSE is deliberately not reported: a group can span very little
#'   of a trait's range, which makes it strongly negative even for small errors.
qc_group_holdout_summary <- function(seen_dir, unseen_dir, groups, traits = NULL) {
  stopifnot(all(c("sample_id", "group") %in% names(groups)))
  groups <- unique(groups[, c("sample_id", "group")])
  if (anyDuplicated(groups$sample_id)) stop("A sample_id has more than one group.")
  overall <- utils::read.csv(file.path(seen_dir, "summary_all_traits.csv"))
  if (is.null(traits)) traits <- overall$trait
  read_preds <- function(dir, trait) {
    x <- utils::read.csv(file.path(dir, trait, "test_predictions.csv"))
    x$group <- groups$group[match(x$sample_id, groups$sample_id)]
    x
  }
  rmse <- function(x) sqrt(mean((x$predicted - x$observed)^2))
  out <- lapply(traits, function(trait) {
    seen <- read_preds(seen_dir, trait)
    unseen <- read_preds(unseen_dir, trait)
    if (anyNA(unseen$group)) stop(trait, ": held-out samples with no group in `groups`.")
    if (any(tapply(unseen$group, unseen$model, function(g) length(unique(g))) != 1)) {
      stop(trait, ": a model holds out more than one group. Is unseen_dir a leave_one_group_out run?")
    }
    s <- stats::sd(tapply(seen$observed, seen$sample_id, mean))
    o <- overall[overall$trait == trait, ]
    rng <- o$y_max - o$y_min
    do.call(rbind, lapply(sort(unique(unseen$group)), function(g) {
      u <- unseen[unseen$group == g, ]
      k <- seen[which(seen$group == g), ]
      r_seen <- if (nrow(k)) rmse(k) else NA_real_
      data.frame(trait = trait, group = g, n_samples = length(unique(u$sample_id)),
                 observed_mean = mean(u$observed), predicted_mean = mean(u$predicted),
                 bias_sd = mean(u$predicted - u$observed) / s,
                 rmse_seen = r_seen, rmse_unseen = rmse(u),
                 nrmse_seen = 100 * r_seen / rng, nrmse_unseen = 100 * rmse(u) / rng,
                 error_ratio = rmse(u) / r_seen)
    }))
  })
  do.call(rbind, out)
}

#' Heatmap of qc_group_holdout_summary() output
#'
#' Cell number: error_ratio. Cell colour: bias_sd, clipped at +/- `bias_limit`.
#'
#' @param d Output of qc_group_holdout_summary().
#' @param traits Traits to show, in column order.
#' @param singular,plural What a group is called, for the title and subtitle.
#' @param show_n Print the number of held-out samples under each ratio.
#' @param file If given, the plot is also saved here.
#' @return The ggplot object.
qc_plot_group_holdout <- function(d, traits = unique(d$trait), singular = "group",
                                  plural = "groups", show_n = FALSE, bias_limit = 2,
                                  file = NULL) {
  d <- d[d$trait %in% traits, ]
  d$trait <- factor(d$trait, traits)
  sizes <- tapply(d$n_samples, d$group, max)
  d$group <- factor(d$group, names(sort(sizes)))
  d$fill <- pmax(pmin(d$bias_sd, bias_limit), -bias_limit)
  ink <- "grey10"
  p <- ggplot2::ggplot(d, ggplot2::aes(trait, group, fill = fill)) +
    ggplot2::geom_tile(colour = "white") +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f", error_ratio)), size = 2.6,
                       colour = ink,
                       position = ggplot2::position_nudge(y = if (show_n) 0.13 else 0)) +
    ggplot2::scale_fill_gradient2(low = "#3b6fb6", mid = "grey95", high = "#c8553d",
                                  limits = c(-bias_limit, bias_limit), name = "Bias (SD)") +
    ggplot2::labs(x = NULL, y = NULL,
                  title = paste("Predicting", plural, "the model has not seen"),
                  subtitle = paste0("Number: RMSE with the ", singular,
                                    " held out / RMSE with it in training. ",
                                    "Colour: direction of the bias (red = overpredicted).")) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                   panel.grid = ggplot2::element_blank())
  if (show_n) {
    p <- p + ggplot2::geom_text(ggplot2::aes(label = paste0("n=", n_samples)), size = 2,
                                colour = ink, position = ggplot2::position_nudge(y = -0.22))
  }
  if (!is.null(file)) {
    ggplot2::ggsave(file, p, width = max(7, 3.5 + 0.5 * length(traits)),
                    height = 2.5 + (if (show_n) 0.45 else 0.28) * length(sizes),
                    dpi = 200, bg = "white")
  }
  p
}
