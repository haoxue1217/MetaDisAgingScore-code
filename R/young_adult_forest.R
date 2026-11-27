results <- read.csv(file.path(OUTPUT_ROOT, "young_adult_models.csv"))
labels <- c(Mortality = "All-cause mortality", Heart_failure = "Heart failure",
            MI = "Myocardial infarction", Hypertension = "Hypertension", T2D = "Type 2 diabetes",
            Stroke = "Stroke", COPD = "COPD", Dementia = "Dementia", Cancer = "Cancer",
            CKD = "Chronic kidney disease")
results <- results[order(results$HR, decreasing = TRUE, na.last = TRUE), ]
stopifnot(sum(results$Finite_fit, na.rm = TRUE) == 9, all(range(results$Min_age, results$Max_age) == c(39, 44)))

cairo_pdf(file.path(OUTPUT_ROOT, "Supplementary_Figure_11A.pdf"), width = 298/72, height = 245/72,
          family = "Times New Roman")
par(mar = rep(0, 4), xaxs = "i", yaxs = "i", family = "Times New Roman")
plot.new()
plot.window(xlim = c(0, 298), ylim = c(245, 0))
text(10, 15, "(A)", adj = 0, font = 2, cex = 0.84)
text(157, 15, "Continuous MDAS in participants <45 years", font = 2, cex = 0.89)
text(233, 30, "HR (95% CI)", font = 2, cex = 0.71)
text(278, 30, "P value", font = 2, cex = 0.71)

hr_position <- function(hr) 84 + 116 * log(hr / .65) / log(5 / .65)
y <- seq(44, 204, length.out = nrow(results))
fitted <- which(results$Finite_fit)
segments(84, y, 200, y, lty = 3, col = "#D1D5D7", lwd = 0.8)
segments(hr_position(1), 35, hr_position(1), 213, lty = 2, col = "#899DA4", lwd = 1.1)
text(79, y, labels[results$Outcome], adj = 1, font = 2, cex = 0.64)
segments(hr_position(results$Lower[fitted]), y[fitted],
         hr_position(results$Upper[fitted]), y[fitted], col = "#52768B", lwd = 1.35)
points(hr_position(results$HR[fitted]), y[fitted], pch = 16, col = "#52768B", cex = 0.69)
text(233, y[fitted], sprintf("%.2f (%.2f–%.2f)", results$HR[fitted], results$Lower[fitted],
                            results$Upper[fitted]), cex = 0.72)
text(278, y[fitted], ifelse(results$P[fitted] < 0.001, "<0.001", sprintf("%.3f", results$P[fitted])), cex = 0.70)
text(233, y[!results$Outcome %in% results$Outcome[fitted]], "Not estimated", cex = 0.71)
ticks <- c(0.75, 1, 1.5, 2, 3, 5)
segments(84, 214, 200, 214, lwd = 0.7)
segments(hr_position(ticks), 214, hr_position(ticks), 218, lwd = 0.7)
text(hr_position(ticks), 225, c("0.75", "1", "1.5", "2", "3", "5"), cex = 0.69)
text(142, 237, "Hazard ratio (log scale)", font = 2, cex = 0.76)
invisible(dev.off())
