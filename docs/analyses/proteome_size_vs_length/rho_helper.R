# Per-panel Spearman rho, n, p and BH q (family = the panels of one figure).
# d: data.table with column `lab` (facet label). xv, yv: column names. Returns one row per lab.
panel_stats <- function(d, xv, yv) {
  s <- d[, {
    ct <- suppressWarnings(cor.test(get(xv), get(yv), method = "spearman", exact = FALSE))
    list(n = .N, rho = unname(ct$estimate), p = ct$p.value)
  }, by = lab]
  s[, q := p.adjust(p, method = "BH")]
  fq <- function(v) ifelse(v < 1e-300, "<1e-300", ifelse(v < 1e-3, sprintf("%.1e", v), sprintf("%.3f", v)))
  s[, txt := sprintf("rho = %.2f\nn = %s\nq = %s", rho, formatC(n, big.mark = ",", format = "d"), fq(q))]
  s
}
