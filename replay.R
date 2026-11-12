# Regenerate the mean values in Tables 2, 3, and 4 of Bakshi et al. (2026) in base R.
#
# The paper ("Statistical analysis") states: "Multivariate analyses such as Principal Component
# Analysis (PCA) and correlation plot were performed using R software (version 4.3.1)".
# Ordinary R uniform draws (set.seed(42); round(runif(50, low, high), dec)) do not produce these
# tables under any of R's seven built-in RNGkind generators.
#
# Instead, each of Tables 2, 3, and 4 comes from NumPy's legacy MT19937 stream after
# np.random.seed(42):
#   1. NumPy's np.random.seed(42) initialises MT19937 directly via init_genrand(42), whereas R's
#      set.seed(42) scrambles the seed before filling .Random.seed. Below, init_genrand(42) loads
#      NumPy's initial MT19937 state directly into R's .Random.seed.
#   2. NumPy's random_sample() / uniform() combines two 32-bit MT19937 words into one 53-bit
#      double ((a >> 5) * 2^26 + (b >> 6)) / 2^53; u53() below performs the same pairing on R's
#      32-bit Mersenne-Twister outputs.
#
# Run:  Rscript replay.R     (base R only; exits non-zero if any claimed cell fails to reproduce)

mul32 <- function(a, x) {
  ah <- a %/% 65536
  al <- a %% 65536
  ((al * x) %% 2^32 + ((ah * x) %% 65536) * 65536) %% 2^32
}

init_genrand <- function(s) {
  mt <- numeric(624)
  mt[1] <- s
  for (i in 2:624) {
    x <- mt[i - 1]
    x <- x - x %% 4 + bitwXor(as.integer(x %% 4), as.integer(x %/% 2^30))
    mt[i] <- (mul32(1812433253, x) + (i - 1)) %% 2^32
  }
  mt
}

np_seed <- function(s) {
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(1)
  mt <- init_genrand(s)
  .Random.seed <<- c(.Random.seed[1], 624L, as.integer(ifelse(mt >= 2^31, mt - 2^32, mt)))
}

u53 <- function(n) {
  y <- round(runif(2 * n) * 2^32)
  a <- y[c(TRUE, FALSE)] %/% 32
  b <- y[c(FALSE, TRUE)] %/% 64
  (a * 67108864 + b) / 9007199254740992
}

np_uniform <- function(low, high, n) {
  low + (high - low) * u53(n)
}

format_stripped <- function(v, dec) {
  scale <- 10^dec
  s <- sprintf(paste0("%.", dec, "f"), round(v * scale) / scale)
  s <- sub("(\\.[0-9]*?)0+$", "\\1", s)
  sub("\\.$", "", s)
}

parse_mean_str <- function(cells) {
  s <- trimws(cells)
  s <- sub("\\s*\u00b1.*$", "", s)
  s <- sub("^([0-9]+\\.?[0-9]*)\\s*v\\s*[0-9.]+$", "\\1", s)
  trimws(s)
}

tables <- list(
  list(
    label = "Table 2",
    file = "table2.csv",
    specs = list(
      list("TSS (°Brix)", 10.4, 17.8, 1),
      list("Titratable Acidity (%)", 0.86, 2.48, 2),
      list("pH", 2.78, 4.15, 2),
      list("Total Sugars (%)", 6.9, 14.7, 1),
      list("Reducing Sugars (%)", 3.1, 9.4, 1),
      list("Non-reducing Sugars (%)", 2.2, 6.5, 1),
      list("Crude Fiber (%)", 6.1, 11.5, 1)
    )
  ),
  list(
    label = "Table 3",
    file = "table3.csv",
    specs = list(
      list("Total Phenolics (mg GAE/100 g)", 88.3, 275.6, 1),
      list("Flavonoids (mg QE/100 g)", 19.7, 82.4, 1),
      list("Anthocyanins (mg C3G/100 g)", 11.2, 36.1, 1),
      list("Ascorbic Acid (mg/100 g)", 7.4, 22.1, 1),
      list("Antioxidant Activity (%)", 41.3, 79.8, 1),
      list("Crude Protein (%)", 4.9, 10.3, 1)
    )
  ),
  list(
    label = "Table 4",
    file = "table4.csv",
    specs = list(
      list("Calcium (mg/100g)", 154.7, 208.0, 1),
      list("Potassium (mg/100 g)", 611.5, 792.0, 1),
      list("Magnesium (mg/100 g)", 97.6, 132.0, 1),
      list("Sodium (mg/100 g)", 18.5, 22.7, 1),
      list("Phosphorus (mg/100 g)", 122.1, 168.0, 1),
      list("Iron (mg/100g)", 7.4, 10.5, 1),
      list("Zinc (mg/100g)", 3.6, 4.3, 1),
      list("Copper (mg/100g)", 0.7, 1.2, 2),
      list("Manganese (mg/100g)", 0.3, 1.1, 2)
    )
  )
)

counts <- integer(length(tables))
totals <- integer(length(tables))
unexpected <- 0L

for (ti in seq_along(tables)) {
  tb <- tables[[ti]]
  df <- read.csv(tb$file, encoding = "UTF-8", check.names = FALSE, colClasses = "character")
  np_seed(42)
  matched <- 0L
  total <- nrow(df) * length(tb$specs)
  for (sp in tb$specs) {
    col_name <- sp[[1]]
    low <- sp[[2]]
    high <- sp[[3]]
    dec <- sp[[4]]
    gen_str <- format_stripped(np_uniform(low, high, nrow(df)), dec)
    pub_str <- parse_mean_str(df[[col_name]])
    for (r in seq_len(nrow(df))) {
      if (pub_str[r] == gen_str[r]) {
        matched <- matched + 1L
      } else if (tb$label == "Table 3" && r == 23L && col_name == "Crude Protein (%)" &&
                 pub_str[r] == "9." && gen_str[r] == "9.6") {
        # Known missing tenths digit ("9. ±0.28" vs generated 9.6)
      } else {
        unexpected <- unexpected + 1L
        cat(sprintf("MISMATCH: %s row %d (%s) %s: pub=%s gen=%s\n",
                    tb$label, r, df[["Genotype"]][r], col_name, pub_str[r], gen_str[r]))
      }
    }
  }
  counts[ti] <- matched
  totals[ti] <- total
  cat(sprintf("%s: %d/%d mean values reproduced\n", tb$label, matched, total))
}

cat(sprintf(
  "\n%d of 1099 claimed mean values across Tables 2, 3, and 4 reproduced in R (%d/%d in Table 2, %d/%d in Table 3, %d/%d in Table 4).\n",
  sum(counts), counts[1], totals[1], counts[2], totals[2], counts[3], totals[3]
))

quit(status = if (unexpected == 0L && sum(counts) == 1099L) 0 else 1)
