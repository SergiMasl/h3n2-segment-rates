library(readr); library(dplyr); library(stringr)

d <- read_csv("data/raw/metadata.csv",
              col_types = cols(.default = col_character()))

cat("total rows:", nrow(d), "\n")

cat("\n--- Genotype (top 8) ---\n")
print(as.data.frame(head(count(d, Genotype, sort = TRUE), 8)))

cat("\n--- H3N2 by year ---\n")
d |>
  filter(Genotype == "H3N2") |>
  mutate(y = str_sub(Collection_Date, 1, 4)) |>
  count(y) |>
  arrange(y) |>
  as.data.frame() |>
  print()
