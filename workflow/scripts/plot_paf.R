library(pafr)
library(tidyverse)

paf1 <- read_paf("results/erroneous_purges/dtri.all.erroneously-purged.vs_scaffolded.paf")

paf1 |>
  filter(str_detect(tname,"^Y")) |>
  filter_secondary_alignments() |>
  dotplot(label_seqs = T) +
  theme(aspect.ratio = 1)


paf2 <- read_paf("results/erroneous_purges/daur.all.erroneously-purged.vs_scaffolded.paf")

paf2 |>
  #filter(str_detect(tname,"^Y")) |>
  #filter_secondary_alignments() |>
  dotplot(label_seqs = T,order_by = "provided",ordering = list(c("ptg000023l"),c("Muller_A","Muller_B","Muller_C","Muller_D","Muller_E"))) +
  theme(aspect.ratio = 1)

paf2 |>
  #filter(str_detect(tname,"Muller_A")) |>
  #filter_secondary_alignments() |>
  dotplot(label_seqs = T) +
  theme(aspect.ratio = 1)


paf3 <- read_paf("~/Documents/align_old_y_to_new_y/out.paf")

paf3 |>
  #filter(str_detect(tname,"^Y")) |>
  #filter_secondary_alignments() |>
  dotplot(label_seqs = T) +
  theme(aspect.ratio = 1)

paf2 |>
  #filter(str_detect(tname,"Muller_A")) |>
  #filter_secondary_alignments() |>
  dotplot(label_seqs = T) +
  theme(aspect.ratio = 1)
