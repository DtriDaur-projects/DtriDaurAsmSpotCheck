library(tidyverse)
library(plyranges)

if (exists("snakemake")) {
  
  cl_gff_fl <- snakemake@input$cl
  mp_gff_fl <- snakemake@input$mp
  
} else {
  cl_gff_fl <- "results/miniprot/daur.purged_y_1.clustered-hits.gff3"
  mp_gff_fl <- "results/miniprot/daur.purged_y_1.miniprot.gff3"
}

# ------------------------------------------------------------------------------
# get locus -> primary miniprot hit mapping
# ------------------------------------------------------------------------------

if (file.info(cl_gff_fl)$size == 0) {
  
  file.create(snakemake@output$gff3)
  file.create(snakemake@output$clustering)
  file.create(snakemake@output$representative)
  
  quit(save = "no", status = 0)
}

cl <- read_gff(cl_gff_fl)



loc2mp <- cl |> as_tibble() |> filter(type == "locus") |>
  unnest(transcripts) |>
  dplyr::select(locus=ID,miniprot_hit = transcripts)

process_miniprot <- \(x) x |>
  filter(type == "mRNA") |>
  as_tibble() |>
  dplyr::select(miniprot_hit=ID,original_tx = Target, score, Identity, Positive) |>
  mutate(original_tx = str_extract(original_tx,".+?(?= )")) |>
  mutate(across(c(Identity,Positive),.fns = as.numeric))

mp_gff <- read_gff(mp_gff_fl)

mp <- process_miniprot(mp_gff)


# ------------------------------------------------------------------------------
# combine
# ------------------------------------------------------------------------------

# This will intentionally have multiple original tx per locus.
df <- loc2mp |>
  left_join(mp, by="miniprot_hit")

# representative per clustered locus
best_df <- df |>
  group_by(locus) |>
  slice_max(score) |>
  slice_max(Identity) |>
  slice_max(Positive, with_ties = F) |>
  ungroup()

write_tsv(df, snakemake@output$clustering)
write_tsv(best_df, snakemake@output$representative)

# --------------------------------------------------------------------------
# mRNA records have ID but not parent, so fill these in
# --------------------------------------------------------------------------

mp_gff$Parent |> lengths() |> 
  (\(x) x > 1)() |>
  any() |>
  (\(x) !x)() |>
  stopifnot()

mp_gff$parent2 <- mp_gff$Parent |> as.list() |>
  map_chr(~{ifelse(length(.x)==0,NA,unlist(.x))})
  
mp_gff <- mp_gff |> mutate(parent2 = case_when(is.na(parent2)~ID,.default = parent2))

# --------------------------------------------------------------------------
# export deduped gene models
# --------------------------------------------------------------------------

mp_gff |>
  filter(parent2 %in% best_df$miniprot_hit) |>
  sort() |>
  write_gff3(snakemake@output$gff3)
