library(tidyverse)
library(plyranges)

if (exists("snakemake")) {
  scaffolded_fl <- snakemake@input$scaffolded
  comparison_fl <- snakemake@input$comparison
} else {
  scaffolded_fl <- "results/miniprot/daur.scaffolded.clustered-hits.representative.gff3"
  comparison_fl <- "results/miniprot/daur.purged_y_f.clustered-hits.representative.gff3"
}

if (file.info(comparison_fl)$size == 0) {
  
  file.create(snakemake@output$tsv)
  file.create(snakemake@output$patterns)
  file.create(snakemake@output$png)

  quit(save = "no", status = 0)
}

process_gff <- \(x) x |>
  filter(type == "mRNA") |>
  as_tibble() |>
  dplyr::select(Target,seqnames,start,end,strand,score) |>
  mutate(Target = str_extract(Target,".+(?=-P.{1,2} )")) |>
  distinct()

scaffolded <- read_gff(scaffolded_fl) |> process_gff()

scaffolded_best_non_y <- filter(scaffolded,!str_detect(seqnames,"Y")) |> group_by(Target) |> 
  slice_max(score,with_ties = F) |>
  ungroup()
  
comparison <- read_gff(comparison_fl) |> process_gff()


# finds contigs/scaffolds with many genes not found in scaffolded assembly
candidates <- comparison |>
  left_join(scaffolded_best_non_y, by=c("Target"),suffix = c(".comparison",".scaffolded")) |>
  mutate(seqnames.scaffolded=replace_na(as.character(seqnames.scaffolded),"not found off Y")) |>
  group_by(seqnames.comparison) |>
  filter(!all(str_detect(Target,"mt-"))) |>
  mutate(potential_missing = (sum(!Target %in% scaffolded$Target) > 3),
         potential_y = (length(unique(seqnames.scaffolded)) > 4),
         potential_yx = sum(Target %in% c("kl-3","kl-5","ORY")) > 2) |>
  filter(potential_missing | potential_y | potential_yx) |>
  ungroup()


candidates <- candidates |>
  group_by(seqnames.comparison) |>
  mutate(n_hits_on_seq = dplyr::n()) |>
  group_by(seqnames.comparison,seqnames.scaffolded) |>
  mutate(n_hit_on_seq_from_same_scaffolded = dplyr::n()) |>
  ungroup() |>
  mutate(pct_hits_on_contig_from_same_scaffolded = n_hit_on_seq_from_same_scaffolded/n_hits_on_seq) |>
  mutate(not_likely_haplotig = max(pct_hits_on_contig_from_same_scaffolded) < 0.5)

if (nrow(candidates) == 0) {
  
  file.create(snakemake@output$tsv)
  file.create(snakemake@output$patterns)
  file.create(snakemake@output$png)
  
  quit(save = "no", status = 0)
}

g <- candidates |>
  mutate(seqnames.scaffolded=replace_na(as.character(seqnames.scaffolded),"not found off Y")) |>
  ggplot(aes(x=map2_int(start.comparison,end.comparison,~min(.x,.y)),
             xend = map2_int(start.comparison,end.comparison,~max(.x,.y)),
             y=seqnames.scaffolded,
             color=seqnames.scaffolded)) +
  geom_segment(arrow = arrow(length = unit(0.1,"in"),type = "closed"),arrow.fill = NULL) +
  geom_text(aes(label=Target),color="black",size=2,position = position_nudge(y=0.5,x=-2)) +
  facet_wrap(seqnames.comparison~.,scales="free",space="free_y") +
  xlab("position") +
  scale_color_brewer(type="qual",palette="Dark2")

ggsave(snakemake@output$png,g)

write_tsv(candidates,snakemake@output$tsv)
write_tsv(filter(candidates,not_likely_haplotig) |> 
            dplyr::select(seqnames.comparison) |>
            distinct(),
          snakemake@output$patterns,col_names = F)
